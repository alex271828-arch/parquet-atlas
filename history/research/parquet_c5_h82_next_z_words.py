"""Project complete neighboring Z collars onto a coarse H82 first layer.

This test uses the residual Z census for still-unaccounted bodies. Previously
catalogued bodies must be checked separately. All first-layer Q choices stay in
finite domains. An empty domain proves exclusion. A nonempty domain is a
necessary condition; collars at different faces may still fail to fit together.
"""
import csv
import json
import sys
from argparse import ArgumentParser
from collections import Counter, defaultdict
from functools import lru_cache
from pathlib import Path

from parquet_c5_h82_gram import length_table
from parquet_small_z_pentagon_frontier import OUT, PENTAGON, load, patch

# At a pentagon vertex, a wedge's forward cycle starts towards the incoming spoke.
TRI = (3, 3, 3)
A = (3, 6, 3, 6)
ZL = (3, 3, 6, 6)
ZR = (3, 6, 6, 3)
WEDGE = {word: i for i, word in enumerate((TRI, A, ZL, ZR))}
ANY = -1
NON_Z = 3  # Bit 0 is T, bit 1 is A.

def rotate(a, j):
    return a[j:] + a[:j]


def projected(fs, pentagon, offset):
    """Read every contiguous trace from each end of the four exterior sectors."""
    darts = {(v, vs[(i+1) % len(vs)]): (f,i)
             for f,(vs,word) in enumerate(fs) for i,v in enumerate(vs)}
    vs = rotate(fs[pentagon][0], offset)
    pattern = [ANY]*15
    origin = None
    for i,x in enumerate(vs):
        incoming, outgoing = vs[i-1], vs[(i+1) % 5]
        slots = [3*((i-1) % 5),3*i+1,3*i+2,3*i]
        def trace(step):
            # Read labels in the original face orientation in both walks.
            ray,stop = (incoming,outgoing) if step == 1 else (outgoing,incoming)
            visited = []
            while True:
                d = (x,ray) if step == 1 else (ray,x)
                if d not in darts:
                    return visited,False
                f,j = darts[d]
                fv,fw = fs[f]
                assert f != pentagon
                if step < 0:
                    j = (j+1) % len(fv)
                visited.append((f,rotate(fw,j)))
                ray = fv[(j-step) % len(fv)]
                if ray == stop:
                    return visited,True

        start,closed = trace(1)
        end = [] if closed else trace(-1)[0]
        if (closed and len(start) != 4) or len(start)+len(end)>4:
            return None
        for k,(f,w) in [*enumerate(start),*((3-j,face) for j,face in enumerate(end))]:
            if k in (1,2):
                value = WEDGE.get(w)
            else:
                expected = ZL if k == 0 else ZR
                value = 0 if w == TRI else 2 if w == expected else None
            if value is None: return None
            s = slots[k]
            if pattern[s] not in (ANY, value): return None
            pattern[s] = value
            if f == 0:
                assert origin in (None,s)
                origin = s
    if origin is None:
        raise ValueError('distinguished Z is missing from the visible fan')
    return origin, tuple(pattern)


def read_templates():
    records = load(OUT/'parquet-small-z-census.json.gz')['belts']
    frontier = load(OUT/'parquet-small-z-3355-cap-frontier.json.gz')['frontier']
    templates = [set() for _ in range(15)]
    physical = Counter()
    for k, codes in frontier.items():
        ring = tuple(map(tuple,records[k]['ring']))
        for code in codes:
            if '5' not in code: continue
            faces = patch(ring,code)
            for n,(vs,w) in enumerate(faces):
                if w != PENTAGON: continue
                if projected(faces,n,0) is None: continue
                physical[len(set(faces[0][0]).intersection(vs))] += 1
                for fs in (faces,[(v[::-1],w[::-1]) for v,w in faces]):
                    for shift in range(5):
                        z,mask = projected(fs,n,shift)
                        templates[z].add(mask)
    return templates,physical


class Table:
    def __init__(self, rows):
        self.full = (1<<len(rows))-1
        self.by = [[0]*16 for _ in range(15)]
        self.used = [s for s in range(15) if any(row[s]!=ANY for row in rows)]
        for j,row in enumerate(sorted(rows)):
            for s in self.used:
                for dom in range(1,16):
                    if row[s]==ANY or dom & (1<<row[s]):
                        self.by[s][dom] |= 1<<j

    def propagate(self, domains, root):
        candidates = self.full
        for s in self.used:
            candidates &= self.by[s][domains[s]]
        must_be_z = not domains[root] & NON_Z
        for s in self.used if must_be_z else (root,):
            keep = 0 if must_be_z else domains[root]&NON_Z
            for v in range(4):
                if domains[s] & (1<<v) and self.by[s][1<<v]&candidates:
                    keep |= 1<<v
            domains[s] = keep
            if not keep: return False
        return True


def join_at_one_edge(templates):
    # On edge 0, check its own Z panel, the outgoing wedge at corner 0 and
    # the incoming wedge at corner 1. Their projections touch only these
    # two corners' wedge variables; all five panel arities are already known.
    roots = (0,2,4)
    allowed_positions = {0,3,6,9,12,1,2,4,5}
    for anchor in roots:
        assert all(all(v==ANY or s in allowed_positions for s,v in enumerate(row))
                   for row in templates[anchor])
    @lru_cache(None)
    def transfer(panel, left, right):
        a = [ANY]*15
        a[::3] = [2*p for p in panel]
        a[1:3] = divmod(left,4)
        a[4:6] = divmod(right,4)
        for anchor in roots:
            if a[anchor]>=2 and not any(all(v==ANY or a[s]==v for s,v in enumerate(row))
                                        for row in templates[anchor]):
                return False
        return True
    return transfer


def cyclic_test(domains, transfer, lengths):
    panels = tuple(int(domains[3*i]==4) for i in range(5))
    triangle_code = sum((1-p)<<(4-i) for i,p in enumerate(panels))
    relations = (0,3,2,1)  # equal, free, greater, less in the native wedge order
    def composed(q):
        x,y = (relations[t] for t in divmod(q,4))
        return y if x==0 or x==y else x if y==0 else 3
    pairs = [tuple(q for q in range(16) if domains[3*i+1]&(1<<(q//4))
                                            and domains[3*i+2]&(1<<(q%4))) for i in range(5)]
    # Keep sets of reachable states, including the length-comparison word
    # and first/previous tip flag. A retained Q is an existential disjunction.
    def advance(previous, i, q):
        if not transfer(rotate(panels,i),previous,q): return None
        return int(not panels[i] and previous%4 in (1,2) and q//4 in (1,3))
    for seed in pairs[0]:
        states = {(seed, composed(seed),0,0)}
        for i in range(4):
            nxt = set()
            for previous,key,first,last in states:
                for q in pairs[i+1]:
                    tip = advance(previous,i,q)
                    if tip is not None and not(last and tip):
                        nxt.add((q,4*key+composed(q),tip if i==0 else first,tip))
            states=nxt
        for last,key,first,last_tip in states:
            tip = advance(last,4,seed)
            if tip is not None and not(tip and (first or last_tip)) and lengths[32*key+triangle_code]:
                return True
    return False


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--stencils', type=Path, help='export the 12 arity-only stencils for edge 0')
    args = parser.parse_args()
    templ,marks = read_templates()
    coarse = [{tuple(ANY if v==ANY else int(v!=0) for v in row) for row in rows}
              for rows in templ]
    if args.stencils:
        strings = [' '.join(''.join('.TQ'[v+1] for v in row[j:j+3])
                            for j in range(0,15,3)) for row in sorted(coarse[0])]
        args.stencils.write_text(json.dumps(dict(
            rooted_edge=0, triples='outgoing edge panel, incoming wedge, outgoing wedge',
            wildcard='.', stencils=strings),indent=2)+'\n')
    assert set(map(len,templ[::3]))=={len(templ[0])}
    print('visible H82-compatible P-Z contacts',dict(marks),'template counts',list(map(len,templ)),file=sys.stderr)
    tables = [Table(rows) for rows in templ]
    transfer = join_at_one_edge(templ)
    lengths = length_table()
    path = OUT/'parquet-c5-h82-triangle-quadrilateral.csv'
    with path.open() as f:
        inputs = [row['cyclic_triples'] for row in csv.DictReader(f) if int(row['surviving_adjacent_tip_test'])]
    assert len(inputs)==3264
    out = csv.writer(sys.stdout)
    out.writerow(['cyclic_triples','arity_only_edge_Z_match','z_word_domains_nonempty',
                  'compatible_first_layer_with_lengths_and_tips','domains'])
    for word in inputs:
        slots = word.replace(' ','')
        shape = tuple(int(ch=='Q') for ch in slots)
        edge_match = all(not shape[s] or any(all(v==ANY or v==shape[j] for j,v in enumerate(row))
                                             for row in coarse[s]) for s in range(0,15,3))
        domains = [1 if ch=='T' else 4 if s%3==0 else 14 for s,ch in enumerate(slots)]
        alive = True
        while alive:
            before = domains[:]
            for s,table in enumerate(tables):
                if domains[s] & 12 and not table.propagate(domains,s):
                    alive = False
                    break
            if before==domains: break
        consistent = alive and cyclic_test(domains,transfer,lengths)
        assert not alive or edge_match
        out.writerow([word,int(edge_match),int(alive),int(consistent),''.join(format(d,'x') for d in domains)])
if __name__=='__main__':
    main()
