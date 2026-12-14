"""Pentagon contacts for P=12 or P=11, with no rectangles.

No PP data are read. The objects counted are necessary arrangements of
oriented pentagonal disks in a sphere. They include attachment of every
boundary circuit to a complementary region. For eleven pentagons mark
the exceptional angular defect at one boundary vertex or in one region.
These are counts before filling the regions and testing realizability.
"""
from argparse import ArgumentParser
from collections import Counter, defaultdict
from itertools import combinations, permutations
from pathlib import Path
import json
import time

ONE = (tuple(range(5)),)


def edges(ring):
    return zip(ring, ring[1:]+ring[:1])


def inspect(faces):
    """Links are successive face sectors, or two separated sectors.

    Each common edge is traversed oppositely. At three incident pentagons
    all three common edges must be present. At two incident pentagons a
    common edge means one exterior sector, otherwise there are two.
    """
    owner = {}
    at = defaultdict(list)
    for i, ring in enumerate(faces):
        for a,b in edges(ring):
            if (a,b) in owner:
                return
            owner[a,b] = i
            at[a].append(i)
    free = {e for e in owner if e[::-1] not in owner}
    outgoing = defaultdict(list)
    for x,y in free:
        outgoing[x].append(y)
    for x,fs in at.items():
        if len(fs)>3 or (len(fs)==3 and outgoing[x]):
            return
    q = 5*len(faces)-len(at)
    common = (5*len(faces)-len(free))//2
    expected = 2-len(faces)+q-common
    if expected<1:
        return
    # Walk the boundary of a thin neighborhood, switching pentagons
    # whenever two pentagons meet at one point.
    circles = []
    while free:
        e = min(free)
        ring = []
        while e in free:
            free.remove(e)
            x,y = e
            ring.append(x)
            other = outgoing[y]
            if len(other)==1:
                e = y, other[0]
            else:
                a,b = other
                e = y, (a if owner[y,a]!=owner[x,y] else b)
        assert e == (ring[0],ring[1])
        circles.append(tuple(ring))
    # Capping the boundary components must produce a sphere.
    if len(circles)!=expected:
        return
    turn = {x:(-1 if len(fs)==1 else 2 if len(outgoing[x])==2 else 1)
            for x,fs in at.items()}
    turns = tuple(sum(turn[x] for x in ring) for ring in circles)
    assert sum(turns)==len(faces)-12+6*len(circles)
    return dict(at=at,owner=owner,circles=circles,turns=turns,q=q,common=common,
                eligible={x for x in at if len(outgoing[x])==1})


def canon(faces, data=None, maps=False):
    """A rooted traversal determines all face and vertex numbers.

    Even at a triple corner the two other faces are distinguished by
    which of the two pentagon edges they share with the current face.
    """
    if data is None:
        data = inspect(faces)
    at,owner = data['at'],data['owner']
    # Any invariant choice of potential starting flags suffices.
    flags = []
    highest = max(map(len,at.values()))
    for i,r in enumerate(faces):
        for j,x in enumerate(r):
            if len(at[x])==highest:
                flags.append((i,j))
    best = None
    renamings = []
    for start in flags:
        seen = {start[0]}
        bfs = [start]
        number = {}
        result = []
        for i,j in bfs:
            ring = faces[i][j:]+faces[i][:j]
            result.append(tuple(number.setdefault(v,len(number)) for v in ring))
            if best and result[-1]>best[len(result)-1] and tuple(result)>best[:len(result)]:
                break
            for a,b in edges(ring):
                near = at[a]
                if len(near)==1:
                    continue
                if len(near)==3:
                    near = (owner[b,a],owner[a,ring[ring.index(a)-1]])
                for k in near:
                    if k not in seen:
                        seen.add(k)
                        bfs.append((k,faces[k].index(a)))
        else:
            key = tuple(result)
            assert len(key)==len(faces)
            if best is None or key<best:
                best,renamings = key,[number]
            elif maps and key==best:
                renamings.append(number)
    if maps:
        return best,renamings
    return best


def grow(faces, max_q):
    data = inspect(faces)
    # A double corner can be completed to a triple corner only at
    # a shared pentagon edge. The same set describes eligible marks.
    old = sorted(data['eligible'])
    for k in range(1,min(max_q-data['q'],5,len(old))+1):
        for subset in combinations(old,k):
            # A matched pair on an old face has to form a common edge.
            required = set()
            for ring in faces:
                inter = set(ring).intersection(subset)
                if len(inter)<2:
                    continue
                if len(inter)>2:
                    break
                a,b = inter
                if (a,b) in data['owner'] and (b,a) in data['owner']:
                    break
                if (a,b) in set(edges(ring)):
                    required.add((b,a))
                elif (b,a) in set(edges(ring)):
                    required.add((a,b))
                else:
                    break
            else:
                for slots in combinations(range(1,5),k-1):
                    for seq in permutations(subset[1:]):
                        r = [subset[0]]+[None]*4
                        for j,v in zip(slots,seq):
                            r[j] = v
                        if not required.issubset(edges(r)):
                            continue
                        pos = iter(range(len(data['at']),len(data['at'])+5))
                        new = faces+(tuple(x if x is not None else next(pos) for x in r),)
                        checked = inspect(new)
                        if checked is not None:
                            yield checked['q'],canon(new,checked)


def connected(max_q):
    rows = [set() for q in range(max_q+1)]
    rows[0].add(ONE)
    for q in range(max_q):
        for faces in rows[q]:
            for r,key in grow(faces,max_q):
                rows[r].add(key)
    return [sorted(col) for col in rows]


class Component:
    def __init__(self, faces, ids):
        data = inspect(faces)
        self.faces = faces
        self.n = len(faces)
        self.q = data['q']
        self.common = data['common']
        self.t = data['turns']
        self.rings = data['circles']
        self.b = len(self.t)
        self.triple = sum(len(fs)==3 for fs in data['at'].values())
        self.eligible = data['eligible']
        self.actions = {}
        for sign in [1,-1]:
            oriented = tuple(r[::sign] for r in faces)
            dest,renamings = canon(oriented,maps=True)
            boundaries = inspect(dest)['circles']
            lookup = {e:i for i,r in enumerate(boundaries) for e in edges(r)}
            actions = []
            for sigma in renamings:
                inv = [None]*self.b
                for j,r in enumerate(data['circles']):
                    a,b = r[:2][::sign]
                    inv[lookup[sigma[a],sigma[b]]] = j
                assert sorted(inv)==list(range(self.b))
                actions.append((sigma,tuple(inv)))
            self.actions[sign] = ids[dest],actions
        assert self.actions[1][0]==ids[faces]

    def code(self, sign, labels, mark):
        key,actions = self.actions[sign]
        return key,min((sigma.get(mark,-1),tuple(labels[j] for j in inv))
                       for sigma,inv in actions)


def bundles(components, max_q, prefix=(), lo=0, q=0, n=0):
    """Nontrivial connected components as a multiset, with global orientation."""
    yield prefix
    for j in range(lo,len(components)):
        a = components[j]
        if q+a.q>max_q:
            return
        if n+a.n<=12:
            yield from bundles(components,max_q,prefix+(a,),j,q+a.q,n+a.n)


def layouts(parts):
    """The region/cluster incidence graph is a tree.

    For each incident circuit record 6+t, where t is its total turn in
    60 degree units. A region has sum 12 over those contributions.
    Isolated pentagons supply one unit apiece, so their positions are
    forced by the remaining capacities. An exceptional defect supplies
    one unit too, either at a marked corner or inside the region.
    """
    m = 1+sum(a.b-1 for a in parts)
    labels = tuple(range(m))
    def assign(i,ports,capacity):
        if i==len(parts):
            reachable = {0}
            while True:
                size=len(reachable)
                for row in ports:
                    if not reachable.isdisjoint(row):
                        reachable.update(row)
                if len(reachable)==size:
                    break
            if len(reachable)==m:
                assert sum(capacity)==12-sum(a.n for a in parts)
                yield ports,tuple(capacity)
            return
        a = parts[i]
        options = [labels[:a.b]] if i==0 else permutations(labels,a.b)
        for row in options:
            c = list(capacity)
            for j,t in zip(row,a.t):
                c[j]-=6+t
            if min(c)>=0:
                yield from assign(i+1,ports+(tuple(row),),c)
    yield from assign(0,(),[12]*m)


def keys(parts,ports,cap,mark):
    """Canonical oriented code and its mirror under all region permutations.

    mark is (cluster,vertex), (-1,region) for an interior exception,
    (-2,region) for a marked singleton P, or (-3,-1) for P=12.
    The full isolated P counts are recovered from the cap and mark.
    """
    idx,x = mark
    for sign in [1,-1]:
        least = None
        for pi in permutations(range(len(cap))):
            labels = tuple(sorted((pi[i],n) for i,n in enumerate(cap)))
            label = (idx,pi[x]) if idx<0 and x>=0 else (-3,-1)
            codes = tuple(sorted(a.code(sign,tuple(pi[j] for j in row),x if i==idx else -1)
                                 for i,(a,row) in enumerate(zip(parts,ports))))
            code = labels,label,codes
            if least is None or code<least:
                least = code
        yield least


def count(max_q,min_11):
    start = time.process_time()
    all_parts = connected(max_q)
    ids = {f:(q,j) for q,level in enumerate(all_parts) for j,f in enumerate(level)}
    components = [Component(f,ids) for level in all_parts[1:] for f in level]
    info = []
    for q,level in enumerate(all_parts):
        info.append(dict(q=q,oriented_connected=len(level),
                         by_boundary=dict(Counter(len(inspect(f)['turns']) for f in level))))
    print('Connected',info,'CPU',round(time.process_time()-start,2),flush=True)
    results = defaultdict(set)
    for group in bundles(components,max_q):
        q = sum(a.q for a in group)
        n = sum(a.n for a in group)
        parts = sorted(group,key=lambda a:-a.b)
        shared = sum(a.common for a in group)
        triple = sum(a.triple for a in group)
        for ports,cap in layouts(parts):
            def save(kind,v,mark):
                key,mirror = keys(parts,ports,cap,mark)
                results[kind,v].add((min(key,mirror),key==mirror,shared,triple,len(cap)))
            save('P12',60-q,(-3,-1))
            if n<=11 and 56-q>=min_11:
                for j,c in enumerate(cap):
                    if c>=1:
                        save('P11-off',56-q,(-1,j))
            if n<=11 and 55-q>=min_11:
                for j,c in enumerate(cap):
                    if c>=2:
                        save('P11-on',55-q,(-2,j))
                for i,(a,row) in enumerate(zip(parts,ports)):
                    for x in a.eligible:
                        for j,r in enumerate(a.rings):
                            if x in r and cap[row[j]]>=1:
                                save('P11-on',55-q,(i,x))
    counts = []
    for (kind,v),seq in sorted(results.items(),reverse=True):
        n = len(seq)
        sym = sum(d[1] for d in seq)
        forest = [d for d in seq if d[3]==0 and d[4]==1]
        counts.append(dict(case=kind,V=v,reflection_classes=n,oriented=2*n-sym,
                           reflection_symmetric=sym,with_shared_edge=sum(d[2]>0 for d in seq),
                           with_triple=sum(d[3]>0 for d in seq),
                           no_triple_forest=len(forest),forest_mirror_fixed=sum(d[1] for d in forest),
                           by_regions=dict(Counter(d[4] for d in seq))))
    return dict(scope='Balanced pentagon contact arrangements with R=0, before fillings and geometry.',
                P11_on='Exceptional h=2 vertex on a pentagon',
                P11_off='Exceptional h=2 vertex in a complementary region',
                max_overlap=max_q,min_V_11=min_11,connected=info,counts=counts,
                cpu_seconds=round(time.process_time()-start,3))


if __name__=='__main__':
    p=ArgumentParser(description=__doc__)
    p.add_argument('--max-q',type=int,default=6)
    p.add_argument('--min-11',type=int,default=50)
    p.add_argument('--output',type=Path)
    a=p.parse_args()
    doc=count(a.max_q,a.min_11)
    print(json.dumps(doc,indent=2))
    if a.output:
        a.output.write_text(json.dumps(doc,indent=2)+'\n')
