"""Test the long-base forest on the saved U and Q932 frontier disks.

A lookahead enumerates placements of one additional Z incident to an exposed
edge. Each other corner can meet any distinct boundary vertex or be new.
Shared vertices follow the opposite cyclic order of the boundary. No fixed
folds are imposed. Counts concern placements on indexed disks.
"""
from collections import Counter, defaultdict
from itertools import permutations, product
import gzip
import json
from pathlib import Path

OUT = Path(__file__).resolve().parents[1] / 'output'
Z = (3, 3, 6, 6)
ANGLES = {3: 60, 4: 90, 5: 108, 6: 120}


def read(path):
    with (gzip.open(path, 'rt') if path.suffix == '.gz' else path.open()) as f:
        return json.load(f)


def cycles(seq):
    return [seq[i:] + seq[:i] for i in range(len(seq))]


def facets(fs):
    return [(tuple(r), tuple(w)) for r, w in fs]


def edges(r):
    return list(zip(r, r[1:] + r[:1]))


def rim(fs):
    darts = {e for r, w in fs for e in edges(r)}
    assert len(darts) == sum(len(r) for r, w in fs)
    border = {a: b for a, b in darts if (b, a) not in darts}
    ring = [min(border)]
    while border[ring[-1]] != ring[0]:
        ring.append(border[ring[-1]])
    assert len(ring) == len(border)
    return tuple(ring)


def directed_cycle(fs):
    incidence = defaultdict(list)
    longs = {}
    for i, (r, w) in enumerate(fs):
        for j, e in enumerate(edges(r)):
            key = tuple(sorted(e))
            incidence[key].append(i)
            if len(w)==4 and set(w)=={3,6} and w[j]==w[(j+1)%4]==3:
                longs[i] = key
    outgoing = {}
    for i, e in longs.items():
        neigh = [j for j in incidence[e] if j != i]
        assert len(neigh) <= 1
        if neigh and neigh[0] in longs and longs[neigh[0]] != e:
            outgoing[i] = neigh[0]
    for i in outgoing:
        path = []
        while i in outgoing:
            if i in path:
                return path[path.index(i):]
            path.append(i)
            i = outgoing[i]
    return []


def admissible(fs, base_targets):
    """Necessary incidence, curvature and marked seed-star conditions."""
    sectors = defaultdict(list)
    he = set()
    for r, w in fs:
        for j, (v, b) in enumerate(edges(r)):
            if (v, b) in he:
                return False
            he.add((v, b))
            sectors[v].append((r[j-1], b, w[j]))
    for v, entries in sectors.items():
        if sum(ANGLES[t] for p, q, t in entries) >= 360:
            return False
        target = base_targets.get(v)
        if target:
            if len(entries) > len(target):
                return False
            # The first sector at a seed vertex belongs to the root.
            # Traversing sectors p->q gives the reversed exterior fan.
            for others in permutations(range(1, len(target)), len(entries)-1):
                positions = (0,) + others
                if any(target[i] != t for i, (p,q,t) in zip(positions,entries)):
                    continue
                if all((j-i) % len(target)==1 for i, (_,q,_) in zip(positions,entries)
                       for j, (p,_,_) in zip(positions,entries) if p==q):
                    break
            else:
                return False
        start = {p for p,q,t in entries} - {q for p,q,t in entries}
        end = {p:q for p,q,t in entries}
        visited = set()
        for u in start:
            while u in end:
                visited.add(u)
                u = end[u]
        if visited and len(visited) != len(entries):
            return False
        if not visited:
            u = entries[0][0]
            while u not in visited:
                visited.add(u)
                u = end[u]
            if len(visited) != len(entries) or len(visited) < 3:
                return False
    return True


def placements(fs, border):
    """Canonical vertex/angle cycles for Z including all its edge contacts."""
    index = {a:i for i,a in enumerate(border)}
    existing = [(set(r),{frozenset(e) for e in edges(r)}) for r,w in fs]
    seen = set()
    for a, b in edges(border):
        options = [v for v in border if v not in (a,b)] + [None]
        for c, d in product(options, repeat=2):
            if c is not None and c==d:
                continue
            v = (b,a,c,d)
            old = [index[y] for y in v if y is not None]
            if sum(x<y for x,y in edges(old))!=1:
                continue
            es = {frozenset(e) for e in edges(v) if None not in e}
            vert = set(v) - {None}
            if any(len(z:=verts & vert)>1 and
                   (len(z)>2 or frozenset(z) not in es.intersection(old_es))
                   for verts,old_es in existing):
                continue
            for w in cycles(Z):
                # -1 is a new corner; give each fresh vertex a unique ID
                # after choosing a cyclic representative.
                key = min(cycles(tuple(zip((-1 if x is None else x for x in v),w))))
                if key in seen:
                    continue
                seen.add(key)
                yield tuple(-1-j if x < 0 else x for j,(x,t) in enumerate(key)), tuple(t for x,t in key)


def check(fs, target):
    ring = rim(fs)
    base = dict(zip(fs[0][0], ((5, *f[::-1]) for f in target)))
    assert admissible(fs, base)
    result = Counter()
    witness = None
    initial = directed_cycle(fs)
    if not initial:
        for f in placements(fs, ring):
            candidate = fs+[f]
            if not admissible(candidate,base):
                continue
            result['placements'] += 1
            if bad := directed_cycle(candidate):
                result['strict_cycle'] += 1
                if witness is None:
                    witness = dict(new_face=f, strict_cycle=bad)
    return dict(faces=len(fs), rim=len(ring), initial_cycle=initial,
                placements=result['placements'], rejected=result['strict_cycle'], example=witness)


def run():
    belts = read(OUT/'parquet-pass-5.json')['belts']
    archive = OUT.parent/'tmp'/'parquet-c5-anchored'
    anchored = read(OUT/'parquet-c5-anchored-five.json.gz')['groups']['strict_free']
    rows = {}
    for name,r in belts.items():
        if name.startswith('U') and 'open' in r['closure_status']:
            i = int(name[1:])
            cases = read(archive/f'arc-final-{i}-0.json.gz')
            assert not cases['stats']['pending']
            rows[name] = [check(facets(fs),anchored[i-1]) for fs in cases['free']]
    ring = read(OUT/'parquet-c5-quad.json.gz')['rows'][931]['ring']
    pairs = read(OUT/'parquet-c5-q932-self-pair.json.gz')['patches']
    # Read the full rooted stars from each glued patch. Both marks are closed.
    rows['Q932'] = [check(facets(p['faces']),ring) for p in pairs]
    return rows


if __name__=='__main__':
    rows = run()
    (OUT/'parquet-c5-z-forest-frontiers.json').write_text(json.dumps(rows,indent=2)+'\n')
    print({k:[(r['faces'],r['placements'],r['rejected']) for r in rs] for k,rs in rows.items()})
