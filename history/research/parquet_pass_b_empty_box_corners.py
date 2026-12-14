"""Recognize empty ordinary cores as coordinate boxes cut by eight diagonal planes.

All six axial planes may be redundant. Each active axial facet must be a
rectangle and at least one diagonal face must have word B. The finite angular
search is exhaustive up to rotation of one diagonal normal. Each accepted map
has exact integer supports and is independently reconstructed from their planes.
"""
import argparse
from collections import Counter
from fractions import Fraction
from functools import cache
import gzip
from itertools import combinations, permutations, product
import json
from math import lcm

from parquet_pass_b_vertex_parents import OUT, CoreTopology

CERTIFICATE = OUT / 'empty-box-corner-witnesses.json.gz'
NORMALS = list(product((-1, 1), repeat=3)) + [
    tuple(sign if j == i else 0 for j in range(3)) for i in range(3) for sign in (-1, 1)
]


def dot(u, v):
    return sum(a*b for a, b in zip(u, v))


def cross(u, v):
    a, b, c = u
    d, e, f = v
    return (b*f-c*e, c*d-a*f, a*e-b*d)


def turn(prev, center, following):
    """Exterior turn in the oriented central facet, classified by angle label."""
    normal = NORMALS[center]
    u = cross(normal, NORMALS[prev])
    v = cross(normal, NORMALS[following])
    if dot(cross(u, v), normal) <= 0:
        return None
    p = dot(u, v)
    if p == 0:
        return 4
    if 4*p*p == dot(u, u)*dot(v, v):
        return 6 if p > 0 else 3


TURNS = {k: [] for k in (3, 4, 6)}
for triple in permutations(range(len(NORMALS)), 3):
    label = turn(*triple)
    if label is not None:
        TURNS[label].append(triple)


@cache
def restricted(label, first, middle, last):
    masks = [0, 0, 0]
    for a, b, c in TURNS[label]:
        if first & (1<<a) and middle & (1<<b) and last & (1<<c):
            masks[0] |= 1<<a
            masks[1] |= 1<<b
            masks[2] |= 1<<c
    return masks


def obligations(t):
    return [(t.fid[t.twin[t.prev[d]]], t.fid[d], t.fid[t.twin[d]], angle)
            for d, angle in enumerate(t.label)]


def initial_domains(t):
    rectangles = []
    first_b = None
    for i, face in enumerate(t.faces):
        word = [t.label[d] for d in face]
        rect = word == [4]*4
        if not (rect or set(word) <= {3, 6}):
            return None
        rectangles.append(rect)
        if first_b is None and len(word) == 5 and sorted(word) == [3, 6, 6, 6, 6]:
            first_b = i
    if first_b is None or sum(rectangles) > 6 or len(rectangles)-sum(rectangles) > 8:
        return None
    domains = [(63 << 8) if r else 255 for r in rectangles]
    domains[first_b] = 1 << NORMALS.index((1, 1, 1))
    return domains


def assignments(domains, constraints, reduce_masks=restricted):
    while True:
        previous = domains[:]
        fixed = 0
        for mask in domains:
            if not mask:
                return
            if mask.bit_count() == 1:
                if fixed & mask:
                    return
                fixed |= mask
        for i, mask in enumerate(domains):
            if mask.bit_count() > 1:
                domains[i] &= ~fixed
        for a, b, c, label in constraints:
            reduced = reduce_masks(label, domains[a], domains[b], domains[c])
            if not reduced[0]:
                return
            domains[a], domains[b], domains[c] = reduced
        if domains == previous:
            break
    remaining = [(mask.bit_count(), i) for i, mask in enumerate(domains) if mask.bit_count() > 1]
    if not remaining:
        yield [mask.bit_length()-1 for mask in domains]
        return
    i = min(remaining)[1]
    choices = domains[i]
    while choices:
        bit = choices & -choices
        choices -= bit
        child = domains[:]
        child[i] = bit
        yield from assignments(child, constraints, reduce_masks)


def find_supports(t, normals, dictionary=NORMALS):
    # Scaling fixes the strictly positive slack to at least one. The numerical
    # solution is a proposal. Verification below uses integer arithmetic.
    from scipy.optimize import linprog
    size = len(normals) + 3*len(t.stars)
    eq, outside = [], []
    for j, star in enumerate(t.stars):
        facets = {t.fid[d] for d in star}
        start = len(normals) + 3*j
        for i, n in enumerate(normals):
            row = [0]*size
            row[i] = -1
            row[start:start+3] = dictionary[n]
            (eq if i in facets else outside).append(row)
    res = linprog([0]*size, A_ub=outside, b_ub=[-1]*len(outside),
                  A_eq=eq, b_eq=[0]*len(eq), bounds=(None, None), method='highs')
    if not res.success:
        raise RuntimeError('Angular assignment requires an exact feasibility decision')
    hs = [Fraction(float(x)).limit_denominator(1000000) for x in res.x[:len(normals)]]
    scale = lcm(*(x.denominator for x in hs))
    return [int(x*scale) for x in hs]


def verify(t, normals, hs):
    assert len(set(normals)) == len(normals) == len(t.faces) == len(hs)
    domains = initial_domains(t)
    assert domains and all(mask & (1<<n) for mask, n in zip(domains, normals))
    assert all(turn(normals[a], normals[b], normals[c]) == label for a,b,c,label in obligations(t))
    directions = [NORMALS[j] for j in normals]
    verify_supports(t, directions, hs)


def verify_supports(t, directions, hs):
    """Rebuild all vertices from integer supporting planes and check boundedness."""
    corners = set()
    for i,j,k in combinations(range(len(directions)), 3):
        u,v,w = directions[i],directions[j],directions[k]
        uv,vw,wu = cross(u,v),cross(v,w),cross(w,u)
        det = dot(u,vw)
        if not det:
            continue
        sign = 1 if det > 0 else -1
        point = [sign*(hs[i]*vw[s]+hs[j]*wu[s]+hs[k]*uv[s]) for s in range(3)]
        slack = [abs(det)*h-dot(n,point) for n,h in zip(directions,hs)]
        if min(slack) >= 0:
            corners.add(tuple(i for i,s in enumerate(slack) if s == 0))
    expected = {tuple(sorted(t.fid[d] for d in s)) for s in t.stars}
    assert corners == expected
    # The specified facets at each recorded vertex span R^3. Its bounded
    # incident polygonal facets account for every edge. As a separate boundedness
    # check, the recession cone has no extreme ray (nor any line).
    for a,b in combinations(directions,2):
        ray = cross(a,b)
        if any(ray):
            signs = [dot(ray,n) for n in directions]
            assert min(signs) < 0 < max(signs)


def run(replay):
    atlas = json.loads((OUT/'contact-atlas.json').read_bytes())
    cores, = (g['cores'] for g in atlas['classes'] if g['sites'] == 0)
    codes = json.loads(gzip.decompress((OUT/'residual-core-codes.json.gz').read_bytes()))
    witnesses = json.loads(gzip.decompress(CERTIFICATE.read_bytes())) if replay else {}
    counts, facets = Counter(), Counter()
    accepted = set()
    for uid in sorted(cores):
        t = CoreTopology(codes[uid])
        domains = initial_domains(t)
        if domains is None:
            counts['incompatible_facets'] += 1
            continue
        if replay and uid in witnesses:
            normals, hs = witnesses[uid]
        else:
            normals = next(assignments(domains, obligations(t)), None)
            if normals is None:
                counts['incompatible_angles'] += 1
                continue
            assert not replay, 'Missing positive angular assignment in the certificate'
            hs = find_supports(t, normals)
            witnesses[uid] = [normals, hs]
        verify(t, normals, hs)
        accepted.add(uid)
        facets[len(t.faces)] += 1
        counts['diagonal_only' if 4 not in t.label else 'with_rectangles'] += 1
    assert accepted == set(witnesses)
    assert {k for k in cores if {x[0] for x in codes[k]} == {3,6}} <= accepted
    assert counts == dict(incompatible_facets=1181, incompatible_angles=26,
                          diagonal_only=20, with_rectangles=596)
    if not replay:
        data = json.dumps(witnesses,sort_keys=True,separators=(',',':')).encode()
        CERTIFICATE.write_bytes(gzip.compress(data,mtime=0))
    print('Verified', len(accepted), 'of', len(cores), dict(counts))
    print('By number of facets:', sorted(facets.items()))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--build', action='store_true', help='regenerate integer support witnesses')
    run(replay=not parser.parse_args().build)
