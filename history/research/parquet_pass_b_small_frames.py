"""Recognize the reflected-cube supporting-plane families among the 807 cores."""
import argparse
from collections import Counter
from functools import cache, reduce
from itertools import permutations, product
import gzip
import json
from math import gcd

from parquet_pass_b_empty_box_corners import (
    CERTIFICATE as BOX_CERTIFICATE, assignments, cross, dot, find_supports,
    obligations, verify_supports,
)
from parquet_pass_b_empty_constructions import empty_targets
from parquet_pass_b_vertex_parents import CoreTopology, OUT

WITNESSES = OUT / 'empty-reflected-cube-witnesses.json.gz'


def reflect(normal):
    """Primitive integral representative after reflection in x+y+z=0."""
    v = [3*x - 2*sum(normal) for x in normal]
    g = reduce(gcd, v)
    return tuple(x//g for x in v)


def unit_directions():
    axes = [tuple(sign if i == j else 0 for i in range(3))
            for j in range(3) for sign in (-1, 1)]
    diagonal = list(product((-1, 1), repeat=3))
    equator = set(permutations((1, 1, -2))) | set(permutations((-1, -1, 2)))
    diag = sorted(set(diagonal) | {reflect(n) for n in diagonal})
    outer = sorted(set(axes) | {reflect(n) for n in axes})
    return diag, outer, sorted(equator)


DIAGONAL, AXIAL, EQUATOR = unit_directions()
DIRECTIONS = DIAGONAL + AXIAL + EQUATOR
SMALL = len(DIAGONAL) + len(AXIAL)


def turn(a, b, c):
    n = DIRECTIONS[b]
    u, v = cross(n, DIRECTIONS[a]), cross(n, DIRECTIONS[c])
    if dot(cross(u, v), n) <= 0:
        return None
    scalar = dot(u, v)
    if scalar == 0:
        return 4 if b >= len(DIAGONAL) else None
    if b < len(DIAGONAL) and 4*scalar**2 == dot(u, u)*dot(v, v):
        return 6 if scalar > 0 else 3
    return None


TURNS = {3: [], 4: [], 6: []}
for triple in permutations(range(len(DIRECTIONS)), 3):
    angle = turn(*triple)
    if angle is not None:
        TURNS[angle].append(triple)


@cache
def restrict(label, first, middle, last):
    x = y = z = 0
    for a, b, c in TURNS[label]:
        if (first >> a) & (middle >> b) & (last >> c) & 1:
            x |= 1 << a
            y |= 1 << b
            z |= 1 << c
    return x, y, z


def initial(t, num_directions):
    if set(t.label) - {3, 4, 6}:
        return None
    rect = [all(t.label[d] == 4 for d in face) for face in t.faces]
    if sum(rect) > num_directions-len(DIAGONAL) or rect.count(False) > len(DIAGONAL):
        return None
    diag_mask = (1 << len(DIAGONAL))-1
    domains = [((1 << num_directions)-1) ^ diag_mask if r else diag_mask for r in rect]
    chosen = next(i for i, face in enumerate(t.faces)
                  if sorted(t.label[d] for d in face) == [3,6,6,6,6])
    # Coordinate permutations, central inversion and the reflection preserve both
    # dictionaries. The diagonals form two orbits under these symmetries.
    unseen = set(DIAGONAL)
    domains[chosen] = 0
    while unseen:
        n = min(unseen)
        domains[chosen] |= 1 << DIAGONAL.index(n)
        unseen -= {tuple(s*x for x in p)
                   for m in (n, reflect(n)) for p in permutations(m) for s in (-1,1)}
    return domains


def check_map(t, k, witnesses, num_directions, rebuilding):
    domains = initial(t, num_directions)
    if domains is None:
        return False
    record = witnesses.get(k)
    if record is not None and max(record[0]) < num_directions:
        ns, hs = record
    else:
        ns = next(assignments(domains[:], obligations(t), restrict), None)
        if ns is None:
            return False
        # On this cohort every angular compatibility has an exact positive
        # witness. Consequently no numerical rejection is used in the count.
        assert rebuilding, 'Missing positive support witness'
        hs = find_supports(t, ns, DIRECTIONS)
        witnesses[k] = [ns, hs]
    assert len(ns) == len(set(ns)) == len(hs) == len(t.faces)
    assert all(mask & (1 << n) for n, mask in zip(ns, domains))
    assert all(turn(ns[a], ns[b], ns[c]) == k for a,b,c,k in obligations(t))
    verify_supports(t, [DIRECTIONS[n] for n in ns], hs)
    return True


def run(rebuilding=False):
    data = json.loads(gzip.decompress((OUT/'residual-core-codes.json.gz').read_bytes()))
    boxes = set(json.loads(gzip.decompress(BOX_CERTIFICATE.read_bytes())))
    ids = {k for k in empty_targets()-boxes if max(d[0] for d in data[k]) <= 6}
    assert len(ids) == 807
    witnesses = {} if rebuilding else json.loads(gzip.decompress(WITNESSES.read_bytes()))
    sizes = Counter()
    accepted = set()
    for k in sorted(ids):
        t = CoreTopology(data[k])
        for name, count in [('two cubic frames', SMALL),
                            ('with equatorial planes', len(DIRECTIONS))]:
            if check_map(t, k, witnesses, count, rebuilding):
                sizes[name] += 1
                accepted.add(k)
                break
    assert witnesses.keys() == accepted
    assert sizes == {'two cubic frames': 589, 'with equatorial planes': 10}
    if rebuilding:
        raw = json.dumps(witnesses, sort_keys=True, separators=(',', ':')).encode()
        WITNESSES.write_bytes(gzip.compress(raw, mtime=0))
    print(dict(sizes), 'total', len(accepted), 'outside', len(ids-accepted))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--build', action='store_true')
    run(parser.parse_args().build)
