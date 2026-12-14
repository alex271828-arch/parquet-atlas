"""Count angular belts of an equiangular 20-gon on the residual Z,A budget.

Run with python3.10 and python-flint. The face word of a panel is still
free. The two ends of its edge must occur in a common allowed word and
must yield the same dihedral. The full-domain quadrivalent link
involution and the continuation arguments are in the large-face proof.
"""
import json
from functools import cache
from itertools import combinations_with_replacement, permutations
from math import gcd
from pathlib import Path

from parquet_face_domains import get_catalogue
from parquet_gj_angle_checks import angle, between, c, fold_cosine, s
from parquet_mixed_chains import REAL, quad_step
from parquet_trivalent_survey import move_pattern
from parquet_z_trivalent import A, FACE, ORDINARY, RETIRED


N = 20
CATALOGUE = get_catalogue(RETIRED)
QUAD = (3, 3, 3)
OUT = Path(__file__).resolve().parents[1] / 'output' / 'parquet-c20-belts.json'


def oriented_stars(n=N, labels=ORDINARY):
    # A link has perimeter < 2pi and each side is shorter than its complement.
    # Four or more external sectors consume at least 240 degrees before the seed.
    rows = set()
    for size in range(2, 5):
        for fan in combinations_with_replacement(labels, size):
            perimeter = angle(n) + sum(map(angle, fan))
            if 2 * angle(n) < perimeter < 2:
                rows.update(permutations(fan))
    return sorted(rows)


def transitions(stars, check_folds, n=N, catalogue=CATALOGUE):
    limit = s(n) / ((1 - c(n)) * REAL(3).sqrt())
    assert fold_cosine(n, 3, 6) == -limit and fold_cosine(n, 6, 3) == limit
    def matches(left, right):
        if not catalogue.admits_edge(left[-1], right[0]):
            return False
        if not check_folds:
            return True
        # At a quadrivalent link the admissible cosines form (-limit,+limit)
        # at either edge. In a full quadrivalent cycle the next fold is
        # obtained by an involution. N is even, so every initial fold returns.
        if left == right == QUAD:
            return True
        if left == QUAD:
            return between(-limit, fold_cosine(n, right[0], right[-1]), limit)
        if right == QUAD:
            return between(-limit, fold_cosine(n, left[-1], left[0]), limit)
        return fold_cosine(n, left[-1], left[0]) == fold_cosine(n, right[0], right[-1])
    return {a: tuple(b for b in stars if matches(a, b)) for a in stars}


def dihedral_counts(graph, n):
    """Burnside count for an even ring. Reflection also reverses each fan."""
    assert n % 2 == 0
    assert all(a[::-1] in graph[b[::-1]] for a in graph for b in graph[a])
    @cache
    def walks(a, b, length):
        if length == 0:
            return int(a == b)
        return sum(walks(t, b, length - 1) for t in graph[a])
    rotations = [sum(walks(a, a, gcd(n, i)) for a in graph) for i in range(n)]
    fixed = [a for a in graph if a == a[::-1]]
    vertices = sum(walks(a, b, n//2) for a in fixed for b in fixed)
    edges = sum(walks(a, b, n//2-1) for a in graph if a in graph[a[::-1]]
                for b in graph if b[::-1] in graph[b])
    numerator = sum(rotations) + (n//2) * (vertices + edges)
    assert numerator % (2*n) == 0
    return dict(labelled=rotations[0], rotations=rotations, vertex_reflection=vertices,
                edge_reflection=edges, up_to_dihedral=numerator//(2*n))


def closed_rings(graph, n):
    def extend(path):
        if len(path) == n:
            if path[0] in graph[path[-1]]:
                yield path
            return
        for fan in graph[path[-1]]:
            yield from extend(path + (fan,))
    return [r for a in graph for r in extend((a,))]


def representatives(rings):
    return sorted({min(move_pattern(r, i, sign) for i in range(len(r)) for sign in (1, -1))
                   for r in rings})


def continuation_checks():
    half = REAL(1)/2
    chord = REAL(3)/4 + (half + 2*c(N))**2
    cutoff = 2 - 2*c(5)
    limit = fold_cosine(N, 6, 3)
    fixed = -s(40) / ((1-c(40)) * REAL(3).sqrt())
    def step(x):
        x = REAL(x)
        return quad_step(N, QUAD, (x, (1-x*x).sqrt()), True)
    def upper_fans(a):
        return [p for p in combinations_with_replacement(ORDINARY, 2)
                if angle(a) < sum(map(angle, p)) < 1]

    checks = {
        'Q: strict endpoints are rejected': step(-limit) is None and step(limit) is None,
        'Q: symmetric antiprism fold fixes itself': step(fixed)[0] == fixed,
        'Q: asymmetric fold returns after two steps': step(0)[0] != 0 and step(step(0)[0])[0] == 0,
        'T(3,8): obtuse gap exceeds 90 degrees': REAL.lt(c(N)-c(8), 0),
        'T(3,5): triangular upright gap exceeds 60 degrees': REAL.gt(c(5)-c(N), half),
        'T(3,5): trapezoid upright gap exceeds 120 degrees': REAL.lt(c(N)-c(5), -half),
        'T(3,6), Q: mixed apex exceeds 108 degrees': REAL.gt(chord, cutoff),
        'T(3,6), Q: double-obtuse gap exceeds 108 degrees': between(-half, c(N)+half, c(5)),
        'Q: trihedral 6,6 apex excluded': REAL.lt((1+4*c(N))/3, -REAL(1)/3),
        'Q: above 144 degrees the 3,5 cap triangle has gap above 60 degrees': c(5)-c(10) == half,
        'Q: above 144 degrees the 3,5 cap trapezoid has gap above 120 degrees': c(10)-c(5) == -half,
        'T(3,6): split section fan domains': upper_fans(10) == [(3, 4), (3, 5)] and upper_fans(N) == [(3, 5)],
        'T(3,6): equal opposite 5 labels, different section angles': fold_cosine(10, 5, 3) != fold_cosine(N, 5, 3),
        'T(3,6): different section angles across common angle 3':
            between(fold_cosine(10, 3, 5), fold_cosine(N, 3, 5), fold_cosine(10, 3, 4)),
        'T(3,6): uniform decagon forces same opposite label': fold_cosine(10, 3, 4) != fold_cosine(10, 3, 5),
        'Cap gap left by a 120 and a 108 degree sector admits no angle between 120 and 132':
            all(not (angle(6) < angle(a) < 2-angle(6)-angle(5)) for a in ORDINARY),
    }
    for name, result in checks.items():
        if not result:
            raise AssertionError(name)
    return list(checks)


def census():
    stars = oriented_stars()
    raw = transitions(stars, False)
    folded = transitions(stars, True)
    # The interval calculation never leaves an unresolved tri--quad match.
    assert folded[QUAD] == (QUAD,) and all(QUAD not in s for a,s in folded.items() if a != QUAD)
    # Check both reflection axes against explicit orbit enumeration at small n.
    for g in (raw, folded):
        for n in (4, 6):
            assert len(representatives(closed_rings(g, n))) == dihedral_counts(g, n)['up_to_dihedral']
    rings = closed_rings(folded, N)
    reps = representatives(rings)
    endpoints = dihedral_counts(raw, N)
    # Merge the mutually compatible endpoint labels 3 and 6. The 4-loop
    # is isolated; the block on {3,6},5,8 has spectrum 0,(3±sqrt(17))/2.
    root = REAL(17).sqrt()
    assert endpoints['labelled'] == 1 + ((3+root)/2)**N + ((3-root)/2)**N
    angular = dihedral_counts(folded, N)
    assert len(rings) == angular['labelled'] and len(reps) == angular['up_to_dihedral']
    return dict(seed=N, ordinary=ORDINARY, mixed=[FACE, A], oriented_fans=stars,
                edges_before_folds=endpoints, edges_after_folds=angular,
                exact_transitions=[dict(incoming=a, following=folded[a]) for a in stars],
                angular_rings=reps, quadrivalent_open_cosine_interval='(-tan(pi/20)/sqrt(3), tan(pi/20)/sqrt(3))',
                strict_antiprism_cosine='-tan(pi/40)/sqrt(3)', continuation_sign_checks=continuation_checks())


if __name__ == '__main__':
    result = census()
    OUT.write_text(json.dumps(result, separators=(',', ':'))+'\n')
    print('Endpoint-compatible:', result['edges_before_folds']['up_to_dihedral'],
          'Fold-compatible:', result['edges_after_folds']['up_to_dihedral'])
