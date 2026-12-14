"""A continuous first-layer obstruction on the all-quadrivalent (5,5) belt.

Use the mixed 6--12 edge and an adjacent 12--12 edge. Consecutive equal,
reversible quadrivalent links imply all mixed seed edges have one cosine x.
At the 6 the corner-only face is an equiangular pentagon after retirement.
At a 12 its angles next to the seed belong to {3,6,12}. Every edge panel
has two initial 3s, so is a triangle or the trapezoid (3,3,6,6).

A triangular edge panel identifies two spoke ends; their combined outer
chain has three known sectors. A trapezoid has distinct spoke ends and two
known sectors at each end. We even allow independently choosing each far
angle, whether or not the two choices fit the same corner face. If on a
closed interval either edge has no possible panel for any choices, this
excludes every assignment throughout that interval, including isolated roots.
"""
from collections import Counter
from fractions import Fraction
from itertools import combinations_with_replacement, product

from flint import arb, ctx

from parquet_hp_outer import sin_from_cos
from parquet_hp_window import quad_domain
from parquet_layer_belts import _corner_words, _edge_words
from parquet_layer_links import interval_outer_link
from parquet_mixed_chains import REAL
from parquet_trivalent_ring import trig_ball


def retained(word):
    # A slot has a 3 or a 5 at the seed, so no equiangular 30-gon is at issue.
    return 30 not in word and not (len(word) == 11 and word.count(12) == 10
                                   and word.count(6) == 1)


def raw_census():
    from parquet_octagon_layers import orbit, stabilizer

    A, Q = (3,5,3), (3,3,3)
    belt = (A,A,Q,Q)*2
    group = stabilizer(belt)
    panels = list(product(_edge_words(3,3), repeat=8))
    domains = [tuple(w for w in _corner_words(s[1]) if retained(w)) for s in belt]
    corners = list(product(*domains))
    # The action separates on the panel words and the corner-only words.
    # Count the two factors independently, using invariant placeholders.
    triangles, empty = (Q,)*8, ((),)*8
    fixed, triangle_fixed = [], []
    for sym in group:
        fixed_panels = [p for p in panels if (p,empty) in orbit((p,empty), (sym,))]
        corner_count = sum((triangles,c) in orbit((triangles,c), (sym,)) for c in corners)
        fixed.append(len(fixed_panels)*corner_count)
        triangle_fixed.append(sum(Q in (p[0],p[4]) for p in fixed_panels)*corner_count)
    assert sum(fixed) % len(group) == sum(triangle_fixed) % len(group) == 0
    return {'indexed': len(panels)*len(corners), 'symmetries_offset_direction': group,
            'fixed_indexed_counts': fixed, 'up_to_symmetry': sum(fixed)//len(group),
            'with_a_triangle_on_a_6_6_edge_up_to_symmetry': sum(triangle_fixed)//len(group)}


def spoke_cosines(face, middle, x):
    """Interval versions of quad_step and the two diagonal cosine identities.

    Start at the mixed edge, then traverse the seed angle toward the
    6--6 or 12--12 edge. By reversibility, the same formulas apply at
    both ends of every like-label edge. The square-root sign below is
    the strictly convex branch of quad_step.
    """
    cf, sf = trig_ball(face)
    c, s = trig_ball(3)
    cm, sm = trig_ball(middle)
    t = c*cf + s*sf*x
    ell = (c - t*cf)/sf
    h = s*sin_from_cos(x)
    p = (cm - t*c)/s
    norm = ell*ell + h*h
    assert norm > 0
    disc = norm - p*p
    # Only the geometrically admissible x values within the input box
    # matter. At those values the discriminant is nonnegative, including
    # a zero limit at an endpoint of the strict parameter domain.
    root = disc.sqrt() if disc > 0 else arb(0).union(disc.upper().max(0).sqrt())
    y = (ell*p - h*root)/norm

    def spoke(opposite_edge):
        return (cf*c + sf*s*opposite_edge - c*cm)/(s*sm)

    return spoke(x), spoke(y)  # like-label edge spoke, mixed-edge spoke


def edge_possible(left, right, left_fold, right_fold):
    if interval_outer_link((left,3,right), (left_fold,right_fold)) is not False:
        return True
    return (interval_outer_link((left,6), (left_fold,)) is not False and
            interval_outer_link((6,right), (right_fold,)) is not False)


def certify():
    at_twelve = [w for w in _corner_words(3) if retained(w)]
    assert len(at_twelve) == 8
    assert [w for w in _corner_words(5) if retained(w)] == [(5,)*5]
    assert set(_edge_words(3,3)) == {(3,3,3), (3,3,6,6)}
    corners = tuple(sorted({a for w in at_twelve for a in (w[1],w[-1])}))
    assert corners == (3,6,12)
    pairs = tuple(combinations_with_replacement(corners, 2))
    lo, hi = quad_domain(12, (3,3,3))
    other_lo, other_hi = quad_domain(6, (3,5,3))
    assert REAL.lt(other_lo, lo) and REAL.lt(other_hi, hi)
    assert REAL.lt(REAL(-5)/32, lo) and REAL.gt(REAL(2)/32, other_hi)
    # Intervals are [a/2**n, b/2**n]. The starting box strictly contains
    # the admissible interval; bisect both endpoints using integer arithmetic.
    excluded = Counter()
    leaves = []
    max_depth = 0
    with ctx.workprec(160):
        boxes = [(-5,2,5)]
        while boxes:
            a,b,n = boxes.pop()
            x = (arb(a)/2**n).union(arb(b)/2**n)
            _, mixed6 = spoke_cosines(6,5,x)
            center12, mixed12 = spoke_cosines(12,3,x)
            if not any(edge_possible(5,r,mixed6,mixed12) for r in corners):
                reason = 'mixed_edge'
            elif not any(edge_possible(l,r,center12,center12) for l,r in pairs):
                reason = '12_12_edge'
            else:
                if n >= 45:
                    raise ArithmeticError(f'Unresolved x interval {x}')
                boxes.extend(((2*a,a+b,n+1), (a+b,2*b,n+1)))
                continue
            excluded[reason] += 1
            leaves.append((Fraction(a,2**n), Fraction(b,2**n), reason))
            max_depth = max(max_depth, n-5)
    leaves.sort()
    assert leaves[0][0] == Fraction(-5,32) and leaves[-1][1] == Fraction(1,16)
    assert all(end == following[0] for (_, end, _), following in zip(leaves, leaves[1:]))
    return {'parameter': 'cosine of mixed-edge interior dihedral',
            'starting_closed_box': ['-5/32','1/16'],
            'boxes_excluded_by': dict(excluded), 'max_bisections': max_depth,
            'closed_interval_cover': [(str(lo),str(hi),reason) for lo,hi,reason in leaves]}


def census():
    from parquet_octagon_all_quad import FACE, all_quadrivalent_rings
    from parquet_octagon_55_central import certify as central_check

    raw = raw_census()
    assert raw['up_to_symmetry'] == 263424
    # The contradiction only uses one pentagon-bearing 6 next to a pair
    # of 12s. Recognize the same window without assuming the opposite pair
    # of 6s has middle label 5.
    covered = set()
    for ring in all_quadrivalent_rings():
        for i in range(len(FACE)):
            ids = tuple((i+j) % len(FACE) for j in range(3))
            if (tuple(FACE[j] for j in ids) == (6,12,12)
                    and tuple(ring[j] for j in ids) == ((3,5,3),(3,3,3),(3,3,3))):
                covered.add(tuple(sorted((ring[0][1],ring[4][1]))))
    return {'belt': [5,5], 'seed': [6,6,12,12]*2, 'raw_face_word_assignments': raw,
            'central_6_6_edge': central_check(), 'outer_vertex_obstruction': certify(),
            'surviving_first_layers_up_to_symmetry': 0, 'survivors_determining_x': 0,
            'survivors_admitting_an_interval_of_x': 0,
            'all_quadrivalent_belts_with_the_same_excluded_window': sorted(covered)}


if __name__ == '__main__':
    import json
    print(json.dumps(census(), indent=2))
