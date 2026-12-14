"""Exhaustive angular belts of K, and the anchored first-layer census.

Run with python3.10 research/parquet_k_belts.py. An angular belt records the
nonseed sectors at each vertex; it does not specify the neighboring facets.
"""
from collections import Counter
from functools import cache
import json

from flint import ctx

from parquet_belt_analysis import analyze_document
from parquet_face_domains import FACES, canonical_face, get_catalogue
from parquet_hp_outer import ball
from parquet_hp_window import boundary_transfer, quad_domain
from parquet_layer_belts import _fold, layer_spokes
from parquet_mixed_chains import REAL, four_states, tri_cos, trig
from parquet_mixed_edge_ranges import quad_constraints
from parquet_pentagon_bounds import FACE as P, RETIRED as BEFORE_P, incoming_folds, overlap
from parquet_trivalent_ring import stars
from parquet_trivalent_survey import move_pattern

FACE = (6, 6, 12, 4, 4, 12)
RETIRED = BEFORE_P | {canonical_face(P)}
Q = (3, 3, 3)
FIVE = (3, 3, 3, 3)
MAX_LABEL = 23


def check_cutoff():
    # An n>=24 sector is >=165 degrees and forces trivalence at a 90/120
    # seed corner. At the 150 eaves, every sector has label at most 11.
    # No residual mixed word contains such a label. Its edge therefore
    # spans the 4--4 or 6--6 edge. The triangle inequality and defect
    # leave only the third label 4 or 3, respectively.
    assert all(max(w) <= 12 for w in FACES if canonical_face(w) not in RETIRED)
    eaves = stars(12)
    assert all(max(s) <= 11 for s in eaves) and four_states(12) == [Q]
    cos162 = trig(20, True)[0]
    assert all(REAL.gt(tri_cos(12, *s, True), cos162) for s in eaves)
    assert REAL.gt(quad_domain(12, Q)[0], cos162)
    cos165 = trig(24, True)[0]
    # Along the other edge toward an eave, a 90/120 endpoint gives a
    # cosine <=cos165 or <=(4*cos165+1)/3, respectively.
    assert REAL.lt(cos165, cos162) and REAL.lt((4*cos165+1)/3, cos162)


def candidates():
    catalogue = get_catalogue(RETIRED)
    states = {f: [s for s in (*stars(f), *four_states(f)) if max(s) <= MAX_LABEL]
              for f in set(FACE)}
    states[4].append(FIVE)
    edges = []
    for f, g in zip(FACE, FACE[1:] + FACE[:1]):
        edges.append({s: [t for t in states[g] if catalogue.admits_edge(s[-1], t[0])
                          and overlap(incoming_folds(f, s[::-1]), incoming_folds(g, t))]
                      for s in states[f]})

    def extend(path):
        nxt = edges[len(path)-1][path[-1]]
        if len(path) == len(FACE):
            if path[0] in nxt and path <= move_pattern(path, 1, -1):
                yield path
        else:
            for state in nxt:
                yield from extend(path + (state,))

    for s in states[FACE[0]]:
        yield from extend((s,))


def intersect(first, second):
    a, b = first
    c, d = second
    return (c if REAL.lt(a, c) else a, d if REAL.gt(b, d) else b)


def transfer_image(label, state, interval):
    a, b = interval
    return boundary_transfer(label, state, b), boundary_transfer(label, state, a)


@cache
def check_symmetric_roof():
    # Read each 120 corner from the eave towards the common short top edge.
    # A common top fold forces the same 120 state and the same input fold.
    # Inverting the two identical eave transfers also forces equal side folds.
    eave = quad_domain(12, Q)
    previous = None
    for m in (3, 4, 5):
        state = (3, m, 3)
        window = intersect(eave, quad_domain(6, state))
        assert REAL.lt(window[0], 0) and REAL.gt(window[1], 0)
        image = transfer_image(6, state, window)
        if previous is not None:
            assert REAL.lt(image[1], previous[0])
        previous = image


def disjoint_transfers(label, left, right, interval, depth=0):
    """Prove two transfers never coincide; outward endpoints by monotonicity."""
    a, b = interval
    a1, b1 = transfer_image(label, left, interval)
    a2, b2 = transfer_image(label, right, interval)
    if REAL.lt(b1, a2) or REAL.lt(b2, a1):
        return
    assert depth < 12, (label, left, right)
    mid = (a+b)/2
    disjoint_transfers(label, left, right, (a, mid), depth+1)
    disjoint_transfers(label, left, right, (mid, b), depth+1)


def full_quad(belt):
    assert belt[2] == belt[5] == Q and all(belt[i] in ((3,3,3),(3,4,3),(3,5,3)) for i in (0,1))
    check_symmetric_roof()
    if belt[0] != belt[1]:
        return False
    left, right = belt[3], belt[4][::-1]
    eave = quad_domain(12, Q)
    common = intersect(intersect(eave, quad_domain(4, left)), quad_domain(4, right))
    if not REAL.lt(*common):
        return False
    if left != right:
        disjoint_transfers(4, left, right, common)
        return False
    # Any common side fold is transported through the eave; its image
    # must be in the top domain. Exhibit one such strictly interior value.
    x = (common[0] + common[1])/2
    top_input = boundary_transfer(12, Q, x)
    assert overlap((top_input, top_input), quad_domain(6, belt[0]))
    return True


def reverse(path):
    return tuple((f, s[::-1]) for f, s in reversed(path))


def fold_key(path):
    return *path[0], path[1:]


@cache
def anchored_roof(path):
    """Return the side folds or None when the trivalent roof anchors disagree."""
    at = [i for i, (_, s) in enumerate(path) if len(s) == 2]
    assert at
    for i, j in zip(at, at[1:]):
        mid = (i+j-1)//2
        left = fold_key(path[i:mid+1])
        right = fold_key(reverse(path[mid+1:j+1]))
        if not _fold(left, False).overlaps(_fold(right, False)) or _fold(left, True) != _fold(right, True):
            return None
    return _fold(fold_key(reverse(path[:at[0]+1])), True), _fold(fold_key(path[at[-1]:]), True)


def floor_five_interval(x):
    """Exact open floor-cosine interval of a 90,60,60,60,60 link at side fold x.

    In cyclic order u,w,m,z,v with uv=90, cut along vw. In triangle uvw
    put d=vw, beta=uvw and gamma=uwv. The four-link v,w,m,z has marked side
    d and three 60 sides. Its two angles at v,w have cosines t,T(t), where
    T is a decreasing involution. The triangle and four-link join strictly
    iff t>−cos(beta) and T(t)>−cos(gamma). The floor fold is beta+acos(t).
    """
    half, sine = trig(3, True)
    cd = sine*x
    sd = (1-cd*cd).sqrt()
    cb = half/sd
    sb = (1-cb*cb).sqrt()
    cg = -half*x/sd
    lo, hi = REAL(-1), REAL(1)
    for intercept, slope in quad_constraints(0, Q, lambda n: (cd, sd) if n == 0 else (half, sine)):
        if REAL.gt(slope, 0):
            low = -intercept/slope
            if REAL.gt(low, lo):
                lo = low
        elif REAL.lt(slope, 0):
            high = -intercept/slope
            if REAL.lt(high, hi):
                hi = high
        elif not REAL.gt(intercept, 0):
            return None
    if not REAL.lt(lo, hi) or not REAL.lt(-cg, hi):
        return None
    left = lo if REAL.gt(lo, -cb) else -cb
    right = hi
    if REAL.lt(lo, -cg):
        # Compute T(-cg) by splitting the four-link along wz. At w the
        # output angle is vwz + zwm by strict convexity.
        cq = cd*half - sd*sine*cg
        sq = (1-cq*cq).sqrt()
        c1 = (half-cd*cq)/(sd*sq)
        c2 = half*(1-cq)/(sine*sq)
        right = c1*c2 - ((1-c1*c1)*(1-c2*c2)).sqrt()
    if not REAL.lt(left, right):
        return None
    def cosine(t):
        return cb*t - sb*(1-t*t).sqrt()
    return cosine(left), cosine(right)


def free_single_five(state, interval, depth=0):
    """Exclude a five-link opposite the given ordinary floor state on this interval.

    Strict convexity: extending uw past w to w' with ww'=wm=60° puts
    w' farther from z than m is. Therefore w'.z<cos(60°). For state
    (6,3,3) the two floor links would instead force w'.z=cos(60°).
    """
    if state == (6, 3, 3):
        return
    a, b = interval
    c, d = transfer_image(4, state, interval)
    x = ball(a).union(ball(b))
    y = ball(c).union(ball(d))
    half, sine = trig(3, False)
    g = half*sine*(x-y) + sine*sine*(1-x*x).sqrt()*(1-y*y).sqrt()
    if g > half:
        return
    assert depth < 12, state
    mid = (a+b)/2
    free_single_five(state, (a, mid), depth+1)
    free_single_five(state, (mid, b), depth+1)


def five_feasible(belt):
    left, right = belt[4][::-1], belt[3]
    path = tuple((FACE[i], belt[i]) for i in (5,0,1,2))
    if all(len(s) == 3 for _, s in path):
        assert belt[2] == belt[5] == Q
        assert all(belt[i] in ((3,3,3),(3,4,3),(3,5,3)) for i in (0,1))
        check_symmetric_roof()
        if belt[0] != belt[1]:
            return False
        if left == right == FIVE:
            # Take x=0 on both side edges; both roof and floor admit this.
            eave_output = boundary_transfer(12, Q, REAL(0))
            assert overlap((eave_output, eave_output), quad_domain(6, belt[0]))
            assert floor_five_interval(REAL(0)) is not None
            return True
        state = right if left == FIVE else left
        assert len(state) == 3
        window = intersect(quad_domain(12, Q), quad_domain(4, state))
        if REAL.lt(*window):
            free_single_five(state, window)
        return False

    try:
        side = anchored_roof(path)
    except ValueError:
        return False
    if side is None:
        return False
    floor_bounds = []
    for s, x in zip((left, right), side):
        if not overlap((x, x), incoming_folds(4, s)):
            return False
        if s == FIVE:
            bounds = floor_five_interval(x)
            if bounds is None:
                return False
        elif len(s) == 2:
            y = tri_cos(4, *s[::-1], True)
            bounds = (y, y)
        else:
            y = boundary_transfer(4, s, x)
            bounds = (y, y)
        floor_bounds.append(bounds)
    return overlap(*floor_bounds)


def census():
    check_cutoff()
    angular = Counter()
    edgewise = Counter()
    rows = []
    for belt in candidates():
        has_five = FIVE in belt
        unanchored = all(len(s) == 3 for s in belt)
        category = 'degree_five' if has_five else 'all_quadrivalent' if unanchored else 'anchored'
        edgewise[category] += 1
        if has_five:
            if not five_feasible(belt):
                continue
        elif unanchored:
            if not full_quad(belt):
                continue
        else:
            try:
                layer_spokes(FACE, belt, exact=False)
                layer_spokes(FACE, belt, exact=True)
            except ValueError:
                continue
        angular[category] += 1
        row = {'index_in_category': angular[category], 'category': category, 'corner_states': belt}
        if category == 'anchored':
            layer = analyze_document({'seed': FACE, 'corner_states': belt, 'excluded_face_words': RETIRED})
            row.update({k:layer[k] for k in ('raw_after_exclusions','after_outer_links','after_positive_lengths','survivors')})
        rows.append(row)
    return {'seed': FACE, 'excluded_face_words': sorted(RETIRED), 'maximum_label_on_seed': MAX_LABEL,
            'after_individual_edge_tests': dict(edgewise), 'compatible_angular_belts': dict(angular), 'belts': rows}


if __name__ == '__main__':
    with ctx.workprec(192):
        print(json.dumps(census(), indent=2))
