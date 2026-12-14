"""Common outer-vertex fold tests for the all-quadrivalent (3,3) octagon belt."""

from fractions import Fraction
from functools import cache

from flint import arb, arb_series, ctx, fmpq

from parquet_hp_window import quad_domain
from parquet_layer_links import _interval_convex, cross, interval_outer_link, outer_chains
from parquet_mixed_chains import REAL, trig
from parquet_octagon_44_roots import COVER, _mixed_spoke_on_isolator, rational, root_ball
from parquet_octagon_55_windows import spoke_cosines
from parquet_octagon_all_quad import FACE
from parquet_trivalent_ring import trig_ball


# An end of a spoke is described by its seed corner and whether the
# incident seed edge is mixed. In order: 6 equal, 6 mixed, 12 equal, 12 mixed.
SPOKES = tuple(tuple(2*int(n == 12) + int(n != FACE[(i+d) % 8]) for d in (-1, 1))
               for i, n in enumerate(FACE))
CHAIN = (3, 3, 6)
EQUAL_SIX_PAIR = ((6, 6), (0,))
# Each proposed isolator is independently checked. Entries give its lower
# endpoint in millionths, the two chain folds, and the closing sector.
ROOTS = {
    'A': (-110636, (1, 3), 5),
    'B': (-78876, (3, 1), 5),
    'C': (-78690, (0, 0), 4),
    'D': (-849, (2, 2), 5),
}


def isolator(name):
    k = ROOTS[name][0]
    return Fraction(k, 10**6), Fraction(k+1, 10**6)


def signature(assignment):
    """Identify identical local tests, including reversal of a link."""
    return frozenset(min((s, f), (s[::-1], f[::-1]))
                     for s, f in outer_chains(*assignment, SPOKES))


def evaluations(features, x):
    spokes = spoke_cosines(6, 3, x) + spoke_cosines(12, 3, x)
    return {feature: interval_outer_link(labels, tuple(spokes[i] for i in folds))
            for feature in features for labels, folds in (feature,)}


def _equal_spoke(n, x):
    a = fmpq(n-2, n)
    return (2*arb.cos_pi_fmpq(a) - 1 + x*(2*arb(3).sqrt()*arb.sin_pi_fmpq(a)))/3


def _gap(folds, x):
    """End-ray dot product for the 60,60,120 chain; supports Arb derivatives."""
    a, b = folds
    if a == b:
        q = _equal_spoke(6 if a == 0 else 12, x)
        return (5-9*q*q)/8
    mixed = {1: _mixed_spoke_on_isolator(6, 3, x), 3: _mixed_spoke_on_isolator(12, 3, x)}
    u, v = mixed[a], mixed[b]
    return (-1 + 3*(v-u) + 6*(1-u*u).sqrt()*(1-v*v).sqrt() - 3*u*v)/8


def _rays(labels, folds):
    c, s = trig_ball(labels[0])
    rays = [(arb(1), arb(0), arb(0)), (c, s, arb(0))]
    for n, x in zip(labels[1:], folds):
        p, u = rays[-2:]
        v = tuple((a-c*b)/s for a, b in zip(p, u))
        normal = tuple(a/s for a in cross(p, u))
        c, s = trig_ball(n)
        sin_x = (1-x*x).sqrt()
        rays.append(tuple(c*a+s*(x*b+sin_x*d) for a, b, d in zip(u, v, normal)))
    return rays


def radical_root(name):
    """Closed forms for the two equal-spoke roots in FLINT real algebraic numbers."""
    sqrt5 = REAL(5).sqrt()
    if name == 'C':
        return (2-sqrt5)/3
    if name == 'D':
        # d_12 = -sqrt(5 - 8 cos(108 degrees))/3.
        d = -(3+2*sqrt5).sqrt()/3
        cf, sf = trig(12, True)
        return (3*d - 2*cf + 1)/(2*REAL(3).sqrt()*sf)
    raise ValueError(f'{name} is a mixed-spoke root')


def _check_radical(name, bracket):
    value = radical_root(name)
    low, high = (REAL(rational(q)) for q in bracket)
    assert REAL.lt(low, value) and REAL.lt(value, high)
    f = 6 if name == 'C' else 12
    c, s = trig(f, True)
    d = (2*c - 1 + 2*REAL(3).sqrt()*s*value)/3
    assert (5-9*d*d)/8 == trig(ROOTS[name][2], True)[0]
    if name == 'C':
        # The two 120-degree sectors also force one sector. Their gap
        # cosine (1+3d)/4 is affine in x, and equals cos(108) here.
        assert (1+3*d)/4 == trig(5, True)[0]


def _isolate(name):
    _, folds, label = ROOTS[name]
    lo, hi = isolator(name)
    x = root_ball((lo, hi))
    for n in (6, 12):
        domain = quad_domain(n, (3, 3, 3))
        assert REAL.lt(domain[0], REAL(rational(lo))) and REAL.lt(REAL(rational(hi)), domain[1])
    spokes = spoke_cosines(6, 3, x) + spoke_cosines(12, 3, x)
    rays = _rays(CHAIN, tuple(spokes[i] for i in folds))
    assert _interval_convex(rays) is True
    g = _gap(folds, x)
    assert g.overlaps(rays[-1][0]) and -1 < g and g < 1
    # The known sectors total 240 degrees. Only a single sector, of
    # label <6, can complete the link while keeping positive curvature.
    assert (2*arb.pi()/(arb.pi()-g.acos())).unique_fmpz() == label < 6
    target = arb.cos_pi_fmpq(fmpq(label-2, label))
    derivative = _gap(folds, arb_series([x, 1], 2))[1]
    assert derivative > 0 or derivative < 0
    sign = 1 if derivative > 0 else -1

    def residual(q):
        return sign*(_gap(folds, arb(rational(q)))-target)

    assert residual(lo) < 0 and residual(hi) > 0
    if name == 'C':
        pair_gap = (1+3*spokes[0])/4
        assert _interval_convex(_rays((6, 6), (spokes[0],))) is True
        assert (2*arb.pi()/(arb.pi()-pair_gap.acos())).unique_fmpz() == 5
    for _ in range(90):
        middle = (lo+hi)/2
        value = residual(middle)
        if value > 0:
            hi = middle
        elif value < 0:
            lo = middle
        else:
            raise ArithmeticError(f'Unresolved bisection at {middle}')
    if name in ('C', 'D'):
        _check_radical(name, (lo, hi))
    return lo, hi


@cache
def certified_brackets():
    with ctx.workprec(192):
        return {name: _isolate(name) for name in ROOTS}


def _cover_complement(constrained, features):
    """Every constrained assignment needs one of the four isolated roots."""
    low, high = quad_domain(12, (3, 3, 3))
    assert REAL.lt(REAL(rational(COVER[0])), low) and REAL.lt(high, REAL(rational(COVER[1])))
    zones = [isolator(name) for name in ROOTS]
    stack = [(*COVER, constrained)]
    leaves = 0
    while stack:
        left, right, possible = stack.pop()
        leaves += 1
        if any(a <= left and right <= b for a, b in zones):
            continue
        active = set.union(*(set(s) for s in possible))
        verdict = evaluations(active, root_ball((left, right)))
        allowed = {k for k, v in verdict.items() if v is not False}
        remaining = [s for s in possible if s <= allowed]
        if remaining:
            if right-left < Fraction(1, 2**45):
                raise ArithmeticError(f'Unresolved fold interval {(left, right)}')
            m = (left+right)/2
            stack.extend(((left, m, remaining), (m, right, remaining)))
    return leaves


def certify_local(assignments):
    """Certify common x; IDs are 1-based indices in the supplied orbit order."""
    signatures = [signature(a) for a in assignments]
    features = set().union(*signatures)
    constrained = {s for s in signatures if any(labels in (CHAIN, (6, 6)) for labels, _ in s)}
    free_ids = [i for i, s in enumerate(signatures, 1) if s not in constrained]
    with ctx.workprec(192):
        # Every remaining candidate has the same strict rational witness.
        witness = Fraction(-1, 10)
        for n in (6, 12):
            lo, hi = quad_domain(n, (3, 3, 3))
            assert REAL.lt(lo, REAL(rational(witness))) and REAL.lt(REAL(rational(witness)), hi)
        # A nonzero interval verifies an open family without a continuity inference.
        width = Fraction(1, 10**6)
        free_interval = (witness-width, witness+width)
        at_witness = evaluations(features, root_ball(free_interval))
        assert all(all(at_witness[k] is True for k in signatures[i-1]) for i in free_ids)
        boxes = _cover_complement(constrained, features)
        roots = {}
        for name, bracket in certified_brackets().items():
            _, folds, label = ROOTS[name]
            verdict = evaluations(features, root_ball(isolator(name)))
            undecided = {k for k, v in verdict.items() if v is None}
            forced = {(CHAIN, folds)}
            if name == 'C':
                forced.add(EQUAL_SIX_PAIR)
            assert undecided == forced
            assert all(v is not True for k, v in verdict.items() if k[0] in (CHAIN, (6, 6)))
            allowed = forced | {k for k, v in verdict.items() if v is True}
            ids = [i for i, s in enumerate(signatures, 1) if s <= allowed]
            roots[name] = {'forced_sectors': CHAIN, 'spoke_indices': folds, 'closing_label': label,
                           'bracket': list(map(str, bracket)), 'approx': float(root_ball(bracket)),
                           'local_ids': ids, 'isolated_ids': sorted(set(ids)-set(free_ids))}
    common_ids = sorted(set(free_ids).union(*(r['local_ids'] for r in roots.values())))
    return {'flexible_ids': free_ids, 'common_open_interval': list(map(str, free_interval)),
            'roots': roots, 'common_x_ids': common_ids, 'signature_count': len(set(signatures)),
            'complement_cover_boxes_checked': boxes}
