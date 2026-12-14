"""Necessary outer-link tests on a facet sharing a marked edge with Hp."""

from functools import cache
from itertools import combinations_with_replacement, product

from flint import arb, ctx, fmpq
from flint.types._gr import gr_real_arb_ctx

from parquet_hp_window import boundary_transfer, tri_cos
from parquet_trivalent_ring import ANGLE, DEN, trig_ball
from parquet_trivalent_survey import FACES, relabel


@cache
def neighbors(label):
    """All sector labels adjacent to this one in an allowed face word."""
    return {label} | {
        word[(i + direction) % len(word)]
        for word in FACES for i, corner in enumerate(word) if corner == label
        for direction in (-1, 1)
    }


@cache
def words(a, b):
    result = {(a,) * a} if a == b else set()
    for face in FACES:
        for i, corner in enumerate(face):
            if corner == a:
                for direction in (-1, 1):
                    rooted = relabel(face, i, direction)
                    if rooted[1] == b:
                        result.add(rooted)
    return sorted(result)


def sin_from_cos(x):
    # The actual cosine is in [-1,1], even if its interval extends past an endpoint.
    radicand = 1 - x*x
    if radicand > 0:
        return radicand.sqrt()
    return arb(0).union(radicand.upper().max(0).sqrt())


def pair_gap(a, b, dihedral):
    ca, sa = trig_ball(a)
    cb, sb = trig_ball(b)
    return ca*cb + sa*sb*dihedral


@cache
def max_extra(known):
    remaining = 2*DEN - sum(ANGLE[n] for n in known)
    if remaining <= 0:
        return -1
    if remaining > DEN:
        return None
    return max((ANGLE[a] + ANGLE[b]
                for a, b in combinations_with_replacement((3, 4, 5), 2)
                if ANGLE[a] + ANGLE[b] < remaining), default=0)


def can_span(known, gap):
    """Can missing sectors span the end-ray distance with strictly positive defect?"""
    limit = max_extra(tuple(sorted(known)))
    if limit is None:
        return True
    if limit < 0:
        return False
    if not gap.is_finite():
        return True
    # The end rays of a three-sector chain can coincide at a trivalent tip.
    if len(known) >= 3 and gap.overlaps(arb(1)):
        return True
    if limit and not gap < arb.cos_pi_fmpq(fmpq(limit, DEN)):
        return True
    remaining = 2*DEN - sum(ANGLE[n] for n in known)
    if remaining <= ANGLE[3] or gap >= 1 or gap <= -1:
        return False
    if not (-1 < gap and gap < 1):
        return True
    degree = 2*arb.pi() / (arb.pi() - gap.acos())
    if not degree.contains_integer():
        return False
    return remaining == DEN or not degree > (2*DEN - 1) // (DEN - remaining)


def edge_possible(pair, left_adj, right_adj, left_spoke, right_spoke, details=False):
    """Test each whole face word and both of its first off-base vertices."""
    answer = []
    for word in words(*pair):
        if len(word) == 3:
            for a, b in product(neighbors(left_adj), neighbors(right_adj)):
                ca, sa = trig_ball(a)
                cb, sb = trig_ball(3)
                cc, sc = trig_ball(b)
                x, y = left_spoke, right_spoke
                gap = (ca*cb*cc + sb*(ca*sc*y + sa*cc*x)
                       + sa*sc*(sin_from_cos(x)*sin_from_cos(y) - cb*x*y))
                if can_span((a, 3, b), gap):
                    if not details:
                        return True
                    answer.append((word, a, b))
        else:
            for a in neighbors(left_adj):
                if not can_span((a, word[-1]), pair_gap(a, word[-1], left_spoke)):
                    continue
                for b in neighbors(right_adj):
                    if can_span((b, word[2]), pair_gap(b, word[2], right_spoke)):
                        if not details:
                            return True
                        answer.append((word, a, b))
    return answer if details else False


@cache
def real_ball_field(precision):
    return gr_real_arb_ctx.new(precision)


def ball(x):
    return arb(repr(real_ball_field(ctx.prec)(x)))


def enclosing(lo, hi):
    return ball(lo).union(ball(hi))


def spokes(f, state, x, y):
    """Cosines at the left and right off-base spokes of a marked corner."""
    cf, sf = trig_ball(f)
    cl, sl = trig_ball(state[0])
    cr, sr = trig_ball(state[-1])
    if len(state) == 2:
        cosine = (cf - cl*cr) / (sl*sr)
        return cosine, cosine
    cm, sm = trig_ball(state[1])
    return ((cf*cr + sf*sr*y - cl*cm) / (sl*sm),
            (cf*cl + sf*sl*x - cr*cm) / (sr*sm))


def arm_spokes(arm, lo, hi):
    """Propagate an interval along the 30 and the 6, inward from the 5."""
    def across(label, state, a, b):
        if len(state) == 3:
            return boundary_transfer(label, state, b), boundary_transfer(label, state, a)
        return (tri_cos(label, state[-1], state[0], True),)*2

    thirty, six = arm
    il, ih = across(30, thirty, lo, hi)
    el, eh = across(6, six, il, ih)
    return (spokes(30, thirty, enclosing(lo, hi), enclosing(il, ih)),
            spokes(6, six, enclosing(il, ih), enclosing(el, eh)))
