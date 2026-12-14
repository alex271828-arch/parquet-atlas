"""Certify an exposed-rim obstruction for the three (4,4) octagon candidates.

A mixed-edge triangle tip has sectors (4,3,3). Its exposed edge on the
adjacent corner triangle leads to a 12--12 panel, where the sectors are
(3,3,3) for a triangle T or (3,6) for a trapezoid Z. The same exterior
face must have compatible angles at both ends of this exposed edge.
"""
import json
from fractions import Fraction

from flint import arb, ctx

from parquet_hp_outer import neighbors, pair_gap, sin_from_cos
from parquet_hp_window import quad_domain
from parquet_mixed_chains import REAL
from parquet_octagon_55_windows import spoke_cosines
from parquet_trivalent_ring import trig_ball


def mixed_gap(x):
    """Cosine between the end rays of the mixed triangle's (4,3,3) chain."""
    _, u = spoke_cosines(6, 4, x)
    _, v = spoke_cosines(12, 3, x)
    c, s = trig_ball(3)
    # The first angle is 90 degrees, the next two are 60 degrees.
    return s * (c*u*(1-v) + sin_from_cos(u)*sin_from_cos(v))


def gaps_at(x):
    """Cosines between the end rays at the adjacent 12--12 tip, for T and Z."""
    u, _ = spoke_cosines(12, 3, x)
    z = pair_gap(3, 6, u)
    # Z gives (3u-1)/4. The symmetric three-sector T chain gives
    # (7+6u-9u^2)/8 = 1-2z^2 after substituting its two equal folds.
    return 1 - 2*z*z, z


def _excluded_labels(x):
    g = mixed_gap(x)
    # The known sectors consume 210 degrees. The only possible pair is
    # (3,3), whose combined length 120 degrees cannot span a larger gap.
    if not g < -arb(1)/2:
        return None
    labels = [n for n in range(3, 12) if g.overlaps(trig_ball(n)[0])]
    # A single missing sector has less than 150 degrees, hence n <= 11.
    # Labels 8 through 11 are constant across a face. At the far endpoint
    # 180 degrees are already used, so such a face occupies the whole gap.
    if any(n < 8 for n in labels):
        return None
    if any(h.overlaps(trig_ball(n)[0]) for h in gaps_at(x) for n in labels):
        return None
    return labels


def rim_certificate():
    """Exclude both 12--12 panels on a closed cover of the strict x domain."""
    low, high = quad_domain(12, (3, 3, 3))
    assert REAL.lt(REAL(-5)/32, low) and REAL.lt(high, REAL(5)/32)
    assert all(neighbors(n) == {n} for n in range(8, 12))
    leaves = []
    max_depth = 0
    with ctx.workprec(160):
        pending = [(-5, 5, 5)]
        while pending:
            a, b, k = pending.pop()
            x = (arb(a)/2**k).union(arb(b)/2**k)
            labels = _excluded_labels(x)
            if labels is None:
                if k >= 45:
                    raise ArithmeticError(f"Unresolved rim at x in {x}")
                pending.extend(((2*a, a+b, k+1), (a+b, 2*b, k+1)))
            else:
                leaves.append((Fraction(a, 2**k), Fraction(b, 2**k), labels))
                max_depth = max(max_depth, k-5)
    leaves.sort()
    assert leaves[0][0] == Fraction(-5, 32) and leaves[-1][1] == Fraction(5, 32)
    assert all(first[1] == second[0] for first, second in zip(leaves, leaves[1:]))
    return {
        'parameter': 'cosine of mixed-edge interior dihedral',
        'starting_closed_box': ['-5/32', '5/32'],
        'precision_bits': 160,
        'max_bisections': max_depth,
        'closed_interval_cover': [
            {'interval': [str(a), str(b)], 'possible_mixed_labels': labels}
            for a, b, labels in leaves
        ],
        'rim_survivors_up_to_symmetry': 0,
    }


if __name__ == '__main__':
    print(json.dumps(rim_certificate(), indent=2))
