"""Exact interval comparisons for trivalent.tex, independent of any catalogue."""
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "forced"))
from pent_checks import arb, A, J, z, b, d, f, quad


def check():
    half = arb(1) / 2
    # P|P folds at 555, 455, 556, in the order of the third sector.
    shared = [A((b*b - q) / (d*d)) for q in (b, 0, -half)]
    chi = shared[1]
    assert 63 < shared[0] < 64 and 83 < chi < 84 and 48 < shared[2] < 49

    # The two possible trivalent R|P folds and the incoming flanks.
    eta6, eta5 = A(half/d), A(-b/d)
    assert 58 < eta6 < 59 and 71 < eta5 < 72
    m = A(-b*half / (d*f))
    j = quad((108, 108, 60, 60), chi)[1]
    t = quad((90, 108, 60, 60), eta5)[1]
    assert 79 < m < 80 and 16 < j < arb('16.31') and 46 < t < 47

    # In each case test the D transfer and both endpoints on [limit,a]
    # and [a,180] for a weakly convex link with four acute sectors.
    for a, limit in ((m, 16), (t, 30)):
        assert 0 < quad((108, 60, 108, 60), a)[1] < limit
        assert J(a, limit) > half + z(limit)
        assert J(a, a) > half + z(a)
        assert J(a, 180) > half + z(a)

    # The only ordinary corner with one mixed edge and one P|P
    # besides E is 556. Its mixed fold is different from all inputs.
    assert 55 < A(-3*b/(2*d*f)) < 56
    assert quad((108, 60, 60, 108), m)[1] < 0
    p = quad((108, 60, 60, 108), t)[3]
    assert 49 < p < 50

    # Monotonicity of J on [0,30]^2 and the two final comparisons.
    assert -2*d*f - 3*b < 0
    assert J(16, 16) < -half and J(arb('16.31'), 30) < -half
    print("Trivalent pentagon comparisons passed.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    check()
