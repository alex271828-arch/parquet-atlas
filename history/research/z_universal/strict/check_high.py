"""High cycles in the case where all vertices off pentagons are apices.

Check the two-switch frame product on the entire alternating fold range.
"""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "forced"))
# This file is named check_high.py, so the import resolves to forced/cycles.py.
from cycles import T, D, M, trace, partner, product_trace


def verify(a=79, b=115, c=65, d=115, depth=0):
    t = trace(T * D(a, b) * T * D(c, d))
    if -1 < t < 0:
        return 1
    if depth > 28:
        raise ArithmeticError((a, b, c, d, t))
    if b - a >= d - c:
        m = (a + b) / 2
        return verify(a, m, c, d, depth + 1) + verify(m, b, c, d, depth + 1)
    m = (c + d) / 2
    return verify(a, b, c, m, depth + 1) + verify(a, b, m, d, depth + 1)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    assert 79 < M < 80 and partner(65) < 21
    for k in (2, 4, 6):
        t = product_trace("UD" * k)
        assert t < 3
        print("UD pairs", k, "trace", t)
    print("TD pairs, -1 < trace of block < 0, terminal boxes", verify())
