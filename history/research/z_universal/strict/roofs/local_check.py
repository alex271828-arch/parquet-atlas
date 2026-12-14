"""Local edge tests for the roof lemma. All angles are in degrees."""
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "forced"))
from pent_checks import arb, A, quad, M, y, h3, z, alpha, K, Z3, W, b

if not __debug__:
    raise RuntimeError("Run with assertions enabled")
_, h, _, m = quad((108, 120, 60, 60), M)
assert 14 < h < 15 and 3 < m < 4 and W(alpha, h) > b
_, _, t2, t3 = quad((60, 60, 60, 108), h)
assert 66 < t2 < 67 and 100 < t3 < 101

p = K(h, alpha)


def other(a):
    """The two flanking folds of a five-acute link, by diagonal projection."""
    t = Z3(a)
    v = (1 - 1 / (2 * (1 + p))).sqrt()
    w = (1 - (arb(1) / 4 - p * t + t * t) / (1 - p * p)).sqrt()
    return A((1 - 4 * ((arb(1) / 2 + t) / (2 * (1 + p)) - v * w)) / 3)


q, j = other(alpha), other(h)
assert 63 < q < 64 and 29 < j < 30
r = quad((120, 60, 108, 60), q)[3]
assert arb("15.84") < r < 16
assert 15 < y < arb("15.76")
assert quad((108, 60, 120, 60), M)[1] < 14
assert h3(M, r) > arb(1) / 2 + z(M)
print("h, m0:", h, m)
print("T towards opposite rim, T towards outside:", t2, t3)
print("Apex towards outside, apex towards opposite rim:", q, j)
print("Parallelogram opposite edge, D(M):", r, y)
