"""Link comparisons for the shared pentagon edge from U to E."""
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "forced"))
from pent_checks import A, D, M, Y, alpha, b, beta, c, d, quad, tau

if not __debug__:
    raise RuntimeError("Run with assertions enabled")

rho = A((b*b-c(60))/(d*d))
j = quad((108, 108, 60, 60), rho)[1]
assert 116 < rho < 117 and A((b*b-b)/(d*d)) < 64
assert 8 < j < 9 and Y > 37 and tau < 86
assert 50 < quad((108, 60, 60, 120), j)[1] < 51
assert 58 < quad((108, 60, 120, 60), j)[1] < 59
assert 113 < D(j) < 114
assert 38 < quad((60, 60, 60, 60), beta)[1] < 39
assert 14 < quad((120, 60, 108, 60), alpha)[3] < 15
assert 15 < D(M) < 16 and quad((108, 120, 60, 60), M)[3] < 4
delta = quad((60, 60, 60, 60), beta)[1]
assert quad((108, 60, 120, 60), Y)[1] < delta
print("Shared edge comparisons passed. j =", j)
