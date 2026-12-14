"""The isolated rectangle with one marked side and both marked corners 466."""
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[2]/'forced'))
from pent_checks import A, X, Y, K, Z3, arb, b, c, d, f, quad, s

if not __debug__:
    raise RuntimeError("Run with assertions enabled.")


def Q(word, a, i=1):
    return quad(tuple(180-360//int(j) for j in word), a)[i]


def phi(i, j, k):
    return A((c(k)-c(i)*c(j))/(s(i)*s(j)))


alpha = A(arb(1)/3)
L = A(1/arb(3).sqrt())
assert 70 < alpha < 71
assert Q('3653', alpha, 3) < 0
assert Q('3635', alpha, 3) < 6
assert Q('5336', arb('8.12')) < alpha
assert Q('5363', arb('8.12')) < alpha
assert Q('5363', Y) < 22
assert Q('3355', alpha) < 17
assert 37 < Y < 38 and 41 < X < 42

q = Q('4353', L)
assert 44 < q < 45 < A(-3*b/(2*d*f))
z = Q('5633', q)
t = Q('5633', q, 3)
assert 24 < z < 25 and 19 < t < 20
D = A(K(alpha,z))
p = 180-phi(60,D,90)-phi(60,D,60)
assert Q('5363', t) < 37 < 48 < p < 49 < 60 < Q('5335', t)

assert f*(s(L)*s(40)-c(L)*(1+c(40))/2) > 0
assert Q('3635', 22) > 40 and Q('3635', 22, 3) < Y
assert K(alpha,22) > Z3(53)
print("Both 466 cases with exactly one marked side checked.")
