"""Bounds for the triangle with a five-acute apex. Folds in degrees."""
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[2]/'forced'))
from pent_checks import A, J, K, W, X, Y, Z3, arb, b, c, d, f, quad, s, z

if not __debug__:
    raise RuntimeError('Enable assertions')


def h(a, q):
    return f*(s(a)*s(q)-c(a)*(1+c(q))/2)


r0, l1, w0 = arb('34.75'), arb('36.4'), arb('30.4')
assert K(r0, r0) < -arb(1)/2 and h(l1, 42) < Z3(47)
assert K(19,r0) > -f*c(l1) and K(16,38) > -f*c(l1)
for i in range(139,188):
    upper = A(-K(6,arb(i+1)/4)/f)
    assert upper < 90 and h(upper,42) < Z3(arb(i)/4)
assert K(47,47) < Z3(57)
assert W(47,w0) < 0 and W(38,54) < 0
assert 2*s(r0)*c(54) > (1-c(47))*s(54)

def H(t):
    return quad((108,60,60,120),t)


assert H(22)[3] > 41 > Y and X < 42
assert K(42,19)<-arb(1)/2
assert H(arb('8.12'))[2] > 16 and H(arb('8.12'))[1] < 53
assert quad((90,60,108,90),l1)[1] > 15
assert f*c(26) < d*c(15)
assert K(6,30) > z(31) and K(6,36) > z(Y)
assert J(41,31) > Z3(36)
for i in range(6,19):
    v=A((b/2-K(i,w0))/(d*f))
    assert 0<v<94 and J(v,20)>Z3(i+1)
assert quad((108,60,60,108),20)[1]>57
assert W(arb('24.332'),arb('24.332')) > b and W(94,94)>b
print('Terminal triangle with a five-acute apex excluded.')
