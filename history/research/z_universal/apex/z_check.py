"""Local inequalities for part_z.tex. Angles are in degrees."""
from a_check import A, X, Y, ang, c, b, d, sn, link, H, Z, split, half
from apex_check import E

if not __debug__:
    raise RuntimeError("Enable assertions")


def K(r, t):
    a, v = c(r), c(t)
    return (1 - 3*(a + v + a*v) + 6*sn(a)*sn(v))/8


def Z3(r):
    return (1 - 3*c(r))/4


diag = -half*half - 3*c(X)/4
y = 180 - ang((-half-half*diag)/(sn(c(60))*sn(diag))) - ang((half-b*diag)/(d*sn(diag)))
assert y < A("15.753") and X < 42
assert H(c(80), c(X)) > half + Z(c(80))
assert H(c(A("15.753")), c(A("30.9"))) < -half
assert half + Z(c(A("15.753"))) < Z3(22)
for i, j in [(22, 22), (42, 19), (30, 30), (11, 57)]:
    assert K(i, j) < -half
    print("K", i, j, K(i, j))

delta = ang(E(c(y)))
assert 72 < delta < 73 and 0 < K(delta, X) < half/2
print("E fold", delta, "three-sector dot", K(delta, X))


def low(r):
    # At U reverse the ordering to X,d,c,b,a. Output cosines of a,c,b.
    return link(c(X), c(r))[2] > c(28)


def high(r):
    # At O the list starts with y,d,t. The second output is cos(t).
    return (link(c(y), c(r), p=b, t=d)[1] > c(11)
            and link(c(X), c(r))[1] > c(57))


print("Z. Lower interval", split(A("30.9"), A(34), low))
print("Z. Upper interval", split(A(34), A(42), high))
