"""Arb checks for the isolated rectangle with one short base and a 6 opposite.
No catalogue or saved fold domains are used.
"""
from unmarked_z import A, K, W, X, Y, Q, Z3, arb, b, c, cross, dot, f, half, k, p, s, x

if not __debug__:
    raise RuntimeError("Run with assertions enabled")


def folds(lam):
    return Q("4336", lam), Q("4363", lam), Q("4336", lam, 2)


def reference(lam):
    # All-acute link with consecutive q,p. The next fold is beta, and
    # then comes the fold separating the two remaining sectors after q,p.
    q, t, _ = folds(lam)
    u = (half, -f*c(q), f*s(q))
    a = (arb(1), 0, 0)
    z = (half, f, 0)
    r = (Z3(t), f*(1+c(t))/2, f*s(t))
    h = dot(u,r)
    height = ((1-half/(1+h))/(1-h*h)).sqrt()
    end = tuple((i+j)/(2*(1+h))+height*v for i,j,v in zip(u,r,cross(u,r)))
    rays = u,a,z,r,end
    for i in range(5):
        for j in (1,2,3):
            assert dot(cross(rays[i-1],rays[i]),rays[(i+j)%5]) > 0
    return A((half**2-dot(z,end))/(f*f)), A((half**2-h)/(f*f))


def terminal_h(beta):
    # Mixed fold opposite the common short base in the two 566 case.
    w = (b,-s(108)*c(Y),s(108)*s(Y))
    z = (Z3(beta),half*f*(1+c(beta)),f*s(beta))
    t = dot(w,z)
    h = ((1-half/(1+t))/(1-t*t)).sqrt()
    last = tuple((i+j)/(2*(1+t))+h*v for i,j,v in zip(w,z,cross(w,z)))
    return A((b*half-last[0])/(f*s(108)))


def verify():
    q14, p14, w14 = folds(14)
    q38, p38, w38 = folds(38)
    assert 70 < A(arb(1)/3) < 71
    limit = A(1/arb(3).sqrt())
    assert limit < 55 and Q("4336",limit,2) < 71
    assert 71 < p14 < 74 and w14 > 38 and q14 < 54
    for a in q14,71:
        for t in p14,110:
            assert W(t,a) > half
    for a in q38,94:
        for t in p38,94:
            assert W(a,t) > b and W(t,a) > b
    q36,p36,w36 = folds(36)
    assert K(q36,p36) < -half and w36 < 54
    assert 38 < Q("4363",55) and 54 < w38 < 55 and q38 < 19
    assert Q("4363",47) > X and Q("4336",47,2)>60
    assert p(30) < 38 and Q('5335',30)<40 and Q('5363',30)<40
    assert p(33)<38 and k(33)<5 and Q('5363',20)<38
    assert Q('5335',Y)<22 and Q('5363',Y)<22 and x<22
    assert p(arb('8.12'))>16 and Q('4336',40)<16 and Q('4363',40)>X
    assert X < 42 and W(38,38)>b and W(71,71)>b
    assert Q('4336',20,2)<X<Q('4336',21,2)
    assert Q('4336',20)>X>Q('4336',21)
    assert 12 < reference(20)[0] and reference(21)[0]<15
    cuts = 26,arb("26.2"),arb("26.5"),27,28,30,33,36
    for l,h in zip(cuts,cuts[1:]):
        assert reference(l)[0] > Q("3635",Q("4336",h))
    assert Q("3635",Q("4336",26),3)<arb("21.1")<Y
    assert Q("5335",arb("21.1"))>54
    assert 21<x and Q("5335",Y)>21 and Q("5363",Y)>21
    from pent_checks import J
    assert J(18,18)<-half
    for i in range(120,150):
        assert terminal_h(arb(i).union(arb(i+1))/10)<18
    print("One short base with an obtuse opposite corner excluded.")


if __name__ == "__main__":
    verify()
