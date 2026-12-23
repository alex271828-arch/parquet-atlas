"""Division-free necessary compatibility for four equal-radius spheres.

For anchors o,a,b,c and an unknown x, assume all four prescribed squared
radii are R and the prescribed squared distances oa and ob both equal L.
Write p=a-o, q=b-o, z=c-o, g=p.q,
S=L*(p+q).z-(L+g)*|z|^2 and T=(p cross q).z. Then

    (L-g)*S^2 - (4*R*(L+g)-2*L^2)*T^2 = 0.

This polynomial identity is necessary even at singular anchor placements.
Its interval exclusion gives no positive result or construction of x.
Only exact input-derived equalities enable it; interval equality never does.
"""
from itertools import combinations


def select(known, vertices, prescribed, *, positive=lambda x:x>0):
    """Select all supported future-target quadruples using exact distances.

    prescribed(i,j) returns an exact squared distance or None. A caller may
    use an established exact seed metric as well as the original face chords.
    Return one deterministic valid ordering per target/anchor quadruple.
    """
    known=set(known)
    for target in sorted(set(vertices)-known):
        neighbours=[v for v in sorted(known) if prescribed(target,v) is not None]
        for anchors in combinations(neighbours,4):
            R=prescribed(target,anchors[0])
            if not positive(R) or any(prescribed(target,v)!=R for v in anchors[1:]):
                continue
            for origin in anchors:
                others=[v for v in anchors if v!=origin]
                found=False
                for a,b in combinations(others,2):
                    L=prescribed(origin,a);other_length=prescribed(origin,b)
                    if L is None or other_length is None or not positive(L) or other_length!=L:
                        continue
                    c=next(v for v in others if v not in (a,b))
                    yield dict(target=target,anchors=[origin,a,b,c],L=L,R=R)
                    found=True
                    break
                if found:break


def residual(points, anchors, L, R, *, square=lambda x:x*x):
    """Evaluate using exact scalars or caller-supplied outward enclosures."""
    o,a,b,c=(points[v] for v in anchors)
    sub=lambda u,v:tuple(x-y for x,y in zip(u,v))
    dot=lambda u,v:sum(x*y for x,y in zip(u,v))
    p,q,z=sub(a,o),sub(b,o),sub(c,o)
    g=dot(p,q)
    S=L*dot(tuple(x+y for x,y in zip(p,q)),z)-(L+g)*sum(square(x) for x in z)
    n=(p[1]*q[2]-p[2]*q[1],p[2]*q[0]-p[0]*q[2],p[0]*q[1]-p[1]*q[0])
    T=dot(n,z)
    return (L-g)*square(S)-(4*R*(L+g)-2*square(L))*square(T)
