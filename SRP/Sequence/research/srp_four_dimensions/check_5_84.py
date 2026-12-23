"""Exact maximum variance of Atlas 5.[84] in arbitrary dimension.
Run with the Sequence dependencies. The Atlas supplies the labelled faces
and the spatial comparator. All identities are checked in Q(q), q^4=5, q>0.
"""
from itertools import combinations
from hashlib import sha256
from pathlib import Path
import json

from flint import arb, ctx
import sympy as sp
from sympy.polys.matrices import DomainMatrix

HERE = Path(__file__).resolve().parent

ctx.prec = 256
q = sp.Symbol("q")
root = arb(5).sqrt().sqrt()
K = sp.QQ.algebraic_field(sp.root(5, 4))
phi = (1 + q**2)/2
A, B = (3 + q**2)/8, (5 + q**2)/8
maximum = (131 + 13*q**2 - 8*q)/200


def check(test, what):
    if not test:
        raise ArithmeticError(what)


def reduce(x):
    return sp.rem(sp.expand(x), q**4-5, q, domain=sp.QQ)


def exact(M):
    def elem(x):
        return K(sp.Poly(reduce(x), q, domain=sp.QQ).all_coeffs())
    return DomainMatrix([[elem(x) for x in row] for row in M.tolist()], M.shape, K)


def ball(x):
    b = arb(0)
    for a in x.to_list():
        b = b*root + arb(str(a))
    return b


def sign(x):
    if x == K.zero:
        return 0
    b = ball(x)
    check(not b.contains(0), "inconclusive sign")
    return 1 if b > 0 else -1


def atlas():
    folder = HERE.parents[1] / "output/atlas-1.62"
    raw = (folder / "SRP Atlas.html").read_bytes()
    check(sha256(raw).hexdigest() == json.loads((folder / "summary.json").read_bytes())["html_sha256"],
          "Atlas digest")
    shapes = json.loads(raw.split(b'id="srp-atlas-data">', 1)[1].split(b"</script>", 1)[0])["shapes"]
    m = next(m for m in shapes if m["map_id"] == "5.[84]")
    p, = m["realizations"]
    check(p["identifier"] == "5.[84].1", "representative")
    check(not p["weak_convexity"]["is_weakly_convex"], "exceptional map")
    table = p["exact_coordinate_display"]
    vals = {}
    for entry in table["constants"]:
        vals[entry["name"]] = sp.sympify(entry["expression"], locals=vals)
    A0 = sp.Matrix([[sp.sympify(x, locals=vals) for x in v["coordinates"]]
                    for v in table["vertices"]])
    orig = sp.trace(A0.T*(sp.eye(10)-sp.ones(10)/10)*A0)/10
    check(sp.simplify(orig-(127+9*sp.sqrt(5))/200) == 0, "spatial variance")
    check(reduce(maximum-(127+9*q**2)/200-(q-1)**2/50) == 0, "gap")
    return m["faces"], sp.N(orig, 18)


def universal(faces):
    # Relative to the midpoint of 7,8, the columns of M are coefficients
    # of L,V,Y,H,u in the notation of the accompanying derivation.
    L, V, Y, H, u = map(sp.Matrix, sp.eye(5).tolist())
    c = phi/2
    M = sp.Matrix.hstack(Y, L+c*u, 2*H+u/2, phi*L, V+u/2, 2*H-u/2,
                         L-c*u, -u/2, u/2, V-u/2).T
    t, s = sp.symbols("t s")
    D = sp.Matrix([[B, sp.S.Half, A, t, 0], [sp.S.Half, 1, s, t, 0],
                   [A, s, sp.Rational(3,4), t, 0], [t, t, t, t, 0],
                   [0, 0, 0, 0, 1]])
    # Arbitrary facewise coordinates are a translate of M times five vectors.
    # Triangulation edges already supply 13 independent linear conditions
    # on their 15 Gram entries, leaving just t and s.
    chart = sp.ones(10,1).row_join(M)
    check(exact(chart).rank() == 6, "chart rank")
    edges = set()
    for f in faces:
        edges.update(tuple(sorted(e)) for e in zip(f, f[1:]+f[:1]))
        edges.update(tuple(sorted((f[0], i))) for i in f[2:-1])
        for i, j in combinations(range(len(f)),2):
            d = M[f[i],:]-M[f[j],:]
            chord = min(j-i,len(f)-j+i)
            target = 1 if chord == 1 else {4:2,5:phi**2}[len(f)]
            a = sp.Poly(sp.expand((d*D*d.T)[0]-target),t,s)
            check(all(reduce(c) == 0 for c in a.coeffs()), "all chords")
    rows = []
    for i,j in sorted(edges):
        diff = M[i,:]-M[j,:]
        rows.append(list(diff.T*diff))
    check(exact(sp.Matrix(rows)).rank() == 13, "face metrics")
    z = V-L+phi*(Y-L)+2*q*(L-H)
    Q = M.T*(sp.eye(10)-sp.ones(10)/10)*M
    # On the space of affine face constraints the bound comes from
    # a weighted sum over just the edges of the triangulation.
    target = Q + (phi-1)*z*z.T/5
    check(exact(sp.Matrix(rows + [list(target)])).rank() == 13, "compressed load form")
    var = sp.trace(Q*D)/10
    claimed = ((113+11*q**2)/2+4*(5-q**2)*t-4*s)/100
    check(all(reduce(c) == 0 for c in sp.Poly(sp.expand(var-claimed), t, s).coeffs()),
          "variance formula")
    equality = {t:B-phi*q**3/20, s:(1+q-phi)/2}
    check(exact((D*z).subs(equality)).is_zero_matrix, "equality parameters")
    residual = sp.Poly(sp.expand(50*phi*(maximum-var)-(z.T*D*z)[0]), t, s)
    check(all(reduce(c) == 0 for c in residual.coeffs()), "variance identity")
    check(exact((D*z).jacobian([t,s])).rank() == 2, "equality fixes the Gram matrix")
    return M


def coordinates():
    # True coordinates are obtained by scaling the four axes.
    z = phi*q**3/20
    scales = [z*(q**3-1), z, z*q**2*(q-1), 1]
    return (sp.Matrix([[1,1,0,0], [1,1-q,1,0], [1,1-q*(phi-1),1-phi,0],
                       [1,0,0,0], [0,0,0,1]]), sp.diag(*scales))


def relations(M, P):
    e = [sp.eye(10)[:,i] for i in range(10)]
    def m(i,j):
        return (e[i]+e[j])/2
    R = sp.Matrix.hstack(e[4]-e[9]-e[8]+e[7], e[2]-e[5]-e[4]+e[9],
                         e[1]-e[6]-phi*(e[8]-e[7]),
                         e[3]-m(7,8)-phi*(m(1,6)-m(7,8)))
    k = m(4,9)+phi*e[0]+(2*q-phi**2)*m(1,6)-q*(m(2,5)+m(7,8))
    F = R.row_join(k)
    check(exact(R.T*M).is_zero_matrix and exact(R).rank() == 4, "face relations")
    check(exact(F).rank() == 5 and exact(F.T*P).is_zero_matrix, "maximizing relation")
    check(exact(F.T*sp.ones(10,1)).is_zero_matrix, "translation invariance")
    check(exact(M.T*k-sp.Matrix([2*q-phi**2,1,phi,-2*q,0])).is_zero_matrix, "gap vector")
    # T_hat = J - S : S has rank five and vanishes on constants and P.
    S = R*R.T + (phi-1)*k*k.T/5
    T = sp.ones(10)/10 - S
    check(exact(S).rank() == 5 and exact(T).rank() == 6, "lift")
    return T


def exposed(P, faces):
    # Intersect supporting hyperplanes through a face and one extra vertex.
    X = exact(sp.ones(10,1).row_join(P))
    check(X.rank() == 5, "affine dimension")
    for f in faces:
        check(X.extract(f, range(5)).rank() == 3, "plane")
        intersection = set(range(10))
        for j in set(range(10))-set(f):
            test = f[:3]+[j]
            signs = [sign(X.extract(test+[i], range(5)).det()) for i in range(10)]
            if len(set(signs)-{0}) == 1:
                intersection.intersection_update(i for i,s in enumerate(signs) if s == 0)
        check(intersection == set(f), ("face not exposed",f))


def equilibrium_obstruction(P, faces):
    # The row at vertex 3 is inconsistent even with all cofacial chords.
    neighbours = sorted(set(i for f in faces if 3 in f for i in f)-{3})
    W = sp.Matrix.vstack(*(P[3,:]-P[i,:] for i in neighbours))
    g = P[3,:]-sp.ones(1,10)*P/10
    check(exact(W).rank() == 3 and exact(W.col_join(g)).rank() == 4, "local obstruction")


def check_metric(G, faces):
    for f in faces:
        for i,j in combinations(range(len(f)),2):
            a,b = f[i],f[j]
            chord = min(j-i, len(f)-j+i)
            target = 1 if chord == 1 else {4:2,5:phi**2}[len(f)]
            check(reduce(G[a,a]+G[b,b]-2*G[a,b]-target) == 0, ("metric",f,a,b))


def main():
    faces, old = atlas()
    M = universal(faces)
    W, D = coordinates()
    P = (M*W).applyfunc(reduce)
    G = (P*D*P.T).applyfunc(reduce)
    check(all(sign(exact(D)[i,i].element)>0 for i in range(4)), "positive scales")
    check_metric(G, faces)
    check(reduce(sp.trace((sp.eye(10)-sp.ones(10)/10)*G)/10-maximum) == 0, "attainment")
    relations(M, P)
    equilibrium_obstruction(P, faces)
    exposed(P, faces)
    print("5.[84]   variance of the SRP",old)
    print("Unique maximum",ball(exact(sp.Matrix([[maximum]]))[0,0].element).str(24))
    print("Affine dimension 4. All 12 prescribed faces exposed.")
    print("No sparse equilibrium T. Face restriction (1,4,1). Lift (1,4,5).")
    print("Coordinates in Atlas order, midpoint of 7 and 8 at the origin")
    X = sp.N((P*D.applyfunc(sp.sqrt)).subs(q,sp.root(5,4)),16)
    for i, row in enumerate(X.tolist()):
        print(f"{i:2}", *(f"{float(x): .14f}" for x in row))


if __name__ == "__main__":
    main()

