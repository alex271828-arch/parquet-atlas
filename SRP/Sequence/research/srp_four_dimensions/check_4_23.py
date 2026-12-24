"""Independent certificate for the four-dimensional optimum of 4.[23].

Run with the Sequence dependencies. The only inputs are Atlas 1.62 and
root_4_23.json. The latter specifies the rational centre and radius
of the isolating box. We rebuild the equations from the labelled map.
"""

from functools import lru_cache
from hashlib import sha256
from itertools import combinations, combinations_with_replacement, product
import json
from math import prod
from pathlib import Path

from flint import arb, arb_mat, ctx
import sympy as s

HERE = Path(__file__).resolve().parent


def check(test, what):
    if not test:
        raise ArithmeticError(what)


def atlas_faces():
    folder = HERE.parents[1] / "output/atlas-1.62"
    raw = (folder / "SRP Atlas.html").read_bytes()
    digest = json.loads((folder / "summary.json").read_bytes())["html_sha256"]
    check(sha256(raw).hexdigest() == digest, "Atlas digest")
    data = json.loads(raw.split(b'id="srp-atlas-data">', 1)[1].split(b"</script>", 1)[0])
    shape, = (m for m in data["shapes"] if m["map_id"] == "4.[23]")
    check(shape["vertex_count"] == 12, "vertex count")
    return shape["faces"]


def gram_family(faces, params):
    # With vertex 7 at zero the three parallelogram relations leave
    # eight free vectors. Their Gram matrix is the sole semidefinite variable.
    h, e, a, g, d, k, b, f = map(s.Matrix, s.eye(8).tolist())
    Y = s.Matrix.hstack(h, e+f, e-f, a+b, e+g+f, e+g-f, a-b, 0*h,
                        a+b+d, k, a-b+d, d).T
    I = s.eye(12)
    squares = [p for p in faces if len(p) == 4]
    rel = [I[i, :]-I[j, :]+I[l, :]-I[m, :] for i, j, l, m in squares]
    R = s.Matrix.vstack(I[7, :], *rel)
    check(R*Y == s.zeros(4, 8) and R.rank() == 4 and Y.rank() == 8, "chart")
    z = s.symbols("z:36")
    H = s.zeros(8)
    for (i, j), x in zip(combinations_with_replacement(range(8), 2), z):
        H[i, j] = H[j, i] = x
    equations = []
    for face in faces:
        for i, j in combinations(range(len(face)), 2):
            q = Y[face[i], :] - Y[face[j], :]
            target = 2 if len(face) == 4 and j-i == 2 else 1
            equations.append((q*H*q.T)[0] - target)
    positions = [(0, 3), (0, 4), (0, 5), (1, 5), (2, 3), (3, 4), (3, 5),
                 (5, 5), (6, 6), (6, 7), (2, 7), (0, 7)]
    equations += [H[ij]-x for ij, x in zip(positions, params)]
    solution, = s.linsolve(equations, z)
    check(solution.free_symbols == set(params), "Gram parametrization")
    Y = (I-s.ones(12)/12)*Y
    # The three square relations and the constant column complement
    # im(Y). Thus the dual of rank 4 lifts to rank 7 on the vertices
    # by adjoining the three squares of the parallelogram relations.
    check(Y.row_join(s.ones(12, 1)).row_join(R[1:, :].T).rank() == 12, "lift")
    return Y, H.xreplace(dict(zip(z, solution)))


def evaluate(M, values):
    """Evaluate a rational polynomial matrix in Arb, with no float constants."""
    @lru_cache(None)
    def value(x):
        if x.is_Rational:
            return arb(str(x))
        if x.is_Add:
            return sum(map(value, x.args))
        if x.is_Mul:
            return prod(map(value, x.args))
        if x.is_Pow:
            return value(x.base)**int(x.exp)
        return values[x]
    return arb_mat(M.rows, M.cols, list(map(value, M)))


def isolate(F, variables, seed):
    # x -> x-C F(x) is a contraction into the stated closed cube. Its
    # derivative bound also proves C and every enclosed Jacobian invertible.
    J = F.jacobian(variables)
    center = {v: arb(seed["center"][str(v)]) for v in variables}
    radius = arb(seed["radius"])
    box = {v: arb(x, radius) for v, x in center.items()}
    C = evaluate(J, center).inv().mid()
    residual = C*evaluate(F, center)
    defect = evaluate(s.eye(len(variables)), {}) - C*evaluate(J, box)
    check(all(abs(q) < radius/2 for q in residual.entries()), "centre displacement")
    check(all(sum(map(abs, row)) < arb("1/2") for row in defect.tolist()), "contraction")
    return box


def optimum(faces, seed):
    t, r, w = s.symbols("t1:11"), s.symbols("r:10"), s.symbols("w:7")
    u, v = s.symbols("u v")
    Y, H = gram_family(faces, t+(u, v))
    spread = s.trace(Y.T*Y*H).expand()
    order = [1, 2, 5, 0, 3, 4, 6, 7]
    G = H.extract(order, order)
    E, O = G[:6, :6], G[6:, 6:]
    check(not E.has(u, v) and not O.has(u, v) and
          G[:6, 6:].subs({u: 0, v: 0}) == s.zeros(6, 2), "reflection blocks")
    N = s.Matrix(3, 3, r[:9]).col_join(s.eye(3))
    n = s.Matrix([r[9], 1])
    W = s.zeros(3)
    for (i, j), x in zip(combinations_with_replacement(range(3), 2), w):
        W[i, j] = W[j, i] = x
    Z = s.diag(N*W*N.T, w[6]*n*n.T)
    # At the root GZ=0. Stationarity makes spread + tr(GZ) constant
    # on the entire Gram family, including nonsymmetric competitors.
    total = (spread + s.trace(G*Z)).expand()
    check(not total.has(u, v), "cross terms of the dual bound")
    K = E*N
    upper = [K[3+i, j] for i, j in combinations_with_replacement(range(3), 2)]
    F = s.Matrix(list(K[:3, :]) + upper + list(O*n) + [total.diff(q) for q in t])
    box = isolate(F, t+r+w, seed)
    # The first three rows of EN=0 imply that its bottom block is
    # symmetric, so the six equations suffice. Positive principal blocks
    # now give complementary primal and dual ranks 3+1.
    for M in (E[:3, :3], W, O[:1, :1], s.Matrix([w[6]])):
        for j in range(1, M.rows+1):
            check(evaluate(M[:j, :j], box).det() > 0, "positive definite block")
    # Equality implies GZ=0, hence the mixed block kills n. The remaining
    # equations are affine in t for fixed r,w, so the isolated root is unique.
    mixed = G[:6, 6:]*n
    check(mixed[3] == v and mixed[1] == u, "equality forces u=v=0")
    box.update({u: arb(0), v: arb(0)})
    print("Maximum mean variance", evaluate(s.Matrix([spread/12]), box)[0, 0])
    # Cholesky coordinates in the frame of the independent vectors e,a,k,b.
    J = [1, 2, 5, 6]
    A = evaluate(H.extract(J, J), box)
    L = arb_mat(4, 4)
    for i in range(4):
        for j in range(i+1):
            z = A[i, j] - sum(L[i, k]*L[j, k] for k in range(j))
            L[i, j] = z.sqrt() if i == j else z/L[j, j]
    X = L.solve(evaluate((Y*H[:, J]).T, box)).transpose()
    return Y, X.tolist()


def loads(faces, Y, X):
    def D(i, j):
        d = s.eye(12)[:, i] - s.eye(12)[:, j]
        return d*d.T*Y

    edges = set()
    for p in faces:
        sides = list(zip(p, p[1:]+p[:1]))
        edges.update(tuple(sorted(e)) for e in sides)
        if len(p) == 4:
            i, j, k, l = p
            edges.add(tuple(sorted((i, k))))
            # The two diagonal loads sum to the four side loads, identically.
            check(D(i, k)+D(j, l) == sum((D(*e) for e in sides), s.zeros(12, 8)),
                  "second diagonal")
    rows = []
    for i, j in sorted(edges):
        row = [0]*48
        for k in range(4):
            row[4*i+k] = X[i][k]-X[j][k]
            row[4*j+k] = -row[4*i+k]
        rows.append(row)
    B = arb_mat(rows + [sum(X, [])])
    determinant = (B*B.transpose()).det()
    check(len(edges) == 30 and determinant > 0, "rank of augmented loads")
    print("Augmented load rank 31, Gram determinant", determinant)


def supports(faces, X):
    for face in faces:
        i, j, k = face[:3]
        q = [[a-b for a, b in zip(x, X[i])] for x in X]
        # The fourth vertex of a square lies in this plane by the chart.
        # Seek a linear functional strictly positive at all outside vertices.
        check(any(all(arb_mat([q[j], q[k], list(z), q[l]]).det() > arb("1/4")
                      for l in range(12) if l not in face)
                  for z in product((-1, 0, 1), repeat=4)), ("support", face))
    print("Strictly exposed prescribed faces", len(faces))


if __name__ == "__main__":
    ctx.prec = 384
    data = json.loads((HERE / "root_4_23.json").read_text())
    faces = atlas_faces()
    check(faces == data["faces"], "labelled face list of 4.[23]")
    Y, X = optimum(faces, data)
    loads(faces, Y, X)
    supports(faces, X)
    for i, row in enumerate(X):
        coords = [f"{float(v.mid()): .14f}" for v in row]
        check(all(abs(v-arb(c.strip())) < arb("1e-14") for v, c in zip(row, coords)),
              "printed coordinate enclosure")
        print(f"{i:2}", *coords)
