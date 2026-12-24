"""Certificates for the unrestricted vertex variance optima of three Atlas maps.

The only numerical input is a short Newton seed for each map. Every equation
is rebuilt from the Atlas. Run with the Sequence dependencies.
"""
from hashlib import sha256
from itertools import combinations, combinations_with_replacement, product
import json
from pathlib import Path
from flint import arb, arb_mat, ctx
import sympy as s
from sympy.polys.matrices import DomainMatrix

HERE = Path(__file__).resolve().parent
K = s.QQ.algebraic_field(s.sqrt(5))
PHI = K.from_sympy((1+s.sqrt(5))/2)
IDS = ("5.[46]", "5.[66]", "5.[81]")
INVOLUTIONS = {
    "5.[46]": [0, 2, 1, 6, 5, 4, 3, 9, 8, 7, 10],
    "5.[66]": [0, 1, 3, 2, 5, 4, 8, 7, 6, 10, 9, 11],
    "5.[81]": [0, 2, 1, 5, 4, 3, 7, 6, 9, 8, 10],
}


def check(test, what):
    if not test:
        raise ArithmeticError(what)


def atlas():
    folder = HERE.parents[1] / "output/atlas-1.62"
    raw = (folder / "SRP Atlas.html").read_bytes()
    check(sha256(raw).hexdigest() == json.loads((folder / "summary.json").read_bytes())["html_sha256"],
          "Atlas digest")
    shapes = json.loads(raw.split(b'id="srp-atlas-data">', 1)[1].split(b"</script>", 1)[0])["shapes"]
    return {m["map_id"]: m["faces"] for m in shapes if m["map_id"] in IDS}


def exact(rows):
    return DomainMatrix(rows, (len(rows), len(rows[0])), K)


def ball(x):
    a = arb(0)
    for c in x.to_list():
        a = a*arb(5).sqrt() + arb(str(c))
    return a


def family(faces, involution):
    # A square gives one parallelogram relation, a pentagon two successive
    # relations from (z-1)(z^2-2cos(2pi/5)z+1). Also impose centring.
    n = 1+max(map(max, faces))
    rel = [[K.one]*n]
    for f in faces:
        c = PHI if len(f) == 5 else K.one
        for j in range(len(f)-3):
            row = [K.zero]*n
            for a, v in zip(f[j:j+4], (K.one, -c, c, -K.one)):
                row[a] = v
            rel.append(row)
    blocks = []
    for sign in (1, -1):
        extra = [[K(int(i == j)-sign*int(v == j)) for j in range(n)]
                 for i, v in enumerate(involution)]
        blocks.append(exact(rel+extra).nullspace().to_list())
    Y = exact(blocks[0]+blocks[1]).transpose().to_list()
    even = len(blocks[0])
    d = len(Y[0])
    check(d == n-4 and exact(rel).rank() == 4 and exact(Y).rank() == d, "chart")
    check(all(Y[v][j] == (row[j] if j < even else -row[j])
              for row, v in zip(Y, involution) for j in range(d)), "reflection")
    check(all(sum((y[i]*y[j] for y in Y), K.zero) == K.zero
              for i in range(even) for j in range(even, d)), "orthogonal blocks")
    pairs = list(combinations_with_replacement(range(d), 2))
    chords = []
    for f in faces:
        for a, b in combinations(range(len(f)), 2):
            q = [u-v for u, v in zip(Y[f[a]], Y[f[b]])]
            value = K.one if b-a in (1, len(f)-1) else (PHI**2 if len(f) == 5 else K(2))
            chords.append([q[i]*q[j]*(1 if i == j else 2) for i, j in pairs]+[value])
    C, pivots = exact(chords).rref()
    C = C.to_list()
    check(len(pairs) not in pivots, "consistent chord equations")
    free = sorted(set(range(len(pairs))) - set(pivots))
    pencil = []
    active = []
    for col in [None]+free:
        H = [[K.zero]*d for _ in range(d)]
        for a, (i, j) in enumerate(pairs):
            if a in pivots:
                row = C[pivots.index(a)]
                x = row[-1] if col is None else -row[col]
            else:
                x = K.one if a == col else K.zero
            H[i][j] = H[j][i] = x
        diag = all(H[i][j] == K.zero for i in range(even) for j in range(even, d))
        if col is None:
            check(diag, "constant block")
        else:
            active.append(diag)
        check(diag or all(H[i][j] == K.zero for i, j in pairs if (i < even) == (j < even)),
              "reflection blocks")
        pencil.append(arb_mat([[ball(x) for x in row] for row in H]))
    return Y, pencil, even, active


def sub(M, I, J):
    return arb_mat([[M[i, j] for j in J] for i in I])


def eye(n):
    return arb_mat([[int(i == j) for j in range(n)] for i in range(n)])


def root(Y, pencil, even, active, seed):
    # Reorder so the first four vectors span the optimal Gram matrix G.
    p = seed["order"]
    d, m = len(p), len(pencil)-1
    check(sorted(p) == list(range(len(Y[0]))), "permutation")
    check(max(p[:3]) < even <= p[3], "three even axes and one odd axis")
    B = arb_mat([[ball(row[j]) for j in p] for row in Y])
    H, *directions = [sub(M, p, p) for M in pencil]
    cov = B.transpose()*B
    k = d-4
    pairs = list(combinations_with_replacement(range(k), 2))
    nr = 4*k
    # Search for a block diagonal certificate. The omitted mixed entries
    # of GN and derivatives of the gap vanish identically by parity.
    same = [(p[i] < even) == (p[4+j] < even) for i in range(d)
            for j in range(max(0, i-4), k)]
    cols = [i for i, ok in enumerate(active+same) if ok]
    rows = [i for i, ok in enumerate(same+active) if ok]

    def system(reduced):
        x = [arb(0)]*(len(active)+len(same))
        for i, t in zip(cols, reduced):
            x[i] = t
        G = H + sum((D*t for D, t in zip(directions, x)), arb_mat(d, d))
        N = arb_mat(d, k, x[m:m+nr]+eye(k).entries())
        W = arb_mat(k, k)
        for (i, j), w in zip(pairs, x[m+nr:]):
            W[i, j] = W[j, i] = w
        # GN=0, with only the upper triangle of the bottom block needed.
        # Its differential is dG N + G dN.
        GN = G*N
        DN = [D*N for D in directions]
        F, J = [], []
        for i in range(d):
            for j in range(max(i-4, 0), k):
                F.append(GN[i, j])
                J.append([T[i, j] for T in DN] + [G[i, a] if j == b else 0
                          for a in range(4) for b in range(k)] + [0]*len(pairs))
        # Dual Z=NWN^t. Vanishing coefficients of tr((cov+Z)G)
        # certify the same upper bound throughout the Gram family.
        for D, T in zip(directions, DN):
            Q = N.transpose()*T
            F.append((cov*D).trace() + (Q*W).trace())
            J.append([0]*m + (T*W*2).entries()[:nr] +
                     [Q[i, j]*(1 if i == j else 2) for i, j in pairs])
        return arb_mat([[F[i]] for i in rows]), sub(arb_mat(J), rows, cols), G, W, DN

    x = arb_mat([[arb(str(seed["seed"][i]))] for i in cols])
    for _ in range(8):
        F, J, *_ = system(x.entries())
        x = (x-J.solve(F)).mid()
    F, J, *_ = system(x.entries())
    C = J.inv().mid()
    rho = arb("1e-40")
    _, Jbox, G, W, DN = system([arb(t, rho) for t in x.entries()])
    check(all(abs(q) < rho/2 for q in (C*F).entries()), "centre displacement")
    check(all(sum(map(abs, row)) < arb("1/2") for row in
              (eye(len(cols))-C*Jbox).tolist()), "contraction")
    # Equality implies GN=0. Include all directions, even nonsymmetric.
    E = arb_mat([Q.entries() for Q in DN])
    check((E*E.transpose()).det() > 0, "unique maximizing Gram")
    for M in (sub(G, range(4), range(4)), W):
        for l in range(1, M.nrows()+1):
            check(sub(M, range(l), range(l)).det() > 0, "positive principal block")
    print("Rank 4, free parameters", m, "mean variance", (cov*G).trace()/len(Y))
    L = arb_mat(4, 4)
    for i in range(4):
        for j in range(i+1):
            a = G[i, j]-sum(L[i, l]*L[j, l] for l in range(j))
            L[i, j] = a.sqrt() if i == j else a/L[j, j]
    return L.solve(sub(G, range(4), range(d))*B.transpose()).transpose().tolist()


def geometry(tag, faces, X):
    def translated(i):
        return [[a-b for a, b in zip(x, X[i])] for x in X]

    i = {"5.[46]": 10, "5.[66]": 7, "5.[81]": 10}[tag]
    neighbors = sorted({j for f in faces if i in f
                        for j in (f[f.index(i)-1], f[(f.index(i)+1) % len(f)])})
    check(len(neighbors) == 3, "trivalent vertex")
    # Every cofacial difference at i lies in the span of these three edge
    # vectors. The centred vertex vector is outside their span.
    q = translated(i)
    v = arb_mat([q[j] for j in neighbors]+[X[i]]).det()
    check(not v.contains(0), "local load obstruction")
    print("Load obstruction at", i, "with neighbours", neighbors, "determinant", v)
    if tag == "5.[66]":
        # A,B are 0,1. C,D are the midpoints of 23,45. Check the strict
        # signs in the two rotations argument in the accompanying note.
        # The resulting identities 0+4=1+2 and 0+5=1+3 merge four
        # prescribed triangles into two planar rhombi.
        check(X[2][3]*X[4][3] > 0, "matching odd signs")
        M, C, D = [[(u+v)/2 for u, v in zip(X[i], X[i+1])] for i in (0, 2, 4)]
        check(any(not (M[i]*C[j]-M[j]*C[i]).contains(0) for i, j in combinations(range(3), 2)),
              "noncollinearity")
        check(sum((a-c)*(d-c) for a, c, d in zip(X[0], C, D)) < 0, "opposite projections")
        faces = [f for f in faces if not (1 in f and (2 in f or 3 in f))]
        check(len(faces) == 13, "unmerged faces")
        faces += [[0, 1, 4, 2], [0, 1, 5, 3]]
    for face in faces:
        i, j, k = face[:3]
        q = translated(i)
        # The polygon lies in the zero set of this linear functional.
        check(any(all(arb_mat([q[j], q[k], list(z), q[l]]).det() > arb("1/20")
                      for l in range(len(X)) if l not in face)
                  for z in product(range(-2, 3), repeat=4)), ("support", face))
    print("Exposed faces", "13 original and two merged rhombi" if tag == "5.[66]" else len(faces))
    for i, row in enumerate(X):
        coords = [f"{float(v.mid()): .14f}" for v in row]
        check(all(abs(v-arb(c.strip())) < arb("1e-14") for v, c in zip(row, coords)),
              "printed coordinates")
        print(f"{i:2}", *coords)


if __name__ == "__main__":
    ctx.prec = 384
    seeds = json.loads((HERE / "seed_other_three.json").read_text())
    maps = atlas()
    for tag in IDS:
        print(tag)
        X = root(*family(maps[tag], INVOLUTIONS[tag]), seeds[tag])
        geometry(tag, maps[tag], X)
