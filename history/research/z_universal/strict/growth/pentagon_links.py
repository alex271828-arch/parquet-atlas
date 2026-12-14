"""Exact link certificates for pass Z, including pentagons.

Use c(a) = 2 cos(a) and y_e = sin(a) sin(b) cos(g_e) for the sectors
flanking a ray with exterior fold g_e. The two factors of sine agree at
the two endpoints, since the 60 and 120 degree sectors have equal sine.
All entries of 4G are polynomial in the y_e and c(108).
"""
from itertools import combinations
from math import sqrt

from certify import C, P, Q, check, det, interval_sign


def gram(word, rays, c, values, equation):
    """Build 4G, passing duplicate-entry differences to equation()."""
    n = len(word)
    g = [[4 if j == i else None for i in range(n)] for j in range(n)]
    for i, t in enumerate(word):
        j = (i+1) % n
        g[i][j] = g[j][i] = 2*c[t]
    for j, e in enumerate(rays):
        i, k = (j-1) % n, (j+1) % n
        value = c[word[i]]*c[word[j]] - 4*values[e]
        if g[i][k] is None:
            g[i][k] = g[k][i] = value
        else:
            equation(g[i][k] - value)
    return g


def verify(fans, ne, cert):
    """Return exactly the zero-fold edges, or raise on any failed identity."""
    h = P(cert["polynomial"])
    a, b = (Q(int(t), 10**70) for t in cert["interval"])
    check(-2 <= a < b <= 2 and h(a)*h(b) < 0 and interval_sign(h.derivative(), a, b))

    def zero(x):
        check(not (x % h))

    def sign(x):
        return interval_sign(x % h, a, b)

    c = {k: P([v]) for k, v in C.items()}
    y = [P(t[:-1])/Q(t[-1]) for t in cert["values"]]
    if any("5" in w for w, _ in fans):
        # The first polynomial is the negative root of x^2-x-1.
        c["5"] = y.pop(0)
        zero(c["5"]**2 - c["5"] - 1)
        check(sign(c["5"]) < 0)
    check(len(y) == ne)
    flat, scales = set(), {}
    for w, rays in fans:
        n = len(rays)
        check(3 <= n <= 5 and len(w) == n)
        g = gram(w, rays, c, y, zero)
        for j, e in enumerate(rays):
            l, r = c[w[j-1]], c[w[j]]
            scale = (4-l*l)*(4-r*r)
            zero(scale - scales.setdefault(e, scale))
            strict = sign(scale - 16*y[e]**2)
            check(strict >= 0)
            if not strict:
                # A straight corner in the link is allowed only when
                # its sides combine into a single arc shorter than pi.
                check(sign(y[e]) > 0 and sign(l+r) > 0)
                flat.add(e)

        # A consecutive independent triple determines every remaining
        # ray by its dot products. Verify the remaining Gram entries.
        j = next(j for j, e in enumerate(rays) if e not in flat)
        basis = [(j-1)%n, j, (j+1)%n]
        cols = [[P([g[i][t]]) if i == t else g[i][t] for t in basis] for i in range(n)]
        B = [cols[t] for t in basis]
        D = det(*B)
        check(sign(D) > 0)
        extra = [i for i in range(n) if i not in basis]
        for i in extra:
            co = [det(*(cols[i] if k == t else B[k] for k in range(3))) for t in range(3)]
            for l in extra:
                zero(g[i][l]*D - sum(x*z for x, z in zip(co, cols[l])))

        # All cyclic triples are strictly oriented, apart from those
        # containing an isolated straight corner and its two neighbors.
        zeros = set()
        for j, e in enumerate(rays):
            if e in flat:
                check(rays[j-1] not in flat and rays[(j+1)%n] not in flat)
                zeros.add(tuple(sorted(((j-1)%n, j, (j+1)%n))))
        for triple in combinations(range(n), 3):
            check(sign(det(*(cols[i] for i in triple))) == int(triple not in zeros))
    check(len(scales) == ne)
    return sorted(flat)


def suggest(fans, start):
    """Find a candidate field representation. Only verify() can certify it."""
    import mpmath as mp
    import numpy as np
    import sympy as sp
    from scipy.linalg import qr
    from recognize import encode

    has_p = any("5" in w for w, _ in fans)
    cos = {**C, "5": (1-sqrt(5))/2}
    sin = {k: sqrt(1-t*t/4) for k, t in cos.items()}
    estimates = [None] * len(start)
    for w, rays in fans:
        for j, e in enumerate(rays):
            estimates[e] = sin[w[j-1]]*sin[w[j]]*start[e]

    # Group near-equal estimates only to find a small Newton system.
    approx, indices = [], []
    for t in estimates:
        if all(abs(t-s) > 3e-5 for s in approx):
            approx.append(t)
        indices.append(next(i for i, s in enumerate(approx) if abs(t-s) <= 3e-5))
    x = sp.symbols("x:" + str(len(approx)))
    equations = set()
    c = {k: sp.Integer(t) for k, t in C.items()}
    c["5"] = (1-sp.sqrt(5))/2
    seen = set()
    for w, rays in fans:
        q = tuple(indices[e] for e in rays)
        w, q = min((w[r:]+w[:r], q[r:]+q[:r]) for r in range(len(w)))
        if (w, q) in seen:
            continue
        seen.add((w, q))
        mat = sp.Matrix(gram(w, q, c, x, equations.add))
        for part in combinations(range(len(w)), 4):
            equations.add(mat.extract(part, part).det(method="berkowitz"))
    eq = sorted({sp.expand(e) for e in equations} - {0}, key=str)
    jac = sp.Matrix(eq).jacobian(x)
    _, _, pivots = qr(np.array(jac.subs(dict(zip(x, approx))), dtype=float).T, pivoting=True)
    f = sp.lambdify(x, [eq[i] for i in pivots[:len(x)]], "mpmath")
    if has_p:
        indices = [0] + [i+1 for i in indices]
    for dps, limit in [(160, 6), (1000, 18)]:
        with mp.workdps(dps):
            y = list(mp.findroot(f, approx, maxsteps=15, multidimensional=True))
            if has_p:
                y.insert(0, (1-mp.sqrt(5))/2)
            cert = encode(y, dps-35, limit, indices)
            if cert:
                return cert
    raise ValueError("no proposed field representation")
