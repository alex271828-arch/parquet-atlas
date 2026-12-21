"""Certified spherical realization of closed angular maps.

Rows are [k, n, o], with the chamber successor n[o[d]].
solve(rows) returns a JSON-safe dict. verify(rows,cert) checks its claim.
Positive kinds are "propagated" and "algebraic". A forced contradiction
gives "obstruction", and an unproved outcome returns "open".
This module does not test tangent equilibrium or parquet dissections.

Verification needs python-flint 0.9.0 (Python 3.10+). The optional proposal
step for non-propagating maps uses mpmath, numpy, scipy and sympy as well.
"""

from functools import cache
from itertools import combinations
from fractions import Fraction
from flint.types._gr import gr_real_qqbar_ctx

R = gr_real_qqbar_ctx.new()
O = R(0)
I = R(1)
u = R(5).sqrt()
C = {
    3: I / 2,
    4: O,
    5: (1 - u) / 4,
    6: -I / 2,
    8: -R(2).sqrt() / 2,
    10: -(1 + u) / 4,
    12: -R(3).sqrt() / 2,
    16: -(2 + R(2).sqrt()).sqrt() / 2,
    20: -(10 + 2 * u).sqrt() / 4,
    30: -(-1 + u + (30 + 6 * u).sqrt()) / 8,
}
# Verify that each -c is the largest nontrivial j-th root cosine.
for j, c in C.items():
    a, b = I, -c
    for h in range(1, j):
        if (b + c).sgn() == 1:
            raise ArithmeticError("wrong angle")
        a, b = b, -2 * c * b - a
    if b != 1:
        raise ArithmeticError("wrong period")
S = {j: (1 - c * c).sqrt() for j, c in C.items()}


class Reject(ValueError):
    pass


def need(x):
    if not x:
        raise Reject()


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def cross(a, b):
    return tuple(a[i] * b[j] - a[j] * b[i] for i, j in ((1, 2), (2, 0), (0, 1)))


def positive(x):
    return x.sgn() == 1


def root(x):
    need(positive(x))
    return x.sqrt()


pool = []


def ident(x):
    for i, y in enumerate(pool):
        if x == y:
            return i
    need(positive(1 - x * x))
    pool.append(x)
    return len(pool) - 1


@cache
def polygon(t, first=None, last=None):
    """Construct the polar polygon, then return wall cosine indices."""
    n = len(t)
    c = [C[j] for j in t]
    s = [S[j] for j in t]
    if n == 3:
        return tuple(
            ident((c[i] * c[i - 2] - c[i - 1]) / (s[i] * s[i - 2])) for i in range(3)
        )
    z = pool[first]
    v = [
        (I, O, O),
        (c[0], s[0], O),
        (
            c[0] * c[1] - s[0] * s[1] * z,
            s[0] * c[1] + c[0] * s[1] * z,
            s[1] * root(1 - z * z),
        ),
    ]
    B = v[0]
    if n == 5:
        w = pool[last]
        B = (c[4], -s[4] * w, s[4] * root(1 - w * w))
    A = v[2]
    g = dot(A, B)
    d = 1 - g * g
    need(positive(d))
    h = (c[2] - g * c[3]) / d
    k = (c[3] - g * c[2]) / d
    f = root((1 - h * c[2] - k * c[3]) / d)
    v.append(tuple(h * a + k * b - f * r for a, b, r in zip(A, B, cross(A, B))))
    if n == 5:
        v.append(B)
    need(all(positive(dot(cross(a, b), d)) for a, b, d in combinations(v, 3)))
    return tuple(
        ident(
            (c[i] * c[(i + 1) % n] - dot(v[i], v[(i + 2) % n]))
            / (s[i] * s[(i + 1) % n])
        )
        for i in range(n)
    )


def cycles(seq):
    seen = set()
    for d in range(len(seq)):
        if d in seen:
            continue
        z = []
        while d not in seen:
            seen.add(d)
            z.append(d)
            d = seq[d]
        need(z[0] == d)
        yield tuple(z)


def surface(c):
    """Check the sphere and return chamber words and outgoing wall numbers."""
    need(c and all(len(row) == 3 and all(type(k) == int for k in row) for row in c))
    k, n, o = zip(*c)
    if not all(j in C for j in k):
        raise NotImplementedError("outside the finite alphabet")
    need(
        sorted(n) == list(range(len(k)))
        and sorted(o) == list(range(len(k)))
        and all(o[i] != i and o[o[i]] == i for i in range(len(k)))
    )
    nodes = list(cycles(n))
    need(all(sum(Fraction(1, k[i]) for i in f) == 1 for f in nodes))
    faces = list(cycles([n[i] for i in o]))
    need(len(nodes) + len(faces) == 2 + len(k) // 2)
    V = {0}
    Q = [0]
    for d in Q:
        for t in [n[d], o[d]]:
            if t not in V:
                V.add(t)
                Q.append(t)
    need(len(V) == len(k))
    idx = {}
    for d, v in enumerate(o):
        if d < v:
            idx[d] = idx[v] = len(idx) // 2
    links = []
    for f in faces:
        w = tuple(k[d] for d in f)
        r = tuple(idx[d] for d in f)
        a = [Fraction(1, 2) - Fraction(1, t) for t in w]
        need(3 <= len(f) <= 5 and 2 * max(a) < sum(a) < 1 and len(set(r)) == len(f))
        links.append((w, r))
    return links


def propagate(links, output=None):
    """Propagate imposed wall cosines. False indicates unresolved chambers."""
    vals = {}
    rest = links
    while rest:
        todo = []
        for w, e in rest:
            if len(w) == 3:
                z = polygon(w)
            else:
                i = next(
                    (
                        i
                        for i, d in enumerate(e)
                        if d in vals and (len(w) == 4 or e[i - 1] in vals)
                    ),
                    None,
                )
                if i is None:
                    todo.append((w, e))
                    continue
                w, e = w[i:] + w[:i], e[i:] + e[:i]
                z = polygon(w, vals[e[0]], None if len(w) == 4 else vals[e[-1]])
            for i, x in zip(e, z):
                need(vals.setdefault(i, x) == x)
        if len(rest) == len(todo):
            return False
        rest = todo
    if output is not None:
        output.update({e: pool[i] for e,i in vals.items()})
    return True


from math import sqrt


from flint import fmpq as Q
from flint import fmpq_poly as P
from flint import fmpz_mat

# The polynomial certificate construction adapts the project's proof/links.py.
# Here the scaled values c_j = -2 cos(2 pi / j) also admit j=8 and j=10.
LINEAR = {3: 1, 4: 0, 6: -1}


def check(t):
    if not t:
        raise ArithmeticError("unverified algebraic certificate")


def interval_sign(p, a, b):
    if not p:
        return 0
    # The defining interval is in [-2,2]. Bound |p'| on this larger interval.
    rate = sum(i * abs(p[i]) * 2 ** (i - 1) for i in range(1, len(p)))
    val = p(a)
    check(abs(val) > rate * (b - a))
    return 1 if val > 0 else -1


def det(a, b, c):
    return (
        a[0] * (b[1] * c[2] - b[2] * c[1])
        - a[1] * (b[0] * c[2] - b[2] * c[0])
        + a[2] * (b[0] * c[1] - b[1] * c[0])
    )


def gram(word, rays, c, values, equation):
    """Build 4G, passing duplicate-entry differences to equation()."""
    n = len(word)
    g = [[4 if j == i else None for i in range(n)] for j in range(n)]
    for i, t in enumerate(word):
        j = (i + 1) % n
        g[i][j] = g[j][i] = 2 * c[t]
    for j, e in enumerate(rays):
        i, k = (j - 1) % n, (j + 1) % n
        value = c[word[i]] * c[word[j]] - 4 * values[e]
        if g[i][k] is None:
            g[i][k] = g[k][i] = value
        else:
            equation(g[i][k] - value)
    return g


def verify_field(fans, ne, cert):
    """Verify strictness and all Gram conditions over an isolated real root."""
    h = P(cert["polynomial"])
    a, b = (Q(int(t), 10**70) for t in cert["interval"])
    check(-2 <= a < b <= 2 and h(a) * h(b) < 0 and interval_sign(h.derivative(), a, b))

    def zero(x):
        check(not (x % h))

    def sign(x):
        return interval_sign(x % h, a, b)

    c = {k: P([v]) for k, v in LINEAR.items()}
    y = [P(t[:-1]) / Q(t[-1]) for t in cert["values"]]
    needs = set().union(*(set(w) for w, _ in fans))
    if needs.intersection({5, 10}):
        # The first polynomial is the negative root of x^2-x-1.
        c[5] = y.pop(0)
        zero(c[5] ** 2 - c[5] - 1)
        check(sign(c[5]) < 0)
        c[10] = c[5] - 1
    if 8 in needs:
        c[8] = y.pop(0)
        zero(c[8] ** 2 - 2)
        check(sign(c[8]) < 0)
    check(len(y) == ne)
    scales = {}
    for w, rays in fans:
        n = len(rays)
        check(3 <= n <= 5 and len(w) == n)
        g = gram(w, rays, c, y, zero)
        for j, e in enumerate(rays):
            l, r = c[w[j - 1]], c[w[j]]
            scale = (4 - l * l) * (4 - r * r)
            zero(scale - scales.setdefault(e, scale))
            strict = sign(scale - 16 * y[e] ** 2)
            check(strict > 0)
        # A consecutive independent triple determines every remaining ray.
        basis = [0, 1, 2]
        cols = [[P([g[i][t]]) if i == t else g[i][t] for t in basis] for i in range(n)]
        B = [cols[t] for t in basis]
        D = det(*B)
        check(sign(D) > 0)
        extra = [i for i in range(n) if i not in basis]
        for i in extra:
            co = [
                det(*(cols[i] if k == t else B[k] for k in range(3))) for t in range(3)
            ]
            for l in extra:
                zero(g[i][l] * D - sum(x * z for x, z in zip(co, cols[l])))

        for triple in combinations(range(n), 3):
            check(sign(det(*(cols[i] for i in triple))) > 0)
    check(len(scales) == ne)


def relation(numbers, digits):
    """An LLL guess for a short integer relation."""
    import mpmath as mp

    n = len(numbers)
    B = mp.mpf(10) ** digits
    matrix = fmpz_mat(
        [
            [int(i == j) for j in range(n)] + [int(mp.nint(B * t))]
            for i, t in enumerate(numbers)
        ]
    )
    A = matrix.lll()
    coeff = [int(A[0, j]) for j in range(n)]
    if coeff[-1] and max(map(abs, coeff)) ** (n + 1) < 10 ** (digits - 5):
        # An integer relation has two signs. Give the last term positive sign.
        return coeff if coeff[-1] > 0 else [-c for c in coeff]


def encode(y, digits, limit, indices):
    import mpmath as mp

    # A generator can be an entry, or a combination of two entries
    # spanning different quadratic fields.
    generators = y + [(a + b) / 2 for a, b in combinations(y, 2)]
    for x in generators:
        for n in range(1, limit + 1):
            powers = [x**i for i in range(n)]
            h = relation(powers + [x**n], min(30 * (n + 1), digits))
            if h:
                break
        if not h:
            continue
        rows = []
        for t in y:
            coeff = relation(powers + [-t], min(55 * (n + 1), digits))
            if not coeff:
                break
            rows.append(coeff)
        else:
            k = int(mp.floor(x * 10**70))
            return dict(
                polynomial=h,
                interval=[str(k - 1), str(k + 2)],
                values=[rows[i] for i in indices],
            )


def suggest(fans, start):
    """Find a candidate field representation. Only verify() can certify it."""
    import numpy as np
    import sympy as sp
    import mpmath as mp
    from scipy.linalg import qr

    has_p = any(5 in w or 10 in w for w, _ in fans)
    has_o = any(8 in w for w, _ in fans)
    cos = {**LINEAR, 5: (1 - sqrt(5)) / 2}
    cos[8] = -sqrt(2)
    cos[10] = cos[5] - 1
    sin = {k: sqrt(1 - t * t / 4) for k, t in cos.items()}
    estimates = [None] * len(start)
    for w, rays in fans:
        for j, e in enumerate(rays):
            estimates[e] = sin[w[j - 1]] * sin[w[j]] * start[e]

    # Group near-equal estimates only to find a small Newton system.
    approx, indices = [], []
    for t in estimates:
        if all(abs(t - s) > 3e-5 for s in approx):
            approx.append(t)
        indices.append(next(i for i, s in enumerate(approx) if abs(t - s) <= 3e-5))
    x = sp.symbols("x:" + str(len(approx)))
    equations = set()
    c = {k: sp.Integer(t) for k, t in LINEAR.items()}
    c[5] = (1 - sp.sqrt(5)) / 2
    c[10] = c[5] - 1
    c[8] = -sp.sqrt(2)
    seen = set()
    for w, rays in fans:
        q = tuple(indices[e] for e in rays)
        w, q = min((w[r:] + w[:r], q[r:] + q[:r]) for r in range(len(w)))
        if (w, q) in seen:
            continue
        seen.add((w, q))
        mat = sp.Matrix(gram(w, q, c, x, equations.add))
        for part in combinations(range(len(w)), 4):
            equations.add(mat.extract(part, part).det(method="berkowitz"))
    eq = sorted({sp.expand(e) for e in equations} - {0}, key=str)
    jac = sp.Matrix(eq).jacobian(x)
    _, _, pivots = qr(
        np.array(jac.subs(dict(zip(x, approx))), dtype=float).T, pivoting=True
    )
    f = sp.lambdify(x, [eq[i] for i in pivots[: len(x)]], "mpmath")
    if has_o:
        indices = [0] + [i + 1 for i in indices]
    if has_p:
        indices = [0] + [i + 1 for i in indices]
    for dps, limit in [(160, 6), (1000, 18)]:
        with mp.workdps(dps):
            y = list(mp.findroot(f, approx, maxsteps=15, multidimensional=True))
            if has_o:
                y.insert(0, -mp.sqrt(2))
            if has_p:
                y.insert(0, (1 - mp.sqrt(5)) / 2)
            cert = encode(y, dps - 35, limit, indices)
            if cert:
                return cert
    raise ValueError("no proposed field representation")


def propose_cosines(links, n):
    """Fit chamber holonomy to the identity. Never used for verification."""
    import numpy as np
    from scipy.optimize import least_squares

    parts = []
    nrows = 0
    for m in range(3, 6):
        data = [(w, e) for w, e in links if len(w) == m]
        if not data:
            continue
        w, e = map(np.asarray, zip(*data))
        M = len(e)
        a = np.pi - 2 * np.pi / w
        R = np.zeros((m, M, 3, 3))
        R[:, :, 0, 0] = 1
        R[:, :, 1, 1] = R[:, :, 2, 2] = np.cos(a).T
        R[:, :, 1, 2] = -np.sin(a).T
        R[:, :, 2, 1] = np.sin(a).T
        parts.append((m, e.T, R, nrows))
        nrows += 9 * M

    def arrays(t, jac):
        arc = np.zeros((n, 3, 3))
        arc[:, 2, 2] = 1
        arc[:, 0, 0] = arc[:, 1, 1] = np.cos(t)
        arc[:, 1, 0] = np.sin(t)
        arc[:, 0, 1] = -np.sin(t)
        if jac:
            D = np.zeros_like(arc)
            D[:, 0, :] = -arc[:, 1, :]
            D[:, 1, :] = arc[:, 0, :]
            J = np.zeros((nrows, n))
        else:
            err = []
        for m, e, R, offset in parts:
            step = R @ arc[e]
            prefix = [np.eye(3)]
            for A in step:
                prefix.append(prefix[-1] @ A)
            if not jac:
                err.extend((prefix[-1] - np.eye(3)).ravel())
                continue
            suffix = np.eye(3)
            row = offset + np.arange(e.shape[1] * 9)
            for i in reversed(range(m)):
                J[row, np.repeat(e[i], 9)] = (
                    prefix[i] @ R[i] @ D[e[i]] @ suffix
                ).ravel()
                suffix = step[i] @ suffix
        return J if jac else np.asarray(err)

    for a in (0.8, 1.2, 0.5):
        r = least_squares(
            lambda t: arrays(t, False),
            np.full(n, a),
            jac=lambda t: arrays(t, True),
            bounds=(1e-7, np.pi - 1e-7),
            max_nfev=120,
        )
        if np.max(abs(r.fun)) < 1e-7:
            return np.cos(r.x)
    raise ValueError("no proposal")


def incoming(links):
    # The Gram matrix uses the ray between sectors j-1 and j.
    return [(w, r[-1:] + r[:-1]) for w, r in links]


def solve(rows):
    try:
        links = surface(rows)
        if propagate(links):
            return {"kind": "propagated"}
    except Reject:
        return {"kind": "obstruction"}
    except NotImplementedError:
        return {"kind": "open"}
    if any(j not in {3, 4, 5, 6, 8, 10} for w, r in links for j in w):
        return {"kind": "open"}
    try:
        n = len(rows) // 2
        arc = propose_cosines(links, n)
        fans = incoming(links)
        cert = suggest(fans, arc)
        verify_field(fans, n, cert)
        return dict(kind="algebraic", **cert)
    except (ArithmeticError, ValueError, StopIteration, TypeError):
        return {"kind": "open"}


def verify(rows, cert):
    try:
        tag = cert.get("kind")
        links = surface(rows)
        if tag == "algebraic":
            if any(j not in {3, 4, 5, 6, 8, 10} for w, r in links for j in w):
                return False
            verify_field(incoming(links), len(rows) // 2, cert)
            return True
        if tag not in ("propagated", "obstruction"):
            return False
        return propagate(links) and tag == "propagated"
    except Reject:
        return tag == "obstruction"
    except (
        KeyError,
        ValueError,
        IndexError,
        ArithmeticError,
        TypeError,
        AttributeError,
        NotImplementedError,
    ):
        return False
