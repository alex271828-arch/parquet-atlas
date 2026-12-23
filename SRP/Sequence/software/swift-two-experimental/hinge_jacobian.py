"""Check independent joint residuals on every formal sign branch.
Local version of the catalogue study, spin-investigation/second/joint.py.
Only used to select a walk from the supplied face list.
"""

from flint import acb, arb, ctx
from functools import lru_cache


def edge(a, b):
    return min(a, b), max(a, b)


class J:
    __slots__ = "a", "x", "y"

    def __init__(t, a, x=0, y=0):
        t.a, t.x, t.y = a, x, y

    def __add__(p, q):
        return J(p.a + q.a, p.x + q.x, p.y + q.y)

    def __sub__(p, q):
        return J(p.a - q.a, p.x - q.x, p.y - q.y)

    def __neg__(p):
        return J(-p.a, -p.x, -p.y)

    def __mul__(p, q):
        return J(p.a * q.a, p.x * q.a + p.a * q.x, p.y * q.a + p.a * q.y)

    def inv(p):
        v = 1 / p.a
        g = -v * v
        return J(v, g * p.x, g * p.y)

    def sqrt(p):
        z = p.a
        v = (acb(0, 1) * (-z).sqrt() if z.real < 0 else z.sqrt()) if type(z) == acb else z**0.5
        g = 1 / (v + v)
        return J(v, g * p.x, g * p.y)


def wedge(p, q):
    return p.x * q.y - p.y * q.x


def sq(x):
    return x * x


def corners(f, *, trivalent=False):
    m = [{} for _ in range(1 + max(map(max, f)))]
    perimeters = [0] * len(m)
    for p in f:
        for i, v in enumerate(p):
            perimeters[v] += {3: 10, 4: 15, 5: 18}[len(p)]
            a = p[(i + 1) % len(p)]
            assert a not in m[v]
            m[v][a] = p[i - 1], len(p)
    for v, L in enumerate(m):
        if perimeters[v] >= 60 or len(L) < (3 if trivalent else 4) or len(L)>5:
            raise ValueError("Unsupported degree or angle sum at vertex")
        assert all(v in m[a] for a in L)
        u = min(L)
        for _ in range(len(L) - 1):
            u = L[u][0]
            assert u != min(L)
        assert L[u][0] == min(L)
    return m


def op(M, v, known):
    L = M[v]
    t = min(a for a in L if edge(v, a) not in known)
    begin = t
    arcs = []
    for _ in range(3):
        t, n = L[t]
        part = [n]
        while edge(v, t) in known:
            part.append(known[edge(v, t)])
            t, n = L[t]
            part.append(n)
        arcs.append((tuple(part), edge(v, t)))
    assert t == begin and len(set(e for p, e in arcs)) == 3
    return arcs


def simple(parts):
    a, b, c = sorted(parts, key=len)
    return len(b) == 1 and len(c) == 3 and sorted([a[0], b[0]]) == sorted([c[0], c[2]])


def plan(M, seeds, order, pairs):
    known = {e: i for i, e in enumerate(seeds)}
    steps = []
    for v in order:
        arcs = op(M, v, known)
        for p, e in arcs:
            known[e] = len(known)
        steps.append(tuple(p for p, e in arcs))
    end = []
    for pair in pairs:
        for v in pair:
            arcs = op(M, v, known)
            j = next(i for i, (p, e) in enumerate(arcs) if e == pair)
            end.append(tuple(p for p, e in arcs[j:] + arcs[:j]))
    return tuple(steps), tuple(end)


@lru_cache(None)
def sectors(bits):
    result = {}
    for n in [3, 4, 5]:
        a = arb.pi() * (n - 2) / n
        if bits:
            result[n] = J(acb(a.cos())), J(acb(a.sin()))
        else:
            result[n] = J(complex(float(a.cos()))), J(complex(float(a.sin())))
    return result


def arc(p, X, S):
    # First column and remaining first-row entries of a rotation.
    c, s = S[p[0]]
    zero = J(c.a * 0)
    if len(p) == 1:
        return c, s, zero, -s, zero
    x, y = X[p[1]]
    b, t = S[p[2]]
    l = c * b - s * x * t
    m = s * b + c * x * t
    n = y * t
    r = -c * t - s * x * b
    w = s * y
    if len(p) == 3:
        return l, m, n, r, w
    assert len(p) == 5
    x2, y2 = X[p[3]]
    d, u = S[p[4]]
    j = r * x2 + w * y2
    return (
        l * d + j * u,
        m * d + ((-s * t + c * x * b) * x2 - c * y * y2) * u,
        n * d + (y * b * x2 + x * y2) * u,
        -l * u + j * d,
        -r * y2 + w * x2,
    )


def row(A, B, C):
    return (A[3] * B[1] + A[4] * B[2], A[4] * B[1] - A[3] * B[2], C[0] - A[0] * B[0])


def joint(U, V):
    a, b, r = U
    c, d, s = V
    return sq(r * d - b * s) + sq(a * s - r * c) - sq(a * d - b * c)


def close(U, V, L, M, X, S, mode):
    if mode == "plain" or not (simple(L) or simple(M)):
        return joint(U, V)
    if not simple(L):
        return close(V, U, M, L, X, S, mode)
    a, b, r = U
    c, d, s = V
    p = next(t for t in L if len(t) == 3)
    tau = S[p[0]][1] * S[p[2]][1] * X[p[1]][1]
    return c * (a * r + b * tau) + d * (b * r - a * tau) - s * (a * a + b * b)


def chart(t):
    w = J(1)
    h = (w + t * t).inv()
    return (w - t * t) * h, (t + t) * h


def evaluate(P, seedvals, good, S, mode="plain"):
    steps, end = P

    def solve(i, X):
        if i == len(steps):
            U, V, W, T = (row(*(arc(p, X, S) for p in parts)) for parts in end)
            f = close(U, V, end[0], end[1], X, S, mode)
            g = close(W, T, end[2], end[3], X, S, mode)
            if not (good(f.a) and good(g.a) and good(wedge(f, g))):
                return
            return f, g
        arcs = [arc(p, X, S) for p in steps[i]]
        rows = [row(arcs[j], arcs[(j + 1) % 3], arcs[(j + 2) % 3]) for j in range(3)]
        out = []
        free = simple(steps[i])
        for a, b, r in rows:
            d = a * a + b * b
            if not good(d.a):
                return
            if not out:
                h = d - r * r
                if not good(h.a):
                    return
                if free:
                    p = next(p for p in steps[i] if len(p) == 3)
                    tau = S[p[0]][1] * S[p[2]][1] * X[p[1]][1]
                else:
                    tau = h.sqrt()
            D = d.inv()
            out.append((a * r * D, b * r * D, b * tau * D, a * tau * D))
        left = solve(i + 1, X + [(l + p, m - q) for l, m, p, q in out])
        if not left or free:
            return left
        right = solve(i + 1, X + [(l - p, m + q) for l, m, p, q in out])
        if not right:
            return
        return left[0] * right[0], left[1] * right[1]

    return solve(0, seedvals)


def passes(P, bits, mode="plain"):
    with ctx.workprec(bits or 64):
        T = acb if bits else complex
        good = (lambda a: a.is_finite() and 0 not in a) if bits else (lambda a: abs(a) > 1e-13)
        values = [chart(J(T(1) / 3, 1, 0)), chart(J(T(2) / 7, 0, 1))]
        ans = evaluate(P, values, good, sectors(bits), mode)
        return bool(ans and (not bits or good(wedge(*ans))))
