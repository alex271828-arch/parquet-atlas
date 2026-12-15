"""Exact link certificates for the five-word problem and small cores of pass B.

Use c(a) = 2 cos(a) and y_e = sin(a) sin(b) cos(g_e) for the sectors
flanking a ray with exterior fold g_e. The two factors of sine agree at
the two endpoints, since the 60 and 120 degree sectors have equal sine.
All entries of 4G are polynomial in the y_e and c(108).
"""

from collections import Counter, defaultdict
from itertools import combinations
from math import sqrt

import mpmath as mp
from flint import fmpq as Q
from flint import fmpq_poly as P
from flint import fmpz_mat

C = {"3": 1, "4": 0, "6": -1}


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


def verify(fans, ne, cert):
    """Return exactly the zero-fold edges, or raise on any failed identity."""
    h = P(cert["polynomial"])
    a, b = (Q(int(t), 10**70) for t in cert["interval"])
    check(-2 <= a < b <= 2 and h(a) * h(b) < 0 and interval_sign(h.derivative(), a, b))

    def zero(x):
        check(not (x % h))

    def sign(x):
        return interval_sign(x % h, a, b)

    c = {k: P([v]) for k, v in C.items()}
    y = [P(t[:-1]) / Q(t[-1]) for t in cert["values"]]
    if any("5" in w for w, _ in fans):
        # The first polynomial is the negative root of x^2-x-1.
        c["5"] = y.pop(0)
        zero(c["5"] ** 2 - c["5"] - 1)
        check(sign(c["5"]) < 0)
    check(len(y) == ne)
    flat, scales = set(), {}
    for w, rays in fans:
        n = len(rays)
        check(3 <= n <= 5 and len(w) == n)
        g = gram(w, rays, c, y, zero)
        for j, e in enumerate(rays):
            l, r = c[w[j - 1]], c[w[j]]
            scale = (4 - l * l) * (4 - r * r)
            zero(scale - scales.setdefault(e, scale))
            strict = sign(scale - 16 * y[e] ** 2)
            check(strict >= 0)
            if not strict:
                # A straight corner in the link is allowed only when
                # its sides combine into a single arc shorter than pi.
                check(sign(y[e]) > 0 and sign(l + r) > 0)
                flat.add(e)

        # A consecutive independent triple determines every remaining
        # ray by its dot products. Verify the remaining Gram entries.
        j = next(j for j, e in enumerate(rays) if e not in flat)
        basis = [(j - 1) % n, j, (j + 1) % n]
        cols = [[P([g[i][t]]) if i == t else g[i][t] for t in basis] for i in range(n)]
        B = [cols[t] for t in basis]
        D = det(*B)
        check(sign(D) > 0)
        extra = [i for i in range(n) if i not in basis]
        for i in extra:
            co = [det(*(cols[i] if k == t else B[k] for k in range(3))) for t in range(3)]
            for l in extra:
                zero(g[i][l] * D - sum(x * z for x, z in zip(co, cols[l])))

        # All cyclic triples are strictly oriented, apart from those
        # containing an isolated straight corner and its two neighbors.
        zeros = set()
        for j, e in enumerate(rays):
            if e in flat:
                check(rays[j - 1] not in flat and rays[(j + 1) % n] not in flat)
                zeros.add(tuple(sorted(((j - 1) % n, j, (j + 1) % n))))
        for triple in combinations(range(n), 3):
            check(sign(det(*(cols[i] for i in triple))) == int(triple not in zeros))
    check(len(scales) == ne)
    return sorted(flat)


def relation(numbers, digits):
    """An LLL guess for a short integer relation."""
    n = len(numbers)
    B = mp.mpf(10) ** digits
    matrix = fmpz_mat(
        [[int(i == j) for j in range(n)] + [int(mp.nint(B * t))] for i, t in enumerate(numbers)]
    )
    A = matrix.lll()
    coeff = [int(A[0, j]) for j in range(n)]
    if coeff[-1] and max(map(abs, coeff)) ** (n + 1) < 10 ** (digits - 5):
        # An integer relation has two signs. Give the last term positive sign.
        return coeff if coeff[-1] > 0 else [-c for c in coeff]


def encode(y, digits, limit, indices):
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
                polynomial=h, interval=[str(k - 1), str(k + 2)], values=[rows[i] for i in indices]
            )


def suggest(fans, start):
    """Find a candidate field representation. Only verify() can certify it."""
    import numpy as np
    import sympy as sp
    from scipy.linalg import qr

    has_p = any("5" in w for w, _ in fans)
    cos = {**C, "5": (1 - sqrt(5)) / 2}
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
    c = {k: sp.Integer(t) for k, t in C.items()}
    c["5"] = (1 - sp.sqrt(5)) / 2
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
    _, _, pivots = qr(np.array(jac.subs(dict(zip(x, approx))), dtype=float).T, pivoting=True)
    f = sp.lambdify(x, [eq[i] for i in pivots[: len(x)]], "mpmath")
    if has_p:
        indices = [0] + [i + 1 for i in indices]
    for dps, limit in [(160, 6), (1000, 18)]:
        with mp.workdps(dps):
            y = list(mp.findroot(f, approx, maxsteps=15, multidimensional=True))
            if has_p:
                y.insert(0, (1 - mp.sqrt(5)) / 2)
            cert = encode(y, dps - 35, limit, indices)
            if cert:
                return cert
    raise ValueError("no proposed field representation")


# These caches hold only proposals derived during this worker's run.
# Each cache hit undergoes the same exact verification as a new solve.
SINE = {"3": sqrt(0.75), "4": 1.0, "5": sqrt((5 + sqrt(5)) / 8), "6": sqrt(0.75)}


def scaled(fans, start):
    y = [None] * len(start)
    for word, rays in fans:
        for j, e in enumerate(rays):
            y[e] = SINE[word[j - 1]] * SINE[word[j]] * start[e]
    return y


class FoldCache:
    """No preloaded values. Copies of an exact field can supply subsets of its palette."""

    def __init__(self):
        self.tables = {}
        self.count = Counter()

    def _remember(self, cert, n):
        has_p = len(cert["values"]) - n
        prefix = cert["values"][:has_p]
        lo = int(cert["interval"][0]) / 10**70
        key = (tuple(cert["polynomial"]), round(lo, 10), bool(has_p))
        header = {k: v for k, v in cert.items() if k != "values"}
        _, _, values = self.tables.setdefault(key, (header, prefix, {}))
        for t in cert["values"][has_p:]:
            # Approximate lookup only. Round-off can at worst force a new solve.
            y = sum(v * lo**i for i, v in enumerate(t[:-1])) / t[-1]
            values[round(10000 * y)] = t

    def lookup(self, fans, start):
        """Return a checked pair or None, without starting a nonlinear solve."""
        if not self.tables:
            return None
        has_p = any("5" in word for word, rays in fans)
        estimates = scaled(fans, start)
        keys = [round(10000 * y) for y in estimates]
        signature = set(keys)
        for (h, root, p), (header, prefix, values) in reversed(self.tables.items()):
            if has_p != p:
                continue
            get = values.get
            # Neighboring buckets handle a true value near a rounding boundary.
            subst = {k: get(k) or get(k - 1) or get(k + 1) for k in signature}
            if not all(subst.values()):
                continue
            cert = dict(header, values=prefix + [subst[k] for k in keys])
            try:
                flat = verify(fans, len(start), cert)
            except (ArithmeticError, AssertionError, ValueError, StopIteration):
                self.count["failed_transfer"] += 1
                continue
            self.count["transferred"] += 1
            return cert, flat
        return None

    def solve(self, fans, start):
        result = self.lookup(fans, start)
        if result is not None:
            return result
        self.count["suggest"] += 1
        cert = suggest(fans, start)
        flat = verify(fans, len(start), cert)
        self._remember(cert, len(start))
        return cert, flat


class StarCache(FoldCache):
    def __init__(self):
        super().__init__()
        self.rows = {}

    def learn(self, fans, ne, cert):
        """The data learned here only suggest witnesses. Verify on every use."""
        h = tuple(cert["polynomial"])
        root = round(int(cert["interval"][0]) / 10**70, 10)
        p = len(cert["values"]) - ne
        prefix = cert["values"][:p]
        values = list(map(tuple, cert["values"][p:]))
        header = {k: v for k, v in cert.items() if k != "values"}
        _, _, rows = self.rows.setdefault((h, root, bool(p)), (header, prefix, defaultdict(set)))
        for w, rays in fans:
            q = tuple(values[e] for e in rays)
            for word, entries in ((w, q), (w[::-1], q[:1] + q[:0:-1])):
                for j in range(len(w)):
                    rows[word[j:] + word[:j]].add(entries[j:] + entries[:j])

    def solve(self, fans, start):
        cert, flat = super().solve(fans, start)
        self.learn(fans, len(start), cert)
        return cert, flat

    def predict(self, fans, ne, budget=32):
        p = any("5" in word for word, _ in fans)
        for (_, _, has_p), (header, prefix, rows) in reversed(self.rows.items()):
            if p != has_p or not all(w in rows for w, _ in fans):
                continue
            todo = [(rays, rows[w]) for w, rays in fans]
            left = budget

            def assign(todo, values):
                nonlocal left
                if left <= 0:
                    return
                left -= 1
                while todo:
                    rest = []
                    for rays, candidates in todo:
                        choices = [
                            t
                            for t in candidates
                            if all(values[e] is None or values[e] == a for e, a in zip(rays, t))
                        ]
                        if not choices:
                            return
                        if len(choices) == 1:
                            for e, a in zip(rays, choices[0]):
                                values[e] = a
                        else:
                            rest.append((rays, choices))
                    if len(rest) == len(todo):
                        break
                    todo = rest
                if todo:
                    rest.sort(key=lambda r: len(r[1]))
                    rays, choices = rest[0]
                    for t in sorted(choices):
                        v = values.copy()
                        for e, a in zip(rays, t):
                            v[e] = a
                        result = assign(rest[1:], v)
                        if result is not None:
                            return result
                    return
                if None in values:
                    return
                cert = dict(header, values=prefix + list(map(list, values)))
                try:
                    return cert, verify(fans, ne, cert)
                except (ArithmeticError, AssertionError, ValueError, StopIteration):
                    self.count["failed_prediction"] += 1

            result = assign(todo, [None] * ne)
            if result is not None:
                self.count["predicted"] += 1
                return result
        return None
