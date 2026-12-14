"""Verify folded and flat solutions by exact Gram matrices. No numerical input."""
from itertools import combinations
from pathlib import Path
import sys

from flint import fmpq as Q, fmpq_poly as P

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "reductions"))
from reduce_maps import edges

# Twice the cosine of a face angle.
C = {"3": 1, "4": 0, "6": -1}


def links(faces):
    """Sector j goes from edge j to edge j+1 in a cyclic vertex link."""
    pairs = sorted({edge for v, w in faces for edge in edges(v)})
    index = {e: i for i, e in enumerate(pairs)}
    turns = {}
    for v, w in faces:
        side = [index[e] for e in edges(v)]
        for i, x in enumerate(v):
            turns.setdefault(x, {})[side[i-1]] = side[i], str(w[i])
    fans = []
    for x in sorted(turns):
        seq = turns[x]
        e = min(seq)
        rays, word = [], ""
        for _ in seq:
            rays.append(e)
            e, c = seq[e]
            word += c
        if e != rays[0] or len(set(rays)) != len(seq):
            raise ValueError("bad vertex cycle")
        fans.append((word, rays))
    return pairs, fans


def check(t):
    if not t:
        raise ArithmeticError("unverified algebraic certificate")


def interval_sign(p, a, b):
    if not p:
        return 0
    # The defining interval is in [-2,2]. Bound |p'| on this larger interval.
    rate = sum(i * abs(p[i]) * 2**(i-1) for i in range(1, len(p)))
    val = p(a)
    check(abs(val) > rate * (b-a))
    return 1 if val > 0 else -1


def det(a, b, c):
    return (a[0]*(b[1]*c[2]-b[2]*c[1]) - a[1]*(b[0]*c[2]-b[2]*c[0])
            + a[2]*(b[0]*c[1]-b[1]*c[0]))


def verify(fans, ne, cert):
    h = P(cert["polynomial"])
    a, b = (Q(int(x), 10**70) for x in cert["interval"])
    check(-2 <= a < b <= 2 and h(a)*h(b) < 0 and interval_sign(h.derivative(), a, b))

    def sign(x):
        return interval_sign(x % h, a, b)

    # y = exterior fold cosine times sqrt(3) on edges with exactly one
    # incident rectangle. This makes every entry of 4G rational in y.
    y = [P(t[:-1])/Q(t[-1]) for t in cert["values"]]
    check(len(y) == ne)
    flat = set()
    for w, rays in fans:
        n = len(rays)
        check(3 <= n <= 5 and len(w) == n)
        g = [[P([4]) if i == j else None for j in range(n)] for i in range(n)]
        for j, c in enumerate(w):
            g[j][(j+1)%n] = g[(j+1)%n][j] = P([2*C[c]])
        for j, e in enumerate(rays):
            l, r = w[j-1], w[j]
            k = (l == '4') + (r == '4')
            strict = sign((3 if k == 1 else 1) - y[e]**2)
            check(strict >= 0)
            if not strict:
                check(sign(y[e]) > 0 and C[l]+C[r] > 0)
                flat.add(e)
            d = C[l]*C[r] - (3, 2, 4)[k]*y[e]
            i, t = (j-1)%n, (j+1)%n
            if g[i][t] is not None:
                check(not ((g[i][t] - d) % h))
            g[i][t] = g[t][i] = d

        # A positive consecutive triple gives a basis. The remaining
        # rays lie in its span iff the Gram Schur complement vanishes.
        j = next(j for j, e in enumerate(rays) if e not in flat)
        basis = [(j-1)%n, j, (j+1)%n]
        cols = [[g[i][t] for t in basis] for i in range(n)]
        B = [cols[t] for t in basis]
        D = det(*B)
        check(sign(D) > 0)
        extra = [i for i in range(n) if i not in basis]
        for i in extra:
            co = [det(*(cols[i] if k == t else B[k] for k in range(3))) for t in range(3)]
            for l in extra:
                check(not ((g[i][l]*D - sum(x*z for x,z in zip(co, cols[l]))) % h))

        # In a weak link allow only isolated straight corners. Check the
        # full cyclic orientation, including triples away from the basis.
        zeros = set()
        for j, e in enumerate(rays):
            if e in flat:
                check(rays[j-1] not in flat and rays[(j+1)%n] not in flat)
                zeros.add(tuple(sorted(((j-1)%n, j, (j+1)%n))))
        for triple in combinations(range(n), 3):
            check(sign(det(*(cols[i] for i in triple))) == int(triple not in zeros))
    return sorted(flat)
