"""Recover the ten row indices and all legal transverse crossings exactly."""

from pathlib import Path
from itertools import product, combinations
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from parquet_mixed_chains import REAL
from functools import cmp_to_key


def ordered(values, reverse=False):
    return sorted(
        values, key=cmp_to_key(lambda a, b: int(REAL.lt(b, a)) - int(REAL.lt(a, b))), reverse=reverse
    )


from double import A, E, cross as exceptions


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def cross(a, b):
    return tuple(a[i - 2] * b[i - 1] - a[i - 1] * b[i - 2] for i in range(3))


def unit(v):
    n = dot(v, v).sqrt()
    return tuple(a / n for a in v)


def reflect(x, n):
    return tuple(a - 2 * dot(x, n) * b for a, b in zip(x, n))


def circles(g):
    out = []
    for x in g:
        if all(abs(dot(x, y)) != 1 for y in out):
            out.append(x)
    return out


def run():
    t = (REAL(1) + REAL(5).sqrt()) / 2
    V = []
    for a, b in product([-1, 1], repeat=2):
        v = (REAL(0), REAL(a), b * t)
        V.extend(v[j:] + v[:j] for j in range(3))
    p = unit(V[0])
    first = circles(
        unit(tuple(a + b for a, b in zip(v, w))) for v, w in combinations(V, 2) if dot(v, w) == t
    )
    second = [reflect(v, p) for v in first]
    assert len(first) == 15
    mer = [u for u in first if dot(u, p) == 0]
    assert len(mer) == 5
    for u in mer:
        for w in first + second:
            assert any(abs(dot(reflect(w, u), v)) == 1 for v in first + second)
    rest = circles(first + second)
    assert len(rest) == 25
    lines = [v if REAL.lt(0, dot(v, p)) else tuple(-x for x in v) for v in rest if dot(v, p) != 0]
    # No two rays of different systems, away from the meridians, can
    # meet at one of the four permitted angles. Nor can they be opposite.
    for i, j in product(range(10), range(10, 20)):
        assert abs(dot(lines[i], lines[j])) not in (0, REAL(1) / 2, (t - 1) / 2, 1)
    mer += [tuple(-a for a in v) for v in mer]
    m = mer[0]
    assert ordered(dot(m, k) for k in mer) == ordered(
        [REAL(1), REAL(-1)] + [t / 2, -t / 2, (t - 1) / 2, (1 - t) / 2] * 2
    )
    n = next(k for k in mer if dot(m, k) == t / 2 and REAL.lt(dot(cross(m, k), p), 0))

    def row(M):
        pts = [unit(cross(M, k)) for k in lines]
        # All lie on the half-circle selected by M cross p.
        assert all(REAL.lt(0, dot(x, cross(M, p))) for x in pts)
        vals = ordered([dot(x, p) for x in pts], reverse=True)
        cuts = [x for i, x in enumerate(vals) if i == 0 or x != vals[i - 1]]
        assert len(cuts) == 10
        ranks = [1 + cuts.index(dot(x, p)) for x in pts]
        for r in range(1, 11):
            # Equal unoriented angular intervals of 90, 60 or 36 degrees.
            group = [M] + [k for i, k in zip(ranks, lines) if i == r]
            d = len(group)
            assert d in (2, 3, 5)
            for k in group:
                expected = {2: [0], 3: [REAL(1) / 2] * 2, 5: [(t - 1) / 2, t / 2] * 2}[d]
                assert ordered(abs(dot(k, x)) for x in group if x != k) == ordered(expected)
        return ranks, [pts[ranks.index(r)] for r in range(1, 11)]

    left, v = row(m)
    right, w = row(n)
    edges = list(zip(left, right))
    assert sorted(edges) == sorted(E)
    assert sorted(edges[:10]) in (A, sorted(E[10:]))
    for i, j in combinations(range(20), 2):
        a, b = edges[i]
        u, r = edges[j]
        if (a - u) * (b - r) >= 0:
            continue
        # A pair from a single system crosses only at a right angle.
        same = i // 10 == j // 10
        assert same == ({edges[i], edges[j]} in exceptions)
        if same:
            assert dot(lines[i], lines[j]) == 0
    print("Verified 25 circles, 10 rows, 20 transverse arcs and both legal crossings.")
    # Develop the remaining lunes by reflection. The two legal crossings
    # are at the common point on the equator (or both pass through).
    mer0 = cross(m, p)
    mer1 = cross(n, p)
    q = unit(tuple(a + b for a, b in zip(mer0, mer1)))
    for e in exceptions:
        assert all(dot(q, lines[edges.index(j)]) == 0 for j in e)
    pts = {100: p, 101: tuple(-x for x in p)}
    for i in range(10):
        pts.update({10 * i + j: u for j, u in enumerate(v)})
        pts[i + 102] = q
        v, w = w, [reflect(u, n) for u in v]
        m, n = n, reflect(m, n)
        q = reflect(q, m)
    assert all(pts[j] == x for j, x in enumerate(v))
    return pts, rest


if __name__ == "__main__":
    run()
