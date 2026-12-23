"""Ten distinct infinitesimally rigid unit-edge icosahedral frameworks.

Python >= 3.8, standard library only. Run with python -B research/srp_icosahedron_check.py.
Self-intersections are allowed. This check establishes a lower bound.
"""
from fractions import Fraction
from itertools import combinations, product

# Store each coordinate as (x,y) standing for (x+y*sqrt(5))/20.
V = []
for e, h in product((1, -1), repeat=2):
    v = ((5 * e, 5 * e), (0, 0), (10 * h, 0))
    V.extend(v[k:] + v[:k] for k in range(3))


def dent(v):
    """Multiply by -1+2*sqrt(5)/5, reflecting through the neighbour plane."""
    assert all(x % 5 == 0 for x, y in v)
    return tuple((-x + 2 * y, -y + 2 * x // 5) for x, y in v)


def distance(u, v):
    """Return the coefficients of 400 times the squared distance."""
    a = b = 0
    for (x, y), (z, w) in zip(u, v):
        r, s = x - z, y - w
        a += r * r + 5 * s * s
        b += 2 * r * s
    return a, b


pairs = list(combinations(range(12), 2))
edges = [(i, j) for i, j in pairs if distance(V[i], V[j]) == (400, 0)]
assert len(edges) == 30 and all(e in edges for e in combinations(range(3), 2))


def determinant(rows):
    """Gaussian elimination in F_11."""
    assert len(rows) == 27 and all(len(r) == 27 for r in rows)
    d = 1
    for i in range(27):
        pivot = next((j for j in range(i, 27) if rows[j][i] % 11), None)
        if pivot is None:
            return 0
        if pivot != i:
            rows[i], rows[pivot] = rows[pivot], rows[i]
            d = -d
        d = d * rows[i][i] % 11
        inv = pow(rows[i][i], -1, 11)
        for j in range(i + 1, 27):
            c = rows[j][i] * inv % 11
            rows[j] = [(x - c * y) % 11 for x, y in zip(rows[j], rows[i])]
    return d


def check(S):
    assert all(i not in S or j not in S for i, j in edges)
    P = [dent(v) if i in S else v for i, v in enumerate(V)]
    assert len(set(P)) == 12
    assert all(distance(P[i], P[j]) == (400, 0) for i, j in edges)
    # Sum_i |p_i - centroid|^2 = (1/12) Sum_{i<j} |p_i-p_j|^2.
    coeff = sum(distance(P[i], P[j])[1] for i, j in pairs)
    # Reduce sqrt(5) to 4 modulo 11, which preserves addition and products.
    p = [[(x + 4 * y) * pow(20, -1, 11) % 11 for x, y in v] for v in P]
    rows = []
    for i, j in edges:
        if j < 3:  # Pin the triangular face on vertices 0,1,2.
            continue
        row = [0] * 36
        for k in range(3):
            row[3 * i + k] = p[i][k] - p[j][k]
            row[3 * j + k] = -row[3 * i + k]
        rows.append(row[9:])
    return Fraction(coeff, 400 * 12), determinant(rows)


if __name__ == "__main__":
    seen = set()
    for S in [(), (0,), (0, 5), (0, 9), (0, 5, 10)]:
        b, d = check(S)
        print(f"S={str(S):12s} sqrt(5) coefficient {str(b):6s} determinant mod 11 = {d}")
        assert d != 0
        # Conjugation preserves distinctness, all edge equations and nonzero
        # determinants. It reverses the sign of the irrational coefficient.
        seen.update([b, -b])
    assert len(seen) == 10
    print("10 pairwise noncongruent infinitesimally rigid frameworks verified.")
