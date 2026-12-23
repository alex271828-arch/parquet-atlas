"""Closed squared-distance exclusions from three unit squares and unit edges.

Keep the perpendicular bisector of two distinct labels even when their
separation tends to zero. The two limiting sphere lifts then give polynomial
necessary conditions without dividing by the vanishing separation.
"""

from collections import defaultdict
from functools import lru_cache
from math import comb, lcm

from flint import fmpz_poly


def _pairs(faces):
    """Embed the patch by incidence, allowing either orientation of every face."""
    edges, wings = defaultdict(set), defaultdict(list)
    for face in faces:
        for i, a in enumerate(face):
            c = face[i - 1]
            edges[a].add(c)
            edges[c].add(a)
            if len(face) == 4:
                # A,C,E,B in cyclic order. B is adjacent to A and E to C.
                e, b = face[i - 2], face[i - 3]
                wings[a, c].append((b, e))
                wings[c, a].append((e, b))

    for (a, c), sides in wings.items():
        for b, e in sides:
            if a >= b:
                continue
            for x, left in sides:
                for y, right in wings.get((b, e), ()):
                    square_labels = {a, b, c, e, x, left, y, right}
                    if len(square_labels) != 8:
                        continue
                    tips = edges[a] & edges[b] & edges[x] & edges[y]
                    for tip in tips - square_labels:
                        for k in (edges[tip] & edges[x] & edges[y]) - square_labels:
                            used = square_labels | {tip, k}
                            first = (edges[x] & edges[left] & edges[k]) - used
                            second = (edges[y] & edges[right] & edges[k]) - used
                            if any(edges[p] & second for p in first):
                                yield tuple(sorted((c, tip)))
                                yield tuple(sorted((e, tip)))


def _resultant(f, g):
    """Every common finite root makes this zero, even at a degree drop."""
    a, b, c = f
    d, e, h = g
    return (a * h - c * d) ** 2 - (a * e - b * d) * (b * h - c * e)


def _conditions():
    """Necessary equations on u=|C-D|²/4=|E-D|²/4 in [0,1].

    Fix A,B=(∓1/2,0,0), C=A+j, E=B+j, j=(0,1,0). The tip D
    adjacent to A,B is (0,d,z), d=1-2u, z²=3/4-d². The side squares
    force X=(h,0,v), L=X+j and Y=(−h,0,v), R=Y+j. Indeed, on the
    left |X-A|²=|X-D|²=1 gives h=1/2-2vz and
    v((1+4z²)v-4z)=0. The first lift X=B is forbidden. The same
    argument on the right excludes Y=A. Thus h=H/T, T>0.

    K is unit from X,Y,D. Since X and Y are distinct, K=(0,g,v+w).
    Write r=1-h². Then g²+w²=r, d²+(z-v)²=r and
    gd+w(z-v)=r-1/2. Eliminating w gives the first quadratic below.
    In particular r>=1/4 and 3-4d²>=0.
    """
    d = fmpz_poly([1, -2])
    H, T = 3 * d * d - 2, 2 - 2 * d * d
    W, B, J = T * T, H * H, 2 * H * T
    R = W - B
    circle = (4 * R, -4 * d * (2 * R - W), 4 * R * (d * d - 1) + W)

    # P is unit from X,L,K and P' from Y,R,K. With U=K-X, |U|=1,
    # j.U=g. A lift has P=X+(j+U+s j×U)/(2(1+g)),
    # s²=2(1+2g)/(1-g). Indeed g>=-1/2 by the circumradius bound,
    # and g=1 would give K=L. Replace h by -h for P'.
    # Equal lift signs give |P-P'|²=h²(1+2g)(3-2g)/(1-g²).
    # Opposite signs give |P-P'|²=(h(1+2g)+s w)²/(1+g)².
    # Setting either distance squared to 1 and using w²=1-g²-h²
    # gives one of the following three quadratics after clearing T².
    equal = (4 * B - W, -4 * B, W - 3 * B)
    opposite = [(4 * B - 3 * W - 2 * q, 2 * W + q - 4 * B, W + q - 3 * B) for q in (J, -J)]
    return (3 - 4 * d * d, 4 * R - W), tuple(_resultant(circle, q) for q in [equal, *opposite])


def _bernstein(poly):
    """Convert the power basis on [0,1] to integer-scaled Bernstein coefficients."""
    n = poly.degree()
    if n < 0:
        return (0,)
    scale = lcm(*(comb(n, j) for j in range(n + 1)))
    a = [int(poly[j]) * (scale // comb(n, j)) for j in range(n + 1)]
    return tuple(sum(a[j] * comb(i, j) for j in range(i + 1)) for i in range(n + 1))


def _bisect(row):
    """de Casteljau at 1/2, multiplying both outputs by 2**degree."""
    left, right = [], []
    while row:
        left.append(row[0] << (len(row) - 1))
        right.append(row[-1] << (len(row) - 1))
        row = tuple(a + b for a, b in zip(row, row[1:]))
    return tuple(left), tuple(reversed(right))


@lru_cache(None)
def _intervals(depth=14):
    # A polynomial lies between its extreme Bernstein coefficients on
    # the entire CLOSED cell. Equality at an endpoint never excludes it.
    guards, equations = _conditions()
    start = tuple(map(_bernstein, guards + equations))
    size = 1 << depth
    stack = [(0, size, start)]
    rejected = []
    while stack:
        lo, hi, rows = stack.pop()
        if any(max(r) < 0 for r in rows[:2]) or all(min(r) > 0 or max(r) < 0 for r in rows[2:]):
            if rejected and rejected[-1][1] == lo:
                lo = rejected.pop()[0]
            rejected.append((lo, hi))
        elif hi - lo > 1:
            mid = (lo + hi) // 2
            left, right = zip(*map(_bisect, rows))
            stack.extend(((mid, hi, right), (lo, mid, left)))
    return tuple((4 * lo / size, 4 * hi / size) for lo, hi in rejected)


def exclusions(faces):
    """Return (i,j,lo,hi) excluding lo <= |p_i-p_j|² <= hi, with dyadic endpoints."""
    return [(i, j, lo, hi) for i, j in sorted(set(_pairs(faces))) for lo, hi in _intervals()]
