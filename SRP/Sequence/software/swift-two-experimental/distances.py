"""Necessary squared-distance bounds for Swift Two's entire angular domain.

Use all rigid two-anchor frames, then propagate distances around regular
faces. Arb encloses algebraic constants. The propagation grid has exact
integer endpoints and rounds every multiplication outwards.
"""

from functools import lru_cache
from itertools import combinations
from math import inf, nextafter

from flint import ctx

_SCALE = 1 << 64
_ROUNDS = 3


def _enclose(value):
    scaled = value * _SCALE
    if not scaled.is_finite():
        raise ArithmeticError("Nonfinite distance bound")
    return (int(scaled.lower().floor().unique_fmpz()),
            int(scaled.upper().ceil().unique_fmpz()))


def _outward(lo, hi):
    lower, upper = lo / _SCALE, hi / _SCALE
    # Multiplication by a power of two is exact here. Python compares a
    # float with a potentially much wider integer without rounding the int.
    if lower * _SCALE > lo:
        lower = nextafter(lower, -inf)
    if upper * _SCALE < hi:
        upper = nextafter(upper, inf)
    return lower, upper


def _axial_range(d, xa, xb, ya, yb):
    """Enclose |X-Y|² given the other five squared lengths in ABXY."""
    if not d > 0:
        raise ArithmeticError("Unresolved distance between circle anchors")
    # p and q are the scalar products of X-A and Y-A with B-A.
    p, q = (d + xa - xb) / 2, (d + ya - yb) / 2
    h, k = xa - p*p/d, ya - q*q/d
    if h < 0 or k < 0:
        raise ArithmeticError("Inconsistent circle radii")
    # The upper endpoints accommodate a tangent frame even when an
    # enclosure of a squared height straddles zero.
    spread = 2 * (h.upper() * k.upper()).sqrt()
    center = xa + ya - 2*p*q/d
    return _enclose(center - spread)[0], _enclose(center + spread)[1]


def _intersect(table, i, j, lo, hi):
    old = table[i][j]
    new = max(lo, old[0]), min(hi, old[1])
    if new[0] > new[1]:
        raise ArithmeticError(f"Inconsistent squared distance for {i}, {j}")
    if new == old:
        return False
    table[i][j] = table[j][i] = new
    return True


def _propagate(faces, table):
    from geo_lib.algebraic import arb_of, cosine

    # For s_i = |X-P_i|² around a regular n-gon, s_i is a constant plus
    # a first harmonic, so s_d = s_a + f*(s_c-s_b) for consecutive abcd
    # and f=1+2*cos(2*pi/n). Also solve for the inner two entries.
    rules = []
    for face in faces:
        n = len(face)
        if n < 4:
            continue
        factor = 1 + 2 * arb_of(cosine(2, n))
        if not factor > 0:
            continue
        f, inv = _enclose(factor), _enclose(1/factor)
        outside = tuple(i for i in range(len(table)) if i not in face)
        cycle = list(face) + list(face[:3])
        for i in range(n):
            a, b, c, d = cycle[i:i+4]
            rules.append((outside, a, b, c, d, f))
            if n != 4:  # On a square rotations give all four formulas.
                rules.extend(((outside, d, c, b, a, f),
                              (outside, b, a, d, c, inv),
                              (outside, c, d, a, b, inv)))

    for _ in range(_ROUNDS):
        changed = False
        for outside, a, b, c, d, (p, q) in rules:
            for v in outside:
                row = table[v]
                left = row[c][0] - row[b][1]
                right = row[c][1] - row[b][0]
                lo = row[a][0] + left * (q if left < 0 else p) // _SCALE
                hi = row[a][1] - ((-right) * (q if right > 0 else p) // _SCALE)
                changed |= _intersect(table, v, d, lo, hi)
        if not changed:
            break


def bounds(model):
    """Return sorted (i,j,lo,hi) for tightened non-cofacial pairs, i < j.

    The caller supplies a Tor planner.Map. Bounds are closed. A failed
    intersection raises ArithmeticError and yields no partial table.
    """
    from geo_lib.algebraic import arb_of
    from planner import bits

    d, n = model.d, model.n
    prior = (0, n*n*_SCALE)
    with ctx.workprec(160):
        radii = [arb_of(r) for r in model.radii]
        fixed = [_enclose(r) for r in radii]
        table = [[fixed[t] if t else prior for t in row] for row in d]

        @lru_cache(None)
        def axial(*codes):
            return _axial_range(*(radii[t] for t in codes))

        pairs = [(i, j) for i, j in combinations(range(n), 2) if not d[i][j]]
        for i, j in pairs:
            common = model.adj[i] & model.adj[j]
            for a, b in combinations(bits(common), 2):
                if d[a][b]:
                    span = axial(d[a][b], d[i][a], d[i][b], d[j][a], d[j][b])
                    _intersect(table, i, j, *span)
        _propagate(model.faces, table)

    return [(i, j, *_outward(*table[i][j])) for i, j in pairs if table[i][j] != prior]
