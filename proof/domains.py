"""Build the local geometry tables for the common C++ vertex search.

Each cyclic vertex link supplies a joint cover of its fold cosines. A finite
dictionary also transports exactly known folds through quadrivalent stars.
"""

from functools import cache
from pathlib import Path

from belts import (BINS, DEGREES, DEN, FREE, ONE, ZERO, _add, _advance, _convex,
                   _cross, _div, _dot, _meet, _mul, _root, _square, _sub, _trig,
                   hinge_bound)


def _pins(path, links):
    """Compute scaled folds in the real algebraic numbers.

    A pin is the interior dihedral cosine times the two incident sector
    sines. The scaling agrees across an edge since labels 3 and 6 have
    equal sines. Zero indices leave values unknown, negative ones reject.
    """
    from flint.types._gr import gr_real_qqbar_ctx

    real = gr_real_qqbar_ctx.new()
    cosine = {"3": real(1) / 2, "4": real(0), "5": (1 - real(5).sqrt()) / 4,
              "6": -real(1) / 2}
    values = [None]

    def index(y, insert=False):
        for i in range(1, len(values)):
            if values[i] == y:
                return i
        if insert:
            values.append(y)
            return len(values) - 1
        return 0

    def triangle(w):
        a, b, c = map(cosine.get, w)
        return index(c - a*b, True)

    def across(w, y):
        # p and q are the two diagonal dot products. Strict convexity
        # places the other two rays on opposite sides of the first diagonal.
        a, b, c, d = map(cosine.get, w)
        p = a*b + y
        z = 1 - p*p
        u = z - a*a - b*b + 2*a*b*p
        v = z - d*d - c*c + 2*d*c*p
        if any(real.cmp(g, 0) <= 0 for g in (z, u, v)):
            return None
        q = (a*d + b*c - p*(a*c + b*d) - (u*v).sqrt()) / z
        result = (y, q - b*c, p - c*d, q - d*a)
        for x1, x2, f in zip((a, b, c, d), (b, c, d, a), result):
            if real.cmp((1 - x1*x1)*(1 - x2*x2) - f*f, 0) <= 0:
                return None
        return result

    base = [triangle(s) if len(s) == 3 else 0 for s in links]
    special = [0, 0, 0] + [triangle(s) for s in ("636", "646", "656", "665")]
    # Include one step from each triangular pin through selected links.
    # This choice affects only the strength of pruning.
    initial = values[1:]
    for s in links:
        if len(s) == 4 and "5" in s and "4" not in s:
            for pin in initial:
                for x in across(s, pin) or ():
                    index(x, True)
    with path.open("w", encoding="ascii", newline="\n") as out:
        print(len(links), len(values), file=out)
        print(*base, file=out)
        print(*special, file=out)
        for i, s in enumerate(links):
            if len(s) == 4:
                for k, pin in enumerate(values[1:], 1):
                    steps = across(s, pin)
                    row = [index(x) for x in steps] if steps else [-1] * 4
                    print(i, k, *row, file=out)


def _pieces(bounds):
    for i in range(BINS):
        x = _meet(bounds, (-DEN + 2*DEN*i // BINS, -DEN + 2*DEN*(i+1) // BINS))
        if x[0] <= x[1]:
            yield x


def _mask(interval):
    # A cell containing an endpoint is included, even if its interior misses.
    a, b = interval
    lo = max(0, (BINS*(a + DEN) - 1) // (2*DEN))
    hi = min(BINS - 1, BINS*(b + DEN) // (2*DEN))
    return (1 << (hi + 1)) - (1 << lo) if a <= b and lo <= hi else 0


def _charts(w):
    """Joint fold enclosures, starting on the incoming ray of the first sector."""
    bounds = [hinge_bound(w[i:] + w[:i]) for i in range(len(w))]
    if len(w) == 3:
        yield bounds
        return

    def at(i, diagonal):
        a, s = _trig(w[i - 1])
        b, t = _trig(w[i])
        return _meet(bounds[i], _div(_sub(diagonal, _mul(a, b)), _mul(s, t)))

    c, s = _trig(w[0])
    a, t = _trig(w[-1])
    if len(w) == 4:
        for X in _pieces(bounds[0]):
            g = _add(_mul(c, a), _mul(X, _mul(s, t)))
            yield X, _advance(w, X), at(2, g), _advance(w[::-1], X)
        return

    # As in belts._five, X and Y determine the neighboring rays x,y of
    # the marked side uv. The diagonal xy then determines the last ray m.
    b, f = _trig(w[1])
    l, r = _trig(w[-2])[0], _trig(w[2])[0]
    u, v = (ONE, ZERO, ZERO), (c, s, ZERO)
    for X in _pieces(bounds[0]):
        x = (a, _mul(t, X), _mul(t, _root(_sub(ONE, _square(X)))))
        for Y in _pieces(bounds[1]):
            y = (_add(_mul(b, c), _mul(_mul(f, s), Y)),
                 _sub(_mul(b, s), _mul(_mul(f, c), Y)),
                 _mul(f, _root(_sub(ONE, _square(Y)))))
            if not _convex((x, u, v, y)):
                continue
            g = _meet(FREE, _dot(x, y))
            det = _sub(ONE, _square(g))
            if g[0] > g[1] or det[1] <= 0:
                continue
            Z = at(3, g)
            if Z[0] > Z[1]:
                continue
            if det[0] <= 0:
                yield X, Y, bounds[2], Z, bounds[4]
                continue
            A, D = _div(_sub(l, _mul(g, r)), det), _div(_sub(r, _mul(g, l)), det)
            num = _sub(ONE, _add(_mul(A, l), _mul(D, r)))
            if num[1] <= 0:
                continue
            H = _root(_div((max(0, num[0]), num[1]), det))
            m = tuple(_add(_add(_mul(A, i), _mul(D, j)), _mul(H, k))
                      for i, j, k in zip(x, y, _cross(x, y)))
            if _convex((x, u, v, y, m)):
                yield X, Y, at(2, _dot(v, m)), Z, at(4, _dot(u, m))


@cache
def _cover(w):
    boxes = {tuple(map(_mask, row)) for row in _charts(w)}
    return sorted(box for box in boxes if all(box))


def _boxes(w):
    n = len(w)
    key, reverse, start = min((t[i:] + t[:i], rev, i)
                              for rev, t in enumerate((w, w[::-1])) for i in range(n))
    # Under reversal an incoming ray becomes the same sector's outgoing ray.
    order = [((-i if reverse else i) - start) % n for i in range(n)]
    return [tuple(row[j] for j in order) for row in _cover(key)]


def _directed(ring, cells):
    n = len(ring)
    masks = [int(x, 16) if isinstance(x, str) else x for x in cells]
    if len(masks) != n or any(not 0 < m < (1 << BINS) for m in masks):
        raise ValueError("Invalid collar domains")
    # The worker reads each sector with its outgoing mask.
    ahead = tuple((ring[i], masks[(i+1) % n]) for i in range(n))
    back = tuple((ring[i][0] + ring[i][:0:-1], masks[i]) for i in reversed(range(n)))
    return sorted({t[i:] + t[:i] for t in (ahead, back) for i in range(n)})


def _table(path, links, rings, cells):
    directed = [_directed(r, c) for r, c in zip(rings, cells, strict=True)]
    index = {s: i for i, s in enumerate(links)}
    if list(links) != sorted(index):
        raise ValueError("Star labels must be distinct and sorted")
    with path.open("w", encoding="ascii", newline="\n") as out:
        print(len(links), sum(map(len, directed)), file=out)
        print(-1, BINS, file=out)
        # The generic reader requires one inventory row. Its costs are
        # replaced by the complete charge ledger before the search starts.
        print(4, 0, 0, 4, 0, 50, 4, 4, file=out)
        for w in links:
            deg = [int(len(w) == d) for d in (3, 4, 5)]
            charge = (360 - sum(DEGREES[k] for k in w) - 12*w.count("5")) // 30
            print(index[w[1:] + w[0]], index[w[-1] + w[:-1]], len(w),
                  *deg, *(w.count(k) for k in "3456"), charge, file=out)
        for i, group in enumerate(directed):
            for row in group:
                trapezoid = len(row) == 4 and row[0][0][0] != row[2][0][0]
                print(i, int(trapezoid), len(row),
                      *(x for s, m in row for x in (index[s], m)), 1, 1, file=out)
        for w in links:
            cover = _boxes(w)
            print(len(cover), file=out)
            for row in cover:
                print(*row, file=out)


def write_inputs(folder, links, rings, cells):
    """Create the worker's complete table and pins from the generated menu."""
    folder = Path(folder)
    folder.mkdir(parents=True, exist_ok=True)
    _table(folder / "table", links, rings, cells)
    _pins(folder / "pins", links)
