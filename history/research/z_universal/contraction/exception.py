"""One uncovered vertex. Filter its incident edges by the adjacent covered stars."""

from collections import defaultdict
from pentagon import P, real, sign, domain, full, meet, locate, intersect, image
import pentagon as lib
from flint import arb


def ranges(base):
    arcs = sorted({d[i] for s, d in base for i in range(len(s)) if P not in (s[i], s[i - 1])})
    q = []
    for i, j in arcs:
        if not q or q[-1][1] < i:
            q.append([i, j])
        else:
            q[-1][1] = max(j, q[-1][1])
    return tuple(map(tuple, q))


def solve_five(dom):
    # In a spherical equilateral pentagon of side 60 the other end
    # of the two arcs adjoining a side is on the same side of its
    # great circle. Their scalar product equals the opposite diagonal.
    def box(t):
        i, j = t
        return real(lib.cuts[i // 2]).union(real(lib.cuts[(j + 1) // 2]))

    ds = [box(t) for t in dom]
    # Orthogonal coordinates along the common side. Square the
    # remaining equation rather than divide by a near-zero height.
    thirds = defaultdict(set)
    for i, x in enumerate(ds):
        for j, y in enumerate(ds):
            q = (arb(3) / 4 - 4 * x * x / 3) * (arb(3) / 4 - 4 * y * y / 3)
            h = (y + arb(1) / 4) / 2 + x * (arb(3) / 4 - y) * 2 / 3
            for k, z in enumerate(ds):
                a = z + arb(1) / 4 - h
                if not a < 0 and (a * a).overlaps(q):
                    thirds[i, j].add(k)
    for (i, j), ms in thirds.copy().items():
        for m in ms:
            for l in range(len(ds)):
                if i not in thirds[l, m]:
                    continue
                for k in thirds[j, l]:
                    if j in thirds[m, k] and l in thirds[k, i]:
                        yield tuple(dom[a] for a in (i, j, l, m, k))


def uncovered(w, base):
    dom = ranges(base)
    if len(w) == 3:
        vals = tuple((locate(lambda q: sign(domain(r)[0] - q)),) * 2 for r in full(w))
        if all(any(meet(d, u) for d in dom) for u in vals):
            yield w, vals
    if len(w) == 4:
        for v in full(w):
            l, h = lib.bounds[v] = domain(v)
            idx = lambda cut: locate(lambda q: sign(cut - q))
            # For these sectors all boundaries belong to the mesh.
            assert idx(l) % 2 == idx(h) % 2 == 0
            lib.limits[v] = (idx(l) + 1, idx(h) - 1)
        for d in dom:
            z = intersect(d, lib.limits[w])
            if z[0] > z[1]:
                continue
            values = (z, image(w, z), image(w, z, True), image(w[::-1], z))
            if all(any(meet(d, u) for d in dom) for u in values):
                yield w, values
    if len(w) == 5:
        for vals in solve_five(dom):
            yield w, vals
