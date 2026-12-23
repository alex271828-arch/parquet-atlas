"""Necessary local cap tests. Use the freshly derived alphabet of the active proof."""

from fractions import Fraction
from functools import lru_cache

from flint import arb, ctx

ctx.prec = 192
links = []
words = []
pi = arb.pi()
cos, sin2 = {}, {}


def set_links(menu):
    # Keep aliases imported by collars and remark intact in every process.
    ctx.prec = 192
    links[:] = [tuple(w) for w in menu]
    words[:] = [w for link in links for w in (link, link[::-1])]
    cos.clear()
    sin2.clear()
    for k in sorted({k for link in links for k in link}):
        cos[k] = (pi * (k - 2) / k).cos()
        sin2[k] = 1 - cos[k] * cos[k]
    cos[0] = arb(1)
    fans.cache_clear()
    angle_bounds.cache_clear()



@lru_cache(None)
def fans(supplied):
    """Complementary sectors in incoming-to-outgoing boundary order."""
    return sorted(
        {
            tuple(reversed((w + w)[i + len(supplied) : i + len(w)]))
            for w in words
            for i in range(len(w))
            if len(w) >= len(supplied)
            and tuple((w + w)[i : i + len(supplied)]) == supplied
        }
    )


def dot(a, b):
    return sum((x * y for x, y in zip(a, b)), arb(0))


def neg(a):
    return tuple(-t for t in a)


def minus(a, b):
    return tuple(x - y for x, y in zip(a, b))


@lru_cache(None)
def angle_bounds(fan):
    # Necessary spherical distances between endpoints of the cap path.
    angles = [Fraction(k - 2, k) for k in fan]
    total = sum(angles)
    lo = max(0, 2 * max(angles) - total)
    hi = min(1, total)
    return (
        (pi * hi.numerator / hi.denominator)
        .cos()
        .union((pi * lo.numerator / lo.denominator).cos())
    )


def allowed(supplied, g):
    return [
        f
        for f in fans(supplied)
        if (
            g.contains(1)
            if not f
            else g.overlaps(cos[f[0]]) if len(f) == 1 else g.overlaps(angle_bounds(f))
        )
    ]


def compatible(l, e, f, left, right):
    # Cap fan words are in boundary order, from the previous rim edge to the next.
    g, k = dot(l, e), dot(e, f)
    j = dot(l, f)
    B = j - g * k
    return any(cap_edge_fits(g, k, B, u, v) for u in left for v in right)


def cap_edge_fits(g, k, B, u, v):
    """Test a single common face, given end fan words and three dot products."""
    if not u or not v:
        return True  # A pinched rim is inconclusive here.
    s = u[-1]
    if s != v[0]:
        return False
    co = cos[s]
    U = None if len(u) > 2 else cos[u[0] if len(u) == 2 else 0] - co * g
    V = None if len(v) > 2 else cos[v[-1] if len(v) == 2 else 0] + co * k
    A, D = 1 - g * g, 1 - k * k
    if U is not None and A * sin2[s] - U * U < 0:
        return False
    if V is not None and D * sin2[s] - V * V < 0:
        return False
    if U is not None and V is not None:
        det = (A * D - B * B) * sin2[s] - D * U * U + 2 * B * U * V - A * V * V
        if not det.contains(0):
            return False
        if s == 3 and u == (5, 3) and v == (3, 5):
            t = (arb(5).sqrt() - 1) / 2
            gap = 2 - 2 * (B + g * k) + t * t + 2 * t * (g - k)
            if not gap.contains(0) and not gap.contains(1):
                return False
    return True


def tips(l, r, c1, c2):
    g = dot(l, r)
    den = 1 - g * g
    if not den > 0:
        return None
    a = (c1 - c2 * g) / den
    b = (c2 - c1 * g) / den
    disc = 1 - c1 * c1 - c2 * c2 - g * g + 2 * c1 * c2 * g
    if disc < 0:
        return []
    scale = disc.nonnegative_part().sqrt() / den
    perp = tuple(
        l[(i + 1) % 3] * r[(i + 2) % 3] - l[(i + 2) % 3] * r[(i + 1) % 3]
        for i in range(3)
    )
    mid = tuple(a * x + b * y for x, y in zip(l, r))
    return [tuple(x + t * y for x, y in zip(mid, perp)) for t in (scale, -scale)]


def raymatch(p, q):
    return all(x.overlaps(y) for x, y in zip(p, q))


def carry(edges, choices, i, size, prev):
    if i == len(choices):
        return True
    right = edges[i + 1]
    for word in choices[i]:
        if not word:
            return True
        if word[0] != size:
            continue
        if len(word) == 1:
            if not raymatch(prev, right):
                continue
            rays = [neg(edges[i])]
        elif len(word) == 2:
            if not dot(prev, right).overlaps(cos[word[1]]):
                continue
            rays = [prev]
        elif len(word) == 3:
            rays = tips(prev, right, cos[word[1]], cos[word[2]])
            if rays is None:
                return True
        else:
            return True
        for v in rays:
            next_ray = tuple(x - 2 * cos[word[-1]] * y for x, y in zip(v, right))
            if carry(edges, choices, i + 1, word[-1], next_ray):
                return True
    return False


def chain(edges, sectors):
    choices = [
        allowed(v, dot(neg(edges[i]), edges[i + 1])) for i, v in enumerate(sectors)
    ]
    if not all(choices):
        return False
    for i, wordlist in enumerate(choices[:-1]):
        if any(len(f) > 2 or not f for f in wordlist):
            continue
        ok = False
        l, r = neg(edges[i]), edges[i + 1]
        for f in wordlist:
            rays = [l] if len(f) == 1 else tips(l, r, cos[f[0]], cos[f[1]])
            if rays is None:
                ok = True
                break
            for v in rays:
                transferred = tuple(x - 2 * cos[f[-1]] * y for x, y in zip(v, r))
                if carry(edges, choices, i + 1, f[-1], transferred):
                    ok = True
                    break
            if ok:
                break
        if not ok:
            return False
    return True


def det(a, b, c):
    return sum(
        a[i] * (b[(i + 1) % 3] * c[(i + 2) % 3] - b[(i + 2) % 3] * c[(i + 1) % 3])
        for i in range(3)
    )


def link_crosses(a, b, c, d):
    # The alternating minors give the unique signed dependence among
    # four generic rays. Equal positive combinations of disjoint pairs
    # certify an interior crossing of the corresponding minor arcs.
    minor = (det(b, c, d), -det(a, c, d), det(a, b, d), -det(a, b, c))
    for signs in ((1, 1, -1, -1), (-1, 1, 1, -1)):
        signed = [v * s for v, s in zip(minor, signs)]
        if all(v > 0 for v in signed) or all(v < 0 for v in signed):
            return True
    return False


def transfer(v, e, k):
    return tuple(x - 2 * cos[k] * y for x, y in zip(v, e))


def cap_possible(edges, sectors):
    """Join the discrete cap spoke options at successive triangle apices."""
    n = len(sectors)
    edges = edges[:-1]
    fans = [
        allowed(s, dot(neg(edges[i]), edges[(i + 1) % n]))
        for i, s in enumerate(sectors)
    ]
    if not all(fans):
        return False
    anchors = []
    for i, choices in enumerate(fans):
        if not all(1 <= len(f) <= 2 for f in choices):
            continue
        l, r = neg(edges[i]), edges[(i + 1) % n]
        states = []
        for f in choices:
            if len(f) == 1:
                states.append((f, r, l))
            else:
                rays = tips(l, r, cos[f[0]], cos[f[-1]])
                if rays is None:
                    break
                states.extend((f, v, v) for v in rays)
        else:
            if not states:
                return False
            anchors.append((i, states))
    if not anchors:
        return True

    def agrees(i, src, j, dst):
        def visit(h, face, v):
            if h == j:
                return face == dst[0][0] and raymatch(v, dst[1])
            r = edges[(h + 1) % n]
            for f in fans[h]:
                if not f:
                    return True
                if f[0] != face:
                    continue
                if len(f) == 1:
                    if not raymatch(v, r):
                        continue
                    rays = [neg(edges[h])]
                elif len(f) == 2:
                    if not dot(v, r).overlaps(cos[f[-1]]):
                        continue
                    rays = [v]
                elif len(f) == 3:
                    rays = tips(v, r, cos[f[1]], cos[f[2]])
                    if rays is None:
                        return True
                elif (h + 1) % n == j:
                    if f[-1] != dst[0][0]:
                        continue
                    other = transfer(dst[1], neg(r), f[-1])
                    if dot(v, other).overlaps(angle_bounds(f[1:-1])):
                        return True
                    continue
                else:
                    return True
                for w in rays:
                    if visit((h + 1) % n, f[-1], transfer(w, r, f[-1])):
                        return True
            return False

        return visit(
            (i + 1) % n, src[0][-1], transfer(src[2], edges[(i + 1) % n], src[0][-1])
        )

    # Reachability through consecutive anchor states, ending at the same state.
    layers = []
    for k, (i, opts) in enumerate(anchors):
        j, nextopts = anchors[(k + 1) % len(anchors)]
        layer = [
            {y for y, dst in enumerate(nextopts) if agrees(i, src, j, dst)}
            for src in opts
        ]
        if not any(layer):
            return False
        layers.append(layer)
    return cycle_closes(layers)


def cycle_closes(layers):
    """One state per vertex, compatible across every cyclic transition."""
    for start in range(len(layers[0])):
        reachable = {start}
        for layer in layers:
            reachable = {y for x in reachable for y in layer[x]}
            if not reachable:
                break
        if start in reachable:
            return True
    return False


def add(a, b):
    return tuple(x + y for x, y in zip(a, b))


def mul(t, v):
    return tuple(t * x for x in v)


def cross(a, b):
    return tuple(
        a[(i + 1) % 3] * b[(i + 2) % 3] - a[(i + 2) % 3] * b[(i + 1) % 3]
        for i in range(3)
    )


def polygon(origin, l, r, n):
    # l,r point to the two adjacent vertices of the regular face.
    points = [origin, add(origin, r)]
    last = r
    prev = neg(l)
    for _ in range(n - 2):
        curr = minus(mul(-2 * cos[n], last), prev)
        points.append(add(points[-1], curr))
        prev, last = last, curr
    return points


def layers(edges, sectors):
    n = len(sectors)
    rim = [(arb(0),) * 3]
    for e in edges[1:n]:
        rim.append(add(rim[-1], e))
    opts = [allowed(s, dot(neg(edges[i]), edges[i + 1])) for i, s in enumerate(sectors)]

    def advance(i, fs, spokes):
        if i == n:
            if fs[-1][-1] == fs[0][0] and raymatch(
                transfer(spokes[-1][-2], edges[n], fs[-1][-1]), spokes[0][1]
            ):
                yield fs, spokes, rim
            return
        ray = transfer(spokes[-1][-2], edges[i], fs[-1][-1])
        right = edges[i + 1]
        for f in opts[i]:
            if not f:
                raise ArithmeticError("empty sector")
            if f[0] != fs[-1][-1]:
                continue
            if len(f) == 1:
                if raymatch(ray, right):
                    yield from advance(
                        i + 1, fs + [f], spokes + [[neg(edges[i]), right]]
                    )
            elif len(f) == 2:
                if dot(ray, right).overlaps(cos[f[1]]):
                    yield from advance(
                        i + 1, fs + [f], spokes + [[neg(edges[i]), ray, right]]
                    )
            elif len(f) == 3:
                vs = tips(ray, right, cos[f[1]], cos[f[2]])
                if vs is None:
                    raise ArithmeticError("singular sector")
                for v in vs:
                    yield from advance(
                        i + 1, fs + [f], spokes + [[neg(edges[i]), ray, v, right]]
                    )
            else:
                raise ArithmeticError("flexible sector")

    l, r = neg(edges[0]), edges[1]
    for f in opts[0]:
        if len(f) == 1:
            yield from advance(1, [f], [[l, r]])
        elif len(f) == 2:
            vs = tips(l, r, cos[f[0]], cos[f[-1]])
            if vs is None:
                raise ArithmeticError("singular anchor")
            for v in vs:
                yield from advance(1, [f], [[l, v, r]])
        else:
            raise ArithmeticError("no discrete anchor")


def faces(fs, spokes, rim):
    polys = []
    for w, rays, p in zip(fs, spokes, rim):
        # The preceding cap polygon has already been constructed at the
        # previous vertex; build the middle polygons and the outgoing one.
        for j in range(1, len(w)):
            polys.append(polygon(p, rays[j], rays[j + 1], w[j]))
    return polys


def pierce(p, q, face):
    normal = cross(minus(face[1], face[0]), minus(face[-1], face[0]))
    a, b = dot(normal, minus(p, face[0])), dot(normal, minus(q, face[0]))
    if not (a > 0 and b < 0 or a < 0 and b > 0):
        return False
    t = a / (a - b)
    hit = add(p, mul(t, minus(q, p)))
    for v, w in zip(face, face[1:] + face[:1]):
        if not dot(normal, cross(minus(w, v), minus(hit, v))) > 0:
            return False
    return True


def intersects(faces):
    for i, face in enumerate(faces):
        for j, other in enumerate(faces):
            if j != i and any(
                pierce(p, q, face) for p, q in zip(other, other[1:] + other[:1])
            ):
                return True
    return False


def outer_test(fs, sp, rim):
    n = len(fs)
    if min(map(len, fs)) < 2:
        raise ArithmeticError("single first sector")
    polygons = faces(fs, sp, rim)
    verts = list(rim)
    nxt = {}
    for i, rays in enumerate(sp):
        for j, ray in enumerate(rays[1:-1], 1):
            nxt[i, j] = len(verts)
            verts.append(add(rim[i], ray))
    parent = list(range(len(verts)))

    def find(i):
        while parent[i] != i:
            i = parent[i]
        return i

    def join(i, j):
        parent[find(i)] = find(j)

    cycles = []
    for i, w in enumerate(fs):
        k = (i + 1) % n
        for j in range(1, len(w) - 1):
            if w[j] != 3:
                raise ArithmeticError("unhandled interior face")
            cycles.append([i, nxt[i, j + 1], nxt[i, j]])
        a, b = nxt[i, len(w) - 1], nxt[k, 1]
        if w[-1] == 3:
            join(a, b)
            cycle = [i, k, a]
        else:
            cycle = [i, k, b]
            poly = polygons[len(cycles)]
            for pos in poly[3:-1]:
                cycle.append(len(verts))
                parent.append(len(verts))
                verts.append(pos)
            cycle.append(a)
        cycles.append(cycle)
    cycles = [[find(v) for v in f] for f in cycles]
    # Enclosures must be consistent with every incidence used.
    for f, poly in zip(cycles, polygons):
        if len(f) != len(poly) or any(
            not raymatch(verts[v], pt) for v, pt in zip(f, poly)
        ):
            raise ArithmeticError("inconsistent vertex enclosure")
    nodes = sorted(set(v for f in cycles for v in f))
    if any(
        raymatch(verts[v], verts[w]) for i, v in enumerate(nodes) for w in nodes[:i]
    ):
        raise ArithmeticError("possible additional identification")
    # Extract exposed edges by incidence, with a connected known fan at each corner.
    directed = {}
    for idx, f in enumerate(cycles):
        for u, v in zip(f, f[1:] + f[:1]):
            if (u, v) in directed:
                raise ArithmeticError("inconsistent face orientations")
            directed[u, v] = idx
    free = {
        (u, v) for u, v in directed if (v, u) not in directed and (u >= n or v >= n)
    }
    successors = dict(free)
    if len(successors) != len(free) or not free:
        raise ArithmeticError("nonsimple boundary")
    walk = [min(successors)]
    while successors[walk[-1]] != walk[0]:
        v = successors[walk[-1]]
        if v in walk:
            raise ArithmeticError("repeating boundary")
        walk.append(v)
    if len(walk) != len(free):
        raise ArithmeticError("additional boundary component")
    sectors = []
    edges = []
    for i, v in enumerate(walk):
        u, t = walk[i - 1], walk[(i + 1) % len(walk)]
        edges.append(minus(verts[v], verts[u]))
        known = []
        while True:
            f = cycles[directed[u, v]]
            known.append(len(f))
            u = f[(f.index(v) + 1) % len(f)]
            if u == t:
                break
            if len(known) > len(cycles):
                raise ArithmeticError("nonclosing fan")
        sectors.append(tuple(known))
    return cap_possible(edges + edges[:1], sectors)


def deep_cap_possible(edges, sectors):
    if not cap_possible(edges, sectors):
        return False
    # Start at a known triangle apex (three supplied faces, at most two remaining).
    anchor = next((i for i, w in enumerate(sectors) if len(w) == 3), None)
    if anchor is None:
        return True
    edges = edges[anchor:-1] + edges[:anchor] + [edges[anchor]]
    sectors = sectors[anchor:] + sectors[:anchor]
    for fs, spokes, rim in layers(edges, sectors):
        if not intersects(faces(fs, spokes, rim)) and outer_test(fs, spokes, rim):
            return True
    return False
