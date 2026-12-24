"""Two necessary conditions on polygon belts.

The signed phase test requires a closed walk of compatible hinge angles
around each face. The folded belt test encloses side panels and their
corner faces, then imposes the remaining chords and exterior Gram minors.
"""

from collections import defaultdict, deque
from functools import lru_cache
from itertools import combinations

from flint import arb, arb_mat, ctx

from . import folds as iv
from .panels import oriented, polygon
from .stars import model


def check_belts(faces, stars):
    """Require simultaneous closed walks with consistent signed and unsigned domains."""
    quadrant_bins, node_limit = 6, 16
    edges, belts = constraints(faces, stars)
    incident = [[] for edge in edges]
    for fi, (variables, words) in enumerate(belts):
        for e in variables:
            incident[e].append(fi)
    network = StarNetwork(stars, edges, belts, quadrant_bins)
    full = (1 << (4 * quadrant_bins)) - 1
    nodes = 0
    trace = []

    def review(domains, queue):
        queued = set(queue)
        while queue:
            fi = queue.popleft()
            queued.remove(fi)
            variables, words = belts[fi]
            surviving = supported(words, quadrant_bins, tuple(domains[e] for e in variables))
            if not all(surviving):
                trace.append(dict(face=fi, domains=[domains[e] for e in variables]))
                return True
            for e, mask in zip(variables, surviving):
                if mask == domains[e]:
                    continue
                domains[e] = mask
                for other in incident[e]:
                    if other != fi and other not in queued:
                        queue.append(other)
                        queued.add(other)
        return False

    def search(domains, dots, active):
        nonlocal nodes
        if nodes >= node_limit:
            return False
        nodes += 1
        while True:
            if review(domains, deque(active)):
                return True
            before = dots.copy()
            changes = network.narrow(domains, dots)
            if not all(dots) or not all(domains):
                trace.append(
                    dict(
                        unsigned_empty=[i for i, d in enumerate(dots) if not d],
                        signed_empty=[edges[i] for i, d in enumerate(domains) if not d],
                    )
                )
                return True
            if not changes and dots == before:
                break
            active = sorted({fi for e in changes for fi in incident[e]})
        split = [(mask.bit_count(), e) for e, mask in enumerate(domains) if mask.bit_count() > 1]
        if not split:
            return False
        _, e = min(split)
        mask = domains[e]
        # A dyadic split of the finite domain covers both positive and negative
        # folds, including bins on quadrant and reflection boundaries.
        first = mask
        for _ in range(mask.bit_count() // 2):
            first &= first - 1
        trace.append(dict(edge=edges[e], domain=mask, first=first))
        for half in (first, mask ^ first):
            branch = domains.copy()
            branch[e] = half
            if not search(branch, dots.copy(), incident[e]):
                return False
        return True

    excluded = search([full] * len(edges), network.domains.copy(), range(len(belts)))
    return dict(
        excluded=excluded,
        reason="no_shared_signed_belt_phases" if excluded else "open_fold_domains",
        quadrant_bins=quadrant_bins,
        unsigned_bins=COVER.bins,
        nodes=nodes,
        node_limit=node_limit,
        **({"trace": trace} if excluded else {}),
    )


def check_folded(faces):
    """Test every component of a complete cover, including boundary angles."""
    with ctx.workprec(120):
        known = defaultdict(dict)
        for face in faces:
            n = len(face)
            for i, j in combinations(range(n), 2):
                u, v = face[i], face[j]
                known[u][v] = known[v][u] = (n, min(j - i, n + i - j))
        tested = limited = 0
        for center, key, labels in patterns(faces):
            cells = distances(key)
            if cells is None:
                limited += 1
                continue
            tested += 1
            local = {v: i for i, v in enumerate(labels)}
            chords = []
            exterior = defaultdict(list)
            for i, v in enumerate(labels):
                for w, kind in known[v].items():
                    if w not in local:
                        exterior[w].append((i, kind))
                    elif i < local[w]:
                        chords.append(((i, local[w]), kind))
            if not any(consistent(d, chords, exterior.values()) for d in cells):
                return dict(
                    excluded=True,
                    reason="folded_polygon_belt_Gram",
                    center=center,
                    side_sizes=key[0],
                    corner_sizes=key[1],
                    components=len(cells),
                )
        return dict(excluded=False, reason="undecided", tested=tested, capped=limited)


# Signed fold phases around a face.
def constraints(faces, stars):
    edge_ids, belts = {}, []
    for face in faces:
        variables, words = [], []
        for i, v in enumerate(face):
            prev = face[i - 1]
            edge = tuple(sorted((v, prev)))
            variables.append(edge_ids.setdefault(edge, len(edge_ids)))
            rays, sizes = stars[v]
            j = rays.index(prev)
            # The direct prev -> next sector is the base face. Traverse the
            # other sectors backwards to meet the outgoing edge last.
            if sizes[j] != len(face) or rays[(j + 1) % len(rays)] != face[(i + 1) % len(face)]:
                raise ValueError("invalid face sector")
            words.append((len(face), *(sizes[(j - k) % len(rays)] for k in range(1, len(rays)))))
        belts.append((tuple(variables), tuple(words)))
    return list(edge_ids), belts


@lru_cache(maxsize=65536)
def advance(word, m, mask):
    table = transitions(word, m)
    out = 0
    while mask:
        digit = mask & -mask
        out |= table[digit.bit_length() - 1]
        mask ^= digit
    return out


@lru_cache(maxsize=32768)
def supported(words, m, domains):
    """Union every closed walk on a cycle of per-corner transition relations."""
    n = len(words)
    order = min(range(n), key=lambda j: domains[j].bit_count())
    kept = [0] * n
    seeds = domains[order]
    while seeds:
        bit = seeds & -seeds
        seeds ^= bit
        visits = [bit]
        for j in range(n):
            i = (order + j) % n
            reachable = advance(words[i], m, visits[-1]) & domains[(i + 1) % n]
            if not reachable:
                break
            visits.append(reachable)
        if len(visits) != n + 1 or not visits[-1] & bit:
            continue
        back = bit
        for j in reversed(range(n)):
            i = (order + j) % n
            mask, pred = visits[j], 0
            rows = transitions(words[i], m)
            while mask:
                candidate = mask & -mask
                if rows[candidate.bit_length() - 1] & back:
                    pred |= candidate
                mask ^= candidate
            back = pred
            kept[i] |= pred
    return tuple(kept)


def overlaps(a, b):
    return a[0] <= b[1] and b[0] <= a[1]


def enclosing_rationals(low_num, low_den, high_num, high_den):
    return low_num * iv.S // low_den, -(-high_num * iv.S // high_den)


@lru_cache(maxsize=8)
def phase_bins(m):
    """Exactly enclose four rotations of the rational arc t=tan(phi/2), 0 <= t <= 1."""
    if not 1 <= m <= 128:
        raise ValueError("quadrant_bins must be between 1 and 128")
    bins = []
    for lo in range(m):
        hi = lo + 1
        dl, dh = m * m + lo * lo, m * m + hi * hi
        x = enclosing_rationals(m * m - hi * hi, dh, m * m - lo * lo, dl)
        z = enclosing_rationals(2 * m * lo, dl, 2 * m * hi, dh)
        for _ in range(4):
            bins.append((x, z))
            x, z = iv.neg(z), x
    return tuple(bins)


@lru_cache(maxsize=8192)
def transitions(word, m):
    """Each bit marks a possible outgoing folded edge-face state, enlarged by rounding."""
    bins = phase_bins(m)
    n, p, q = word[0], word[1], word[-1]
    interior, s = iv.trig(n)
    c = iv.neg(interior)
    cp, sp = iv.trig(p)
    cq, sq = iv.trig(q)
    targets = [(iv.mul(sq, y), iv.mul(sq, w)) for y, w in bins]
    if len(word) == 4:
        allowed_dot = iv.cosine(word[2])
    elif len(word) == 5:
        cr, sr = iv.trig(word[2])
        cs, ss = iv.trig(word[3])
        centre, radius = iv.mul(cr, cs), iv.mul(sr, ss)
        allowed_dot = (centre[0] - radius[1], centre[1] + radius[1])
    masks = []
    for x, z in bins:
        spx = iv.mul(sp, x)
        u = iv.neg(iv.add(iv.mul(spx, s), iv.mul(cp, c)))
        v = iv.sub(iv.mul(spx, c), iv.mul(cp, s))
        h = iv.mul(sp, z)
        mask = 0
        if len(word) == 3:
            if overlaps(u, cq):
                for j, (y, w) in enumerate(targets):
                    if overlaps(v, y) and overlaps(h, w):
                        mask |= 1 << j
        else:
            first = iv.mul(u, cq)
            for j, (y, w) in enumerate(targets):
                dot = iv.add(first, iv.add(iv.mul(v, y), iv.mul(h, w)))
                if overlaps(dot, allowed_dot):
                    mask |= 1 << j
        masks.append(mask)
    return tuple(masks)


# Transfer signed fold domains to unsigned flanking products and back.
COVER = iv.FoldCover(32)


@lru_cache(maxsize=512)
def ternary(word):
    """Four consecutive rays A,B,C,D, with prescribed AB, BC, CD scalar products."""
    a, b, c = (iv.cosine(k) for k in word)
    den = iv.sub(iv.ONE, iv.square(b))
    # A and D have determined planar projections onto (B,C) and two normal signs.
    # The middle rays enclose a regular polygon angle strictly between 0 and pi.
    if den[0] <= 0:
        return (COVER.full_mask,) * (COVER.bins * COVER.bins)
    cells = [(-iv.S + i * COVER.step, -iv.S + (i + 1) * COVER.step) for i in range(COVER.bins)]
    rows = []
    first = [iv.det3(a, b, x) for x in cells]
    last = [iv.det3(b, c, y) for y in cells]
    ac = iv.mul(a, c)
    for x, left in zip(cells, first):
        for y, right in zip(cells, last):
            if left[1] < 0 or right[1] < 0:
                rows.append(0)
                continue
            rad = iv.sqrt(iv.mul((max(0, left[0]), left[1]), (max(0, right[0]), right[1])))
            centre = iv.sub(iv.add(iv.mul(a, y), iv.mul(x, c)), iv.mul(b, iv.add(ac, iv.mul(x, y))))
            rows.append(
                COVER.cells(iv.div_positive(iv.add(centre, rad), den))
                | COVER.cells(iv.div_positive(iv.sub(centre, rad), den))
            )
    return tuple(rows)


@lru_cache(maxsize=256)
def hinge(p, q, m):
    """Map closed signed dihedral bins to unsigned flanking-ray dot bins."""
    cp, sp = iv.trig(p)
    cq, sq = iv.trig(q)
    a, b = iv.mul(cp, cq), iv.mul(sp, sq)
    return tuple(COVER.cells(iv.sub(a, iv.mul(b, x))) for x, z in phase_bins(m))


@lru_cache(maxsize=16384)
def restrict_two(rows, d1, d2):
    active1 = active2 = 0
    for i in iv.indices(d1):
        mask = rows[i] & d2
        if mask:
            active1 |= 1 << i
            active2 |= mask
    return active1, active2


@lru_cache(maxsize=8192)
def restrict_three(word, d1, d2, d3):
    rows = ternary(word)
    a = b = c = 0
    for i in iv.indices(d1):
        offset = i * COVER.bins
        for j in iv.indices(d2):
            mask = rows[offset + j] & d3
            if mask:
                a |= 1 << i
                b |= 1 << j
                c |= mask
    return a, b, c


class StarNetwork:
    def __init__(self, stars, edges, belts, bins):
        edges_to_vars, pairs, self.triples, pins = model(stars, edge_variables=True)
        self.domains = [COVER.full_mask] * (1 + max(edges_to_vars.values()))
        for var, n in pins:
            self.domains[var] &= COVER.cells(iv.cosine(n))
        self.pairs = [(i, j, COVER.embedded_relation(sizes)[0]) for i, j, sizes in pairs]
        face_sizes = [[] for edge in edges]
        for variables, words in belts:
            for e in variables:
                face_sizes[e].append(words[0][0])
        self.hinges = [
            (edges_to_vars[edge], hinge(*sorted(face_sizes[e]), bins))
            for e, edge in enumerate(edges)
        ]

    def narrow(self, signed, unsigned):
        """One sweep. All returned domains still cover every geometric solution."""
        updates = set()
        for e, (x, rows) in enumerate(self.hinges):
            a, b = restrict_two(rows, signed[e], unsigned[x])
            if a != signed[e]:
                signed[e] = a
                updates.add(e)
            unsigned[x] = b
        for x, y, rows in self.pairs:
            a, b = restrict_two(rows, unsigned[x], unsigned[y])
            unsigned[x] &= a
            unsigned[y] &= b
        for x, y, z, word in self.triples:
            a, b, c = restrict_three(word, unsigned[x], unsigned[y], unsigned[z])
            unsigned[x] &= a
            unsigned[y] &= b
            unsigned[z] &= c
        return updates


# Folded polygons around a central face with four-valent corners.
def patterns(faces):
    edges, stars = defaultdict(set), defaultdict(set)
    for i, f in enumerate(faces):
        for j, u in enumerate(f):
            edges[frozenset((u, f[j - 1]))].add(i)
            stars[u].add(i)
    for center, f in enumerate(faces):
        m = len(f)
        if any(len(stars[v]) != 4 for v in f):
            continue
        candidates = []
        for start in range(m):
            for step in (1, -1):
                base = [f[(start + step * k) % m] for k in range(m)]
                adjacent = [
                    edges[frozenset((u, base[(j + 1) % m]))] - {center} for j, u in enumerate(base)
                ]
                if any(len(x) != 1 for x in adjacent):
                    continue
                sides = [next(iter(x)) for x in adjacent]
                rest = [stars[u] - {center, sides[j - 1], sides[j]} for j, u in enumerate(base)]
                if any(len(x) != 1 for x in rest):
                    continue
                corners = [next(iter(x)) for x in rest]
                if len({center, *sides, *corners}) != 1 + 2 * m:
                    continue
                key = (
                    tuple(len(faces[k]) for k in sides),
                    tuple(len(faces[k]) for k in corners),
                )
                candidates.append((key, base, sides, corners))
        if not candidates:
            continue
        key, base, sides, corners = min(candidates)
        rim = [oriented(faces[k], base[j], base[(j + 1) % m])[2:] for j, k in enumerate(sides)]
        cap = [oriented(faces[k], base[j], rim[j - 1][0]) for j, k in enumerate(corners)]
        if any(row[-1] != rim[j][-1] for j, row in enumerate(cap)):
            continue
        labels = base + [v for row in rim for v in row] + [v for row in cap for v in row[2:-1]]
        if len(labels) == len(set(labels)):
            yield center, key, labels


def sqdist(p, q):
    delta = [x - y for x, y in zip(p, q)]
    return sum((v * v).nonnegative_part() for v in delta)


@lru_cache(128)
def chord(size, gap):
    if gap == 1:
        return arb(1)
    x, y = polygon(size)[gap]
    return x * x + y * y


@lru_cache(32768)
def panel(size, i, level, cell, m):
    """Fold a side polygon about the ith unit edge of the CCW planar base."""
    (a, b), (x, y) = polygon(m)[i], polygon(m)[(i + 1) % m]
    dx, dy = x - a, y - b
    angle = arb(2 * cell + 1, 1) * arb.pi() / (1 << level)
    c, s = angle.cos(), angle.sin()
    return tuple(
        (a + u * dx + v * dy * c, b + u * dy - v * dx * c, v * s) for u, v in polygon(size)[2:]
    )


@lru_cache(131072)
def corner(left, right, cap, i, level, l, r, m):
    a = panel(left, (i - 1) % m, level, l, m)[0]
    b = panel(right, i, level, r, m)[-1]
    return sqdist(a, b).overlaps(chord(cap, min(2, cap - 2)))


def cover(key, depth):
    sizes, caps = key
    m = len(sizes)
    pending = [(0, (0,) * m)]
    leaves = set()
    budget = 160000 if m == 3 else 20000
    while pending:
        level, cell = pending.pop()
        if level == depth:
            leaves.add(cell)
            if len(leaves) > 4096:
                return None
            continue
        following = level + 1
        # At the first split a global mirror intersects the retained half-circle.
        # Try all bits at every other split and prune only incompatible corners.
        parts = [(2 * cell[0] + b,) for b in ((0,) if level == 0 else (0, 1))]
        for j in range(1, m):
            options = []
            for partial in parts:
                for r in (2 * cell[j], 2 * cell[j] + 1):
                    budget -= 1
                    if budget < 0:
                        return None
                    if corner(sizes[j - 1], sizes[j], caps[j], j, following, partial[-1], r, m):
                        options.append(partial + (r,))
            parts = options
        for row in parts:
            if corner(sizes[-1], sizes[0], caps[0], 0, following, row[-1], row[0], m):
                pending.append((following, row))
    return leaves


def components(boxes, depth):
    while boxes:
        group = [boxes.pop()]
        for row in group:
            for j in range(len(row)):
                for direction in (-1, 1):
                    adjacent = row[:j] + ((row[j] + direction) % (1 << depth),) + row[j + 1 :]
                    if adjacent in boxes:
                        boxes.remove(adjacent)
                        group.append(adjacent)
        yield group


@lru_cache(128)
def distances(key):
    sizes, caps = key
    m = len(sizes)
    depth = 11 if m == 3 else 9 if m == 4 else 8
    boxes = cover(key, depth)
    if boxes is None:
        return None
    result = []
    for group in components(boxes, depth):
        pos = [(x, y, arb(0)) for x, y in polygon(m)]
        rim = []
        for i, n in enumerate(sizes):
            choices = iter(sorted({b[i] for b in group}))
            hull = [list(p) for p in panel(n, i, depth, next(choices), m)]
            for k in choices:
                for point, extra in zip(hull, panel(n, i, depth, k, m)):
                    for j in range(3):
                        point[j] = point[j].union(extra[j])
            rim.append(hull)
            pos.extend(hull)
        for i, n in enumerate(caps):
            a, b = rim[i - 1][0], rim[i][-1]
            cx, cy = polygon(n)[-1]
            for x, y in polygon(n)[2:-1]:
                v = y / cy
                u = x - v * cx
                pos.append(tuple(o + u * (p - o) + v * (q - o) for o, p, q in zip(pos[i], a, b)))
        result.append({(a, b): sqdist(pos[a], pos[b]) for a, b in combinations(range(len(pos)), 2)})
    return result


def consistent(patch, chords, exterior):
    if any(not patch[pair].overlaps(chord(*kind)) for pair, kind in chords):
        return False
    for anchors in exterior:
        for k in range(2, min(len(anchors), 4) + 1):
            for subset in combinations(anchors, k):
                g = arb_mat(k, k)
                for i, (v, r) in enumerate(subset):
                    g[i, i] = chord(*r)
                    for j, (w, s) in enumerate(subset[:i]):
                        d = patch[min(v, w), max(v, w)]
                        g[i, j] = g[j, i] = (g[i, i] + g[j, j] - d) / 2
                det = g.det()
                if det < 0 or (k == 4 and not det.contains(0)):
                    return False
    return True
