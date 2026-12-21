"""Second round of erasures on ordinary tilings and recovery of the marked tilings."""

from itertools import combinations

from algebra import Host, act, bit_indices
from fixed import actions, group_on_sites
from tiles import rings


def mask(values):
    return sum(1 << i for i in values)


def packet(h, darts):
    return mask(h.id[d] for d in darts)


def erasures(h):
    """Apply all tests to the tiling left by the first round in §5.2. Each result is one site."""
    k, n, o = h.k, h.n, h.o
    chambers = list(rings([n[d] for d in o]))
    owner = {d: i for i, c in enumerate(chambers) for d in c}

    def shape(c):
        """Least word allowing a cyclic shift or reflection."""
        w = tuple(k[d] for d in c)
        return min(t[i:] + t[:i] for t in (w, w[::-1]) for i in range(len(t)))

    words = list(map(shape, chambers))
    w = {d: words[i] for d, i in owner.items()}

    def faces(s, word):
        return all(w[d] == word for d in s)

    for s in h.stars:
        a = len(s)
        if a not in (3, 5) or not faces(s, (a, 6, 6)) or any(k[d] != a for d in s):
            continue
        adjacent = [w[o[n[o[d]]]] for d in s]
        if all(6 not in t and t.count(3) < a for t in adjacent):
            yield "cap" + str(a), packet(h, s)

    # Square regions and pairs of pentagons are marked before testing neighbours.
    protected = {
        i
        for i, s in enumerate(h.stars)
        if k[s[0]] == 4 and all(w[d] in ((4, 6, 6), (3, 4, 3, 4)) for d in s)
    }
    squares, axes, pairs = set(), [], []
    for i in protected:
        s = h.stars[i]
        if faces(s, (4, 6, 6)):
            cells = {owner[d] for d in s}
            squares.update(cells)
            axes.append((cells, [s[::2], s[1::2]]))
    for s in h.stars:
        if len(s) != 4 or any(k[d] != 4 for d in s):
            continue
        if faces(s, (4, 6, 8)):
            yield "bevel8", packet(h, [d for d in s if k[o[d]] == 6])
        if faces(s, (3, 3, 4, 6)):
            rays = [d for d in s if k[o[d]] == k[n[o[d]]] == 6]
            if len(rays) == 2:
                assert h.turn(rays[0], 360) == rays[1]
                pairs.append(rays)

    for d, t in enumerate(o):
        if not (d < t and k[d] == k[t] == k[n[d]] == k[n[t]] == 6):
            continue
        cells = {owner[d], owner[t]}
        if w[d] == (4, 6, 6) == w[t] and not any(
            h.node[x] in protected for c in cells for x in chambers[c] if k[x] == 4
        ):
            yield "open4", packet(h, [d])
        if w[d] == (3, 6, 6) == w[t]:
            squares.update(cells)
            axes.append((cells, [[d]]))
    squares.update(i for i, t in enumerate(words) if t == (3,) * 4)
    for cells, diagonals in axes:
        if any(owner[o[d]] not in squares for i in cells for d in chambers[i]):
            for diagonal in diagonals:
                yield "axis", packet(h, diagonal)

    pent = {i for i, t in enumerate(words) if t == (3,) * 5}
    blocks = [{owner[t] for d in p for t in [d, o[d]]} for p in pairs]
    for block in blocks:
        assert len(block) == 4 and not pent.intersection(block)
        pent.update(block)
    for p, block in zip(pairs, blocks):
        if not any(owner[o[d]] in pent - block for i in block for d in chambers[i]):
            yield "pair", packet(h, p)


def corners(h, base, bits, raw):
    """Identify each site by the 120-degree sectors it bisects."""
    marks = {}
    for i, d in enumerate(h.live(base)):
        if raw[i][0] == 3 and (e := h.turn(d, -120)) is not None:
            marks[i] = h.id[e]
    return [frozenset(i for i, j in marks.items() if m >> j & 1) for m in bits]


def replay(h, b, common, base, packets):
    """Recover the old marked core in the common placement."""
    source = h.contract(b["constant"], False)
    target = common.contract(base, False)
    assert len(source) == len(target)
    x = corners(h, b["constant"], b["bits"], source)
    y = corners(common, base, packets, target)
    assert all(len(a) == 2 for a in x + y)
    assert any([frozenset(p[i] for i in a) for a in x] == y for p, _ in actions(source, target))


def paths(h, darts, c, sites):
    """Lift the erased edges of c to paths in the maximal fan h."""
    fine = [h.path(darts[d], darts[e]) for d, e in enumerate(c.o) if d < e]
    return [sum(fine[i] for i in bit_indices(m)) for _, m in sites]


def placement(key, h, item):
    i, code, op, banks, place, cuts = item
    original, old = h.lift(code, place, op, banks)
    # Number the sites in the drawing, as in the Atlas. The canonical
    # numbering of a first-stage tiling may change under reflection.
    drawn = Host(h.contract(original, False))
    ordered = list(erasures(drawn))
    added = paths(h, list(h.live(original)), drawn, ordered)
    assert set(added) == set(paths(h, place[2:], Host(code), cuts))
    base = original ^ sum(added)
    bits = added + old
    assert not any(x & y for x, y in combinations([base] + bits, 2))
    assert base + sum(added) == original
    tags = [t for t, _ in ordered] + ["bevel" if banks else "open"] * len(old)
    raw = h.contract(base, False)
    p, _ = next(actions(raw, key))
    marks = [frozenset(p[i] for i in a) for a in corners(h, base, bits, raw)]
    assert len(set(marks)) == len(marks)
    for a, t in zip(marks, tags):
        assert len(a) == (int(t[-1]) if t.startswith("cap") else 2)
    b = {
        "core": i,
        "host": f"G{place[0]:03}",
        "constant": original,
        "bits": old,
        "group": group_on_sites(code, op, banks),
    }
    return b, marks, tags, base, bits


def draw(key, items, hosts, stats):
    """Check every choice of additional sites, before imposing any lengths."""
    if len(items) == 1 and not items[0][-1]:
        i, code, op, banks, place, cuts = items[0]
        name = f"G{place[0]:03}"
        base, bits = hosts[name].lift(code, place, op, banks)
        tags = ["bevel" if banks else "open"] * len(bits)
        return (
            name,
            base,
            bits,
            tags,
            group_on_sites(code, op, banks),
            0,
            {i: (0, list(range(len(bits))))},
        )
    routes = [placement(key, hosts[f"G{r[4][0]:03}"], r) for r in items]
    b0, sites, tags, base, bits = max(routes, key=lambda r: len(r[1]))
    common = hosts[b0["host"]]
    n = len(bits) - len(b0["bits"])
    group = {tuple(sites.index(frozenset(p[i] for i in a)) for a in sites) for p, _ in actions(key)}
    assert all([tags[i] for i in g] == tags for g in group)
    # Every additional setting must recover one first-stage tiling.
    # A position records its new sites and embeds its old sites.
    origin, positions = {}, {}
    for b, addr, kinds, _, _ in routes:
        k = len(addr) - len(b["bits"])
        loc = [sites.index(a) for a in addr]
        assert [tags[i] for i in loc] == kinds
        assert sorted(loc[k:]) == list(range(n, len(bits)))
        s = mask(loc[:k])
        assert s not in origin
        # At this tiling the new sites s are compulsory, and loc[k:] gives
        # the indices of the first-stage sites in the common placement.
        positions[b["core"]] = s, loc[k:]
        stabilizer = {tuple(loc[k:].index(g[i]) for i in loc[k:]) for g in group if act(s, g) == s}
        assert stabilizer == set(map(tuple, b["group"]))
        for g in group:
            v = act(s, g)
            if v in origin:
                assert origin[v] == b["core"]
                continue
            origin[v] = b["core"]
            restored = base | sum(bits[i] for i in bit_indices(v))
            replay(hosts[b["host"]], b, common, restored, [bits[g[i]] for i in loc[k:]])
            # Erasing the restored map again must remove exactly these paths.
            c = Host(common.contract(restored, False))
            cuts = list(erasures(c))
            erased = paths(common, list(common.live(restored)), c, cuts)
            assert sorted(zip([t for t, _ in cuts], erased)) == sorted(
                (tags[i], bits[i]) for i in bit_indices(v)
            )
    assert len(origin) == 1 << n
    stats["with added sites"] += 1
    stats["restored settings"] += len(origin)
    return b0["host"], base, bits, tags, sorted(group), n, positions
