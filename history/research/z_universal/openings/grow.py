"""The local compatibility problem for the inverse equality construction."""

from collections import defaultdict


def relations(faces, options):
    # Edge states must agree. At most one corner of a unit triangle can
    # become a short base. Its three vertices are pairwise adjacent.
    edges = {tuple(sorted((v, vs[i - 1]))) for vs, _ in faces for i, v in enumerate(vs)}
    compatible = defaultdict(dict)
    for v, u in sorted(edges):
        if not options[v] or not options[u]:
            continue
        row = [0] * len(options[v])
        col = [0] * len(options[u])
        for i, x in enumerate(options[v]):
            for j, y in enumerate(options[u]):
                if x.marks.get(u) != y.marks.get(v):
                    continue
                if set(x.tips).intersection(y.tips):
                    continue
                row[i] |= 1 << j
                col[j] |= 1 << i
        if any(mask != (1 << len(col)) - 1 for mask in row):
            compatible[v][u] = row
            compatible[u][v] = col
    return compatible


def compatible_maps(faces, options):
    adj = relations(faces, options)
    initial = {v: (1 << len(opts)) - 1 for v, opts in options.items()}
    if not all(initial.values()):
        return
    # Cache unions of neighbor masks for each encountered subdomain.
    cache = defaultdict(dict)

    def visit(left, queue):
        while queue:
            v = queue.pop()
            mask = left[v]
            if mask not in cache[v]:
                checks = []
                for u, table in adj[v].items():
                    permitted = 0
                    for i, bits in enumerate(table):
                        if (1 << i) & mask:
                            permitted |= bits
                    checks.append((u, permitted))
                cache[v][mask] = checks
            for u, permitted in cache[v][mask]:
                new = left[u] & permitted
                if not new:
                    return
                if new != left[u]:
                    left[u] = new
                    queue.append(u)
        k = best = None
        for v, x in left.items():
            if x & (x - 1):
                rank = (x.bit_count(), -len(adj[v]))
                if k is None or rank < best:
                    k, best = v, rank
        if k is None:
            yield {v: options[v][x.bit_length() - 1] for v, x in left.items()}
            return
        x = left[k]
        while x:
            child = left.copy()
            child[k] = x & -x
            x ^= child[k]
            yield from visit(child, [k])

    yield from visit(initial, list(initial))


def describe(row):
    tips = tuple((i, v) for v, s in row.items() for i in s.tips)
    strips = tuple(r[0] for v, s in row.items() for u, r in s.marks.items() if v < u)
    return tips, strips


def expand(faces, row, strips):
    # At v the second copy is v+offset. An incident side chooses its
    # starting and ending copies from the two endpoint states.
    offset = max(row) + 1
    out = []
    oriented = {}
    for i, (v, w) in enumerate(faces):
        vs, ws = [], []
        for j, x in enumerate(v):
            a, b = row[x].slots[i]
            vs.append(x + offset * a)
            if a != b:
                assert len(v) == 3 and w[j] == 3
                vs.append(x + offset * b)
                ws.extend((6, 6))
            else:
                ws.append(w[j])
            y = v[(j + 1) % len(v)]
            oriented[x, y] = (vs[-1], y + offset * row[y].slots[i][0])
        out.append((vs, ws))
    for x, y, k in strips:
        a, b = oriented[x, y]
        c, d = oriented[y, x]
        assert abs(a - d) == abs(b - c) == offset
        out.append(([b, a, d, c], [3, 3, 6, 6] if k == "Z" else [4] * 4))
    return out
