"""Reduced bases with B or H on a single icosahedral mirror net."""

import sys, json
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from ico import *
from census import CoreTopology, OUT, wheels, bevels, fuse, dump_maps, summary
from parquet_sixty_q27_contract_maps import canonical


def rotation():
    # Barycentric subdivision of the icosahedron.
    F = nx.Graph()
    for e, pair in enumerate(ed):
        for i in pair:
            F.add_edge(i, 12 + e)
    for j, (t, edges) in enumerate(flags):
        for i in t:
            F.add_edge(i, 42 + j)
        for e in edges:
            F.add_edge(12 + e, 42 + j)
    ok, L = nx.check_planarity(F)
    assert ok and len(L) == 62 and F.number_of_edges() == 180
    return L.get_data()


rot = rotation()


def code(h, x, q):
    taken = [[] for u in range(62)]

    def join(i, j):
        taken[i].append(j)
        taken[j].append(i)

    for e, (i, j) in enumerate(ed):
        assert (h[i] in (j, 12)) == (h[j] in (i, 12))
        if h[i] in (j, 12):
            join(i, e + 12)
            join(j, e + 12)
    for j, (t, edges) in enumerate(flags):
        for i, on in zip(t, q[j]):
            if on:
                join(i, 42 + j)
        for e in edges:
            if (x >> e) & 1:
                join(12 + e, 42 + j)
    if not any(len(t) >= 5 for t in taken[42:]):
        return
    if sum(len(t) >= 3 for t in taken) < 4:
        return
    jump = {}
    labels = {}
    following = {}
    for i, t in enumerate(taken):
        if not t:
            continue
        N = rot[i]
        t.sort(key=N.index)
        if len(t) == 2:
            assert abs(N.index(t[0]) - N.index(t[1])) * 2 == len(N)
            a, b = t
            jump[a, i] = b
            jump[b, i] = a
            continue
        assert len(t) > 2
        for u, a in enumerate(t):
            gap = (N.index(a) - N.index(t[u - 1])) % len(N)
            assert len(N) % gap == 0 and len(N) // gap in (3, 4, 5, 6)
            labels[i, a] = len(N) // gap
            following[i, a] = i, t[(u + 1) % len(t)]
    ids = {d: k for k, d in enumerate(labels)}

    def other(i, a):
        j, b = i, a
        while (j, b) in jump:
            j, b = b, jump[j, b]
        assert i != b
        return ids[b, j]

    c = canonical(
        list(labels.values()), [ids[d] for d in following.values()], [other(*d) for d in labels]
    )
    t = CoreTopology(c)
    assert len(t.faces) + len(t.stars) == 2 + len(c) // 2
    assert all(3 <= len(s) <= 5 for s in t.stars)
    return c


def run(dest):
    dest.mkdir(exist_ok=True, parents=True)
    stats = Counter()
    masks = {}
    for h in hubs():
        if not order(h):
            continue
        stats["hub orbits"] += 1
        for fixed, free, q in choices(h):
            stats["possible hub orbits"] += 1
            for vals in product(*[(0, a) for a in free]):
                x = fixed + sum(vals)
                stats["masks"] += 1
                c = code(h, x, q)
                if c is None:
                    continue
                stats["masks with B or H"] += 1
                masks.setdefault(c, (h, x))
    stats["maps"] = len(masks)
    reduced = {}
    for c, m in masks.items():
        if fuse(c) == c and not wheels.wheels(CoreTopology(c)) and bevels.suppress(c) == c:
            reduced[c] = m
    stats["reduced"] = len(reduced)
    dump_maps(dest / "reduced.json.gz", reduced)
    (dest / "masks.json").write_text(json.dumps([reduced[c] for c in sorted(reduced)]) + "\n")
    summary(dest / "net.json", stats)


if __name__ == "__main__":
    run(Path(sys.argv[1]) if len(sys.argv) > 1 else OUT / "mirrors")
