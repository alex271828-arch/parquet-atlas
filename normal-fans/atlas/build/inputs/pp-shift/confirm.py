"""Rebuild the changed families and check every slice, with no large PP expansion."""

from solve import *
from broader import extra
from time import monotonic

series = {c: (nn, j) for nn in range(3, 22) for j, c in standard(nn, True)}


def slice_on_sites(gen, m, k):
    # require precisely m among the first k bits
    scope = (1 << k) - 1
    valid = [u for u in gen if not u & scope & ~m]
    required = [0]
    for j in bit_indices(m):
        required = minimal(q | u for q in required for u in valid if u >> j & 1)
    return delete_redundant((q | u) >> k for q in required for u in valid)


def verify(key, items):
    routes = [lift(i, p, key) for i, p in items]
    maps = [p for p, r in actions(key)]
    s = {image(q, m) for i, b, w, n, t in routes for q in w for m in maps}
    i, base, ports, n, tags = max(routes, key=lambda t: len(t[2]))
    assert set(ports) == s, ("top", [(B[j]["core"], len(p)) for j, p in items])
    keys = list(ports)
    group = sorted({tuple(keys.index(image(q, m)) for q in keys) for m in maps})
    assert all(set(perm[:n]) == set(range(n)) for perm in group)
    assert all([tags[t] for t in g] == tags for g in group)
    assert all(w & base == 0 for w in ports.values())
    assert union(ports.values()) == sum(ports.values())
    expected = {}
    total = 0
    paths = {}
    for j, f, w, k, t in routes:
        pos = [keys.index(q) for q in w]
        assert set(pos[k:]) == set(range(n, len(keys)))
        sub = mask(pos[:k])
        for perm in group:
            sel = act(sub, perm)
            ref = sorted(
                act(x, [perm[loc] - n for loc in pos[k:]]) for x in B[j]["gen"]
            )
            assert expected.setdefault(sel, ref) == ref
            assert paths.setdefault(sel, j) == j
        total += int(T[j]["types"])
    h = M[B[i]["host"]]
    bits = list(ports.values())
    args = equations(h, base, bits)
    gen = sorted(family(*args))
    assert all(sorted(act(m, g) for m in gen) == gen for g in group)
    assert accepts(gen, (1 << len(bits)) - 1)
    assert all(not accepts(set(gen) - {v}, v) for v in gen)
    excluded = []
    if key in series and 0 in gen:
        gen.remove(0)
        excluded.append(series[key])
    for v in range(1 << n):
        projected = sorted(slice_on_sites(gen, v, n))
        assert projected == expected.get(v, []), (
            "slice",
            B[i]["core"],
            tags[:n],
            v,
            projected[:6],
            expected.get(v, [])[:6],
            len(items),
        )
        if projected:
            j = paths[v]
            orig = B[j]
            walls = base | union(bits[t] for t in bit_indices(v))
            assert h.contract(walls) == M[orig["host"]].contract(orig["constant"])

            if B[j]["bits"]:
                assert B[j]["mode"] == "open"
                assert h.contract(walls | sum(bits[n:])) == M[orig["host"]].contract(
                    orig["constant"] | sum(orig["bits"])
                )
                st = {
                    tuple(g[t] - n for t in range(n, len(bits)))
                    for g in group
                    if act(v, g) == v
                }
                x, b, w, k, t = next(p for p in routes if p[0] == j)
                loc = [keys.index(q) for q in w]
                g = next(p for p in group if act(mask(loc[:k]), p) == v)
                tr = [g[u] - n for u in loc[k:]]
                cg = {
                    tuple(tr[p[tr.index(u)]] for u in range(len(tr)))
                    for p in B[j]["group"]
                }
                assert cg == st, (
                    "stabilizer",
                    B[i]["core"],
                    B[j]["core"],
                    len(st),
                    len(cg),
                )
    return dict(
        host=B[i]["host"],
        constant=base,
        bits=bits,
        kinds=tags,
        gen=gen,
        group=group,
        original=[B[j]["core"] for j, k in items],
        count=total,
        excluded=excluded,
        new=n,
    )


def validate(G):
    start = monotonic()
    result = []
    failed = []
    for a, items in G.items():
        if not any(p for i, p in items):
            assert len(items) == 1
            continue
        try:
            r = verify(a, items)
        except AssertionError as e:
            failed.append((B[items[0][0]]["core"], e.args))
            if len(failed) <= 6:
                print(failed[-1], flush=True)
            continue
        result.append(r)
        if len(result) % 250 == 0:
            print(len(result), monotonic() - start, flush=True)
    print(
        "Changed",
        len(result),
        "failed",
        len(failed),
        "types",
        sum(b["count"] for b in result),
        "extra",
        [(b["original"][0], b["excluded"]) for b in result if b["excluded"]],
        flush=True,
    )
    return result, failed


def run(root, rule):
    G = group_by_reduction(rule)
    res, failed = validate(G)
    assert not failed
    lookup = {r["core"]: j for j, r in enumerate(B) if r["core"] is not None}
    assigned = {lookup[k] for b in res for k in b["original"]}
    assert sum(len(z["original"]) for z in res) == len(assigned)
    counts = sum(r["count"] for r in res) + sum(
        int(t["types"]) for j, t in enumerate(T) if j not in assigned
    )
    assert counts == 53319718
    print("Types", counts, "Changed old cores", len(assigned), "New families", len(res))
    print("Sites", Counter(k for r in res for k in r["kinds"]))
    print(
        "Nonempty generators before",
        sum(len(B[i]["gen"]) - int(0 in B[i]["gen"]) for i in assigned),
        "after",
        sum(len(z["gen"]) - int(0 in z["gen"]) for z in res),
    )
    print("Old zero-site families replaced", sum(not B[i]["bits"] for i in assigned))
    print("Largest number of sites", max(len(b["bits"]) for b in res))
    print("Largest number of generators", max(len(b["gen"]) for b in res))
    print("Families admitting no empty selection", sum(0 not in r["gen"] for r in res))
    assert len(B) - len(assigned) + len(res) == len(G) + 155
    with (P / (root + ".csv")).open("w") as f:
        w = csv.writer(f)
        w.writerow(
            [
                "Representative old core",
                "Merged old cores",
                "Types",
                "Host",
                "New sites",
                "Previous sites",
                "Nonempty generators",
                "Empty allowed",
            ]
        )
        for r in res:
            w.writerow(
                [
                    r["original"][0],
                    " ".join(map(str, r["original"])),
                    r["count"],
                    r["host"],
                    " ".join(r["kinds"][: r["new"]]),
                    len(r["bits"]) - r["new"],
                    len(r["gen"]) - int(0 in r["gen"]),
                    int(0 in r["gen"]),
                ]
            )
    (P / (root + ".json.gz")).write_bytes(
        gzip.compress(json.dumps(res, separators=(",", ":")).encode(), mtime=0)
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Check assertions must be enabled")
    run("truncation", stars)
    run("extended", extra)
