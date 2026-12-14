"""Decode closed sweeps. Never uses an archived pass B type."""

import sys, json, time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from double import *
from census import CoreTopology, OUT, wheels, bevels, fuse, dump_maps, summary
from parquet_sixty_q27_contract_maps import canonical
from multiprocessing import get_context


def node(i, j):
    return 100 + j // 11 if j in (0, 11) else 10 * (i % 10) + j - 1


def decode(path, geometry=None):
    # Cyclic lists include inactive positions as -1.
    rays = {
        100: [node(i, 1) if path[i][0] & 1 else -1 for i in reversed(range(10))],
        101: [node(i, 10) if path[i][0] >> 10 else -1 for i in range(10)],
    }
    for i, (x, m) in enumerate(path):
        l = path[i - 1][1]
        for j in J:
            a = [node(i, j - 1) if x >> (j - 1) & 1 else -1]
            for k in outgoing[j]:
                a.append(
                    -1
                    if not m >> k & 1
                    else 102 + i if k in mid and m >> mid[k] & 1 else node(i + 1, E[k][1])
                )
            a.append(node(i, j + 1) if x >> j & 1 else -1)
            for k in incoming[j]:
                a.append(
                    -1
                    if not l >> k & 1
                    else 102 + (i - 1) % 10 if k in mid and l >> mid[k] & 1 else node(i - 1, E[k][0])
                )
            rays[node(i, j)] = a
        for k in mid:
            if E[k][0] <= E[k][1] or not (m >> k & 1 and m >> mid[k] & 1):
                continue
            a, b = E[k]
            c, d = E[mid[k]]
            assert c < a and b < d and 102 + i not in rays
            rays[102 + i] = [node(i, c), node(i + 1, b), node(i + 1, d), node(i, a)]
    out = {}
    skip = {}
    for i, v in rays.items():
        active = [k for k, x in enumerate(v) if x != -1]
        if not active:
            continue
        if len(active) == 2:
            a, b = active
            assert 2 * (b - a) == len(v)
            skip[v[a], i] = v[b]
            skip[v[b], i] = v[a]
            continue
        out[i] = [(v[k], len(v) // ((k - active[s - 1]) % len(v))) for s, k in enumerate(active)]
    if len(out) < 4:
        return
    labels = {}
    follow = {}
    for i, r in out.items():
        sp = []
        for k, (j, u) in enumerate(r):
            # A 66 edge is forbidden at both ends even after suppressing straight nodes.
            a, b = i, j
            while (a, b) in skip:
                a, b = b, skip[a, b]
            assert i != b and b in out
            if (
                u == 6
                and r[(k + 1) % len(r)][1] == 6
                and any(
                    z == a and v == 6 and out[b][(h + 1) % len(out[b])][1] == 6
                    for h, (z, v) in enumerate(out[b])
                )
            ):
                return
            assert (i, b) not in labels
            labels[i, b] = u
            sp.append(b)
        for k, j in enumerate(sp):
            follow[i, j] = i, sp[(k + 1) % len(sp)]
    ix = {d: i for i, d in enumerate(labels)}
    c = canonical(
        list(labels.values()), [ix[d] for d in follow.values()], [ix[d[::-1]] for d in labels]
    )
    t = CoreTopology(c)
    assert len(t.faces) + len(t.stars) == 2 + len(c) // 2
    assert all(3 <= len(s) <= 5 for s in t.stars)
    if wheels.wheels(t) or fuse(c) != c or bevels.suppress(c) != c:
        return
    if geometry:
        geometry({(i, j): (k, follow[i, j][1]) for (i, j), k in labels.items()})
    return c


def run(dest, workers):
    t = time.monotonic()
    dest.mkdir(exist_ok=True, parents=True)
    paths = list(orbits())
    print("with B/H up to symmetry", len(paths), time.monotonic() - t, flush=True)
    good = {}
    count = 0
    with get_context("fork").Pool(workers) as pool:
        for k, c in enumerate(pool.imap(decode, paths, chunksize=80)):
            if c:
                good.setdefault(c, paths[k])
                count += 1
            if not k % 10000:
                print(k, len(good), round(time.monotonic() - t, 2), flush=True)
    dump_maps(dest / "reduced.json.gz", good)
    (dest / "masks.json").write_text(json.dumps([good[c] for c in sorted(good)]) + "\n")
    summary(dest / "net.json", dict(tested=len(paths), surviving_masks=count, reduced=len(good)))


if __name__ == "__main__":
    run(
        Path(sys.argv[1]) if len(sys.argv) > 1 else OUT / "mirrors/two",
        int(sys.argv[2]) if len(sys.argv) > 2 else 5,
    )
