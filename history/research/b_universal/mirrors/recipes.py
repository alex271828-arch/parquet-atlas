"""Apply finite instructions to the five-word list. No archive is read by replay."""

from pathlib import Path
import sys, json, gzip
from collections import Counter

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from census import OUT, load_maps, dump_maps, CoreTopology, summary
from h_exchange.exchange import code, rotation, apply, rows, read_rows, clipped, folds
from h_coarse.erase import z_source, sig, choices, parent
from wheels import fingerprint

DEST = OUT / "mirrors/other"
# One small cover. These prefixes are for selecting parents during discovery only.
PICK = "1c5821bfc 1d376a8f2 372f60b41 417814c6f 43fa2effc 5a2882963 5ac2d48ac 7f1f7ed00 9210a13b1 96972e11d b48e8d83d b96e5b071 d024fe720 dcb48859c fa7db1cac".split()


def erasure(t, gone):
    # Rebuild the coarser rotation system, retaining the old normal indices.
    kept = {}
    k = {}
    order = {}
    for f in t.faces:
        mask = sum(1 << i for i, d in enumerate(f) if min(d, t.twin[d]) not in gone)
        w = choices(tuple(t.label[d] for d in f))[mask]
        a = [d for i, d in enumerate(f) if mask >> i & 1]
        kept.update(zip(a, a[1:] + a[:1]))
        k.update(zip(a, w))
    for d in k:
        j = t.twin[d]
        while j not in k:
            j = t.twin[kept[j]]
        order[d] = t.fid[j]
    return {(t.fid[d], order[d]): (k[d], order[kept[d]]) for d in k}


def relabel(a, ids, reverse=False):
    if reverse:
        a = {(i, h): (a[i, a[i, h][1]][0], j) for (i, j), (k, h) in a.items()}
    return {(ids[i], ids[j]): (k, ids[h]) for (i, j), (k, h) in a.items()}


def align(m, a):
    orig = rotation(CoreTopology(m))
    shift = list(range(max(j for i, j in orig) + 1))
    for rev in (False, True):
        src = relabel(orig, shift, rev)
        u = next(iter(src))
        for v in a:
            lookup = {}
            todo = [(u, v)]
            while todo:
                (i, j), (k, h) = todo.pop()
                if (i, j) in lookup:
                    if lookup[i, j] != (k, h):
                        break
                    continue
                if src[i, j][0] != a[k, h][0]:
                    break
                lookup[i, j] = k, h
                todo.extend([((j, i), (h, k)), ((i, src[i, j][1]), (k, a[k, h][1]))])
            else:
                assign = dict((i, k) for (i, j), (k, h) in lookup.items())
                if len(assign) == len(shift) and relabel(orig, assign, rev) == a:
                    return [assign[i] for i in shift], rev
    raise ValueError("incompatible parent")


def discover():
    # Only this subcommand reads the control lists.
    mirror = load_maps(OUT / "mirrors/two/reduced.json.gz")
    old = {fingerprint(b): b for b in load_maps(OUT / "bases.json.gz")}
    direct = json.loads(gzip.decompress((OUT / "h-coarse/witnesses.json.gz").read_bytes()))
    exchange = {
        r["base"]: r
        for r in json.loads(gzip.decompress((OUT / "h-exchange/witnesses.json.gz").read_bytes()))
    }
    pool = {fingerprint(m): m for m in z_source() if fingerprint(m)[:9] in PICK}
    assert len(pool) == len(PICK)
    items = []
    for r in direct:
        id0 = r["base"]
        b = old[id0]
        if b in mirror:
            continue
        t = CoreTopology(b)
        orig = rotation(t)
        opts = [p for p in r["direct"]["parents"] if p["in_Z"] and p["keep_P"] and p["code"] in pool]
        if opts:
            p = min(opts, key=lambda p: len(p["erase"]))
            a = erasure(t, set(p["erase"]))
            method = "subdivision"
            erase = p["erase"]
            tip = None
        else:
            e = exchange[id0]
            assert e["proposal"]["method"] == "square"
            a = read_rows(e["target_rows"])
            method = "square"
            erase = e["proposal"]["erase"]
            tip = e["proposal"]["tip"]
        m = code(a)
        digest = fingerprint(m)
        assert pool[digest] == m
        ids, reverse = align(m, a)
        cut = rows({d: x for d, x in a.items() if orig.get(d) != x})
        add = rows({d: x for d, x in orig.items() if a.get(d) != x})
        items.append(
            dict(
                parent=digest,
                ids=ids,
                reverse=reverse,
                method=method,
                cut=cut,
                add=add,
                tip=tip,
                erase=erase,
                check=id0,
            )
        )
    DEST.mkdir(exist_ok=True, parents=True)
    (DEST / "edits.json").write_text(json.dumps(items, separators=(",", ":")) + "\n")


def replay(source, dest):
    pool = z_source()
    mothers = {fingerprint(m): m for m in pool}
    assert len(mothers) == len(pool)
    emitted = set()
    stats = Counter()
    recipes = json.loads((source / "edits.json").read_bytes())
    counts = Counter()
    for r in recipes:
        m = mothers[r["parent"]]
        a = relabel(rotation(CoreTopology(m)), r["ids"], r["reverse"])
        assert code(a) == m
        b = code(apply(a, r["cut"], r["add"]))
        assert fingerprint(b) == r["check"] and b not in emitted
        # Recheck the forward operation, independently of the edit list.
        t = CoreTopology(b)
        if r["method"] == "square":
            star = next(q for q in t.stars if q[0] == r["tip"])
            assert len(star) == 4 and all(t.label[d] == 3 for d in star)
            folds(t, require_square=star)
            t = clipped(t, r["tip"])
        else:
            assert r["method"] == "subdivision" and r["tip"] == None
        coarse = erasure(t, set(r["erase"]))
        assert code(coarse) == m
        emitted.add(b)
        counts[r["parent"]] += 1
        stats[r["method"]] += 1
    dest.mkdir(exist_ok=True, parents=True)
    dump_maps(dest / "reduced.json.gz", emitted)
    summary(
        dest / "net.json",
        dict(
            bases=len(emitted),
            methods=stats,
            parents=len(counts),
            usage=[[n, sig(mothers[n]), counts[n]] for n in sorted(counts)],
        ),
    )


if __name__ == "__main__":
    if sys.argv[1:] == ["--discover"]:
        discover()
    replay(DEST, Path(sys.argv[1]) if len(sys.argv) > 1 and sys.argv[1] != "--discover" else DEST)
