"""Equilibrium certificates and interval rejection. No previous drawings as input."""

from pathlib import Path
from collections import Counter
from runpy import run_path
import tempfile, shutil
import polar
from inventory import OUT, HERE, read, dump, records, ident, summary

five = run_path(str(OUT / "ordinary/linear/check.py"))
general = run_path(str(OUT / "core/balance.py"))


def equilibrium(maps, certs=None):
    small = {k: c for k, c in maps.items() if all(d[0] <= 6 for d in c)}
    if certs is None:
        certs = five["solve_batch"](small) if small else {}
        for key, c in maps.items():
            if key not in small:
                certs[key] = general["solve"](c)
    assert certs.keys() == maps.keys()
    good = {}
    for key, c in maps.items():
        p = certs[key]
        if key in small:
            assert five["verify"](c, p)
            yes = p["positive"]
        else:
            assert general["verify"](c, p)
            yes = p["kind"] == "positive"
        if yes:
            good[key] = c
    return good, certs


def restore_one(args):
    from support import restore

    c, prior = args
    return restore(c, general, prior)


def prepare(folder, deep=False, regrow=False, pool=None):
    path = folder / "screen.json"
    maps = {}
    for c in records(folder, deep, regrow):
        key = ident(c)
        assert key not in maps
        maps[key] = c
    old = read(path) if path.exists() else None
    if old is not None:
        assert old["job"] == folder.name
    if folder.name.startswith(("split-", "support-", "pivot-")):
        history = {}
        residual = {}
        if old is not None:
            assert old["support"].keys() == maps.keys()
        inputs = ((c, None if old is None else old["support"][k]) for k, c in maps.items())
        work = map(restore_one, inputs) if pool is None else pool.map(restore_one, inputs, chunksize=24)
        for k, (result, steps) in zip(maps, work, strict=True):
            history[k] = steps
            if result is not None:
                assert residual.setdefault(ident(result), result) == result
        print(folder.name, "normalized", len(maps), "greatest supports", len(residual), flush=True)
        maps = residual
    else:
        history = None
    good, certs = equilibrium(maps, None if old is None else old["equilibrium"])
    if folder.name == "early":
        assert good.keys() == maps.keys()
    if old is None:
        dump(path, dict(job=folder.name, equilibrium=certs, support=history))
    # Fully propagating maps are checked by exact propagation. No-P
    # quadrangulations go directly to spherical algebraic realization.
    pending = {
        k: c
        for k, c in good.items()
        if folder.name not in ("early", "nop", "quads") and summary(c)["remaining"]
    }
    print(folder.name, "angular", len(maps), "positive", len(good), "polar inputs", len(pending), flush=True)
    return maps, good, pending


def screen(folder, pending, jobs, exe, deep=False):
    path = folder / "intervals.json"
    if not path.exists() or deep:
        ans = polar.run(exe, pending, jobs)
        if path.exists():
            old = read(path)
            assert ans.keys() == old.keys()
            for k in ans:
                assert all(ans[k][f] == old[k][f] for f in ("excluded", "boxes", "depth"))
        else:
            dump(path, ans)
    data = read(path)
    assert data.keys() == pending.keys()
    for k, p in data.items():
        assert isinstance(p["excluded"], bool) and len(p["seed"]) == (
            0 if p["excluded"] else len(pending[k]) // 2
        )
    return data
