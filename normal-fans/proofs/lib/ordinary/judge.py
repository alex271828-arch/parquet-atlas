"""Compare across all branches, then certify individual decisions."""

import sys, os, subprocess, json, tempfile
from pathlib import Path
from collections import Counter
from inventory import OUT, HERE, read, dump, ident, summary
from solver.solve import solve, verify, enable_separated

enable_separated()
sys.path.insert(0, str(OUT / "core"))
import special, validate
from solver.solve import metric

assert Path(validate.__file__).parent == OUT / "core"
assert Path(special.__file__).parent == OUT / "core"
assert Path(metric.__file__).parent == OUT / "core"


def one_metric(arg):
    c, seed, real_ms = arg
    try:
        result = solve(c, seed)
    except (ArithmeticError, ValueError, NotImplementedError, RecursionError) as e:
        result = {"status": "open", "method": "unresolved", "proof": None, "reason": str(e)}
    return result


def verify_metric(c, r):
    assert verify(c, r)


def metrics(path, active, intervals, executor, timeout, check):
    prior = read(path) if path.exists() else {}
    if check:
        assert prior.keys() == active.keys()
    missing = []
    for k, c in active.items():
        if k not in prior or (not check and prior[k]["status"] == "open"):
            missing.append(k)
        else:
            verify_metric(c, prior[k])
    out = {k: prior[k] for k in active if k in prior}
    inputs = ((active[k], intervals.get(k, {}).get("seed"), timeout) for k in missing)
    dispatch = map if executor is None else executor.map
    for i, (k, r) in enumerate(zip(missing, dispatch(one_metric, inputs), strict=True), 1):
        out[k] = r
        if i % 100 == 0:
            dump(path, out)
    if not check:
        dump(path, out)
    print(path.parent.name, "metric methods", dict(Counter(v["method"] for v in out.values())), flush=True)
    return out


def check_hit(c, b, img):
    assert summary(b)["chambers"] > summary(c)["chambers"]
    assert validate.check({"darts": c}, {"darts": b}, img)


def match(exe, active, strict, models):
    def row(kind, name, c):
        return f"{kind} {name} {len(c)} " + " ".join(str(x) for t in c for x in t) + "\n"

    text = "".join(row(2, k, c) for k, c in models.items())
    text += "".join(row(int(k in strict), k, active[k]) for k in sorted(active))
    result = subprocess.run([exe], input=text, text=True, stdout=subprocess.PIPE, check=True)
    out = {}
    for line in result.stdout.splitlines():
        k, t, *img = line.split()
        assert k in active and k not in out and (t in strict or t in models)
        b = models[t] if t in models else active[t]
        img = list(map(int, img))
        check_hit(active[k], b, img)
        out[k] = dict(status="refined", method="generated", target=t, image=img)
    assert not {o["target"] for o in out.values()}.intersection(out)
    return out


def complete_match(c, hosts, objects):
    """Exhaust the placements, including both orientations, using integer turns."""
    a = special.Fan(c)
    for key, b in hosts.items():
        if len(b) < len(c):
            continue
        if key not in objects:
            objects[key] = special.Target(b)
        t = objects[key]
        if t.chambers <= a.chambers or len(t.rings) < len(a.rings):
            continue
        for flip in (False, True):
            img = t.embedding(a, flip)
            if img is not None:
                check_hit(c, b, img)
                return key, img
    return None
