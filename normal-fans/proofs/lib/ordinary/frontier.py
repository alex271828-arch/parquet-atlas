"""Maximal fans after removal of the four infinite series.
Provisional embeddings become certificates only after the finer host is proved."""

import argparse, subprocess, time, os, tempfile, csv, io
from inventory import *
from concurrent.futures import ProcessPoolExecutor
from collections import defaultdict
import judge


def families(maxlabel):
    standard = run_path(str(OUT / "models/polygons.py"))["standard"]
    return {
        canon(standard(t, n)): (t, n)
        for t in ("prism", "antiprism", "end", "middle")
        for n in range(3, maxlabel + 1)
    }


def gather(run, names, initial):
    universe = dict(initial)
    facts = {k: dict(status="strict", method="construction") for k in universe}
    origins = defaultdict(list)
    seeds = {}
    log = []
    known = {c: j for j, c in universe.items()}
    for job in names:
        p = run / "jobs" / job
        v = read(p / "screened.json")
        d = read(p / "stalls.json")
        assert d.keys() == {
            k for k, c in v["live"].items() if job not in BASE + ("early",) and summary(c)["remaining"]
        }, job
        interval = read(p / "intervals.json")
        raw = read(p / "audit.json")[job]["stats"] if job in BASE else read(p / "done.json")
        log.append(
            [
                job,
                raw.get("states", ""),
                raw["rooted"],
                raw["distinct"],
                v["maps"],
                v["positive"],
                len(v["live"]),
                len(d),
                sum(y["status"] == "excluded" for y in d.values()),
            ]
        )
        for k, u in v["live"].items():
            c = tuple(map(tuple, u))
            assert ident(c) == k
            i = known.setdefault(c, k)
            assert universe.setdefault(i, c) == c
            origins[i].append(job)
            if k in d:
                y = d[k]
                if y["status"] != "open":
                    assert facts.setdefault(i, y)["status"] == y["status"]
                elif k in interval:
                    seeds[i] = interval[k]["seed"]
    fam = families(max(h for c in universe.values() for h, _, _ in c))
    for k, c in universe.items():
        if c in fam:
            facts[k] = dict(status="series", method="definition", family=list(fam[c]))
    return universe, facts, seeds, log, origins


def solve_one(j):
    c, seed = j
    ans = judge.one_metric((c, seed, None))
    return ans


def build_match(exe):
    subprocess.run(
        [os.environ.get("CXX", "c++"), "-std=c++20", "-O3", HERE / "match.cpp", "-o", exe], check=True
    )


def classify(cases, proof, seeds, origins, exe, pool):
    accepted = {k: v for k, v in cases.items() if proof.get(k, {}).get("status") == "strict"}
    decisions = {k: r for k, r in proof.items() if r["status"] != "strict"}
    todo = {k: c for k, c in sorted(cases.items()) if k not in proof}
    new = {}

    def decide(keys):
        args = ((todo[k], seeds.get(k)) for k in keys)
        for k, r in zip(keys, pool.map(solve_one, args, chunksize=16), strict=True):
            if r["status"] == "strict":
                accepted[k] = todo.pop(k)
            else:
                decisions[k] = r
                del todo[k]
            new[k] = r

    # In the first wave allow every untested triangle/quad map as a proposed
    # host. Rejecting a proposal merely sends its children to a later wave.
    pilot = {k: c for k, c in todo.items() if any(q in BASE for q in origins[k])}
    shadow = judge.match(exe, pilot, pilot, accepted)
    decide(sorted(set(pilot) - set(shadow)))
    print(
        "First wave",
        len(pilot),
        "sent to metric solver",
        len(pilot) - len(shadow),
        "strict pool",
        len(accepted),
        flush=True,
    )
    # These hosts are certified. A positive embedding disposes of the source
    # regardless of its realizability. No miss is a maximality decision.
    shadow = judge.match(exe, todo, {}, accepted)
    decisions.update(shadow)
    for k in shadow:
        del todo[k]
    print("Covered before metric test", len(shadow), "remaining tests", len(todo), flush=True)
    decide(sorted(todo))
    unknown = {k: cases[k] for k, v in decisions.items() if v["status"] == "open"}
    shadow = judge.match(exe, {**accepted, **unknown}, accepted, {})
    decisions.update(shadow)
    hosts = {}
    targets = {}
    for k, c in sorted(
        ((k, c) for k, c in {**accepted, **unknown}.items() if k not in shadow),
        key=lambda v: (-summary(v[1])["chambers"], v[0]),
    ):
        hit = judge.complete_match(c, hosts, targets)
        if hit:
            t, img = hit
            decisions[k] = dict(status="refined", method="exhaustive", target=t, image=img)
        elif k in accepted:
            decisions[k] = dict(status="maximal")
            hosts[k] = c
    assert cases.keys() == decisions.keys()
    print("Unresolved", [(k, v.get("method")) for k, v in decisions.items() if v["status"] == "open"])
    assert not any(v["status"] == "open" for v in decisions.values())
    return new, decisions


def check(info):
    judge.verify_metric(*info)
    return True


def verify(cases, proof, new, decisions, workers):
    assert cases.keys() == decisions.keys()
    assert (set(proof) | set(new)) <= set(cases) and not (proof.keys() & new.keys())
    with ProcessPoolExecutor(workers) as pool:
        checks = pool.map(
            check, ((cases[k], r) for k, r in new.items() if r["status"] != "open"), chunksize=20
        )
        assert all(checks)
    facts = proof | new
    final = {}
    for k, c in cases.items():
        d = decisions[k]
        if d["status"] in ("series", "excluded"):
            assert d == facts[k]
        elif d["status"] == "refined":
            t = d["target"]
            assert facts[t]["status"] == "strict"
            judge.check_hit(c, cases[t], d["image"])
        else:
            assert d["status"] == "maximal" and facts[k]["status"] == "strict"
            final[k] = c
    # Independent negative comparisons use no colour/interval heuristics.
    with tempfile.TemporaryDirectory() as td:
        exe = Path(td) / "compare"
        subprocess.run(
            [os.environ.get("CXX", "c++"), "-std=c++20", "-O3", HERE / "compare.cpp", "-o", exe], check=True
        )
        rows = "".join(
            f"{k} {len(c)} " + " ".join(str(x) for d in c for x in d) + "\n" for k, c in final.items()
        )
        subprocess.run([exe], input=rows, text=True, check=True)
    return final


def emit(out, final, proof, new, decisions, log, verify_mode):
    rows = io.StringIO(newline="")
    csv.writer(rows).writerows(
        [
            [
                "branch",
                "states",
                "rooted",
                "canonical",
                "candidates",
                "balanced",
                "after_intervals",
                "stalls",
                "stall_exclusions",
            ],
            *log,
        ]
    )
    files = {"branches.csv": rows.getvalue()}
    by = Counter(v["status"] for v in decisions.values())
    summary0 = dict(
        counts=by,
        examined=len(decisions),
        direct_solves=len(new),
        refined_before_metric=sum(
            k not in new and k not in proof and r["status"] == "refined" for k, r in decisions.items()
        ),
    )
    print("Final comparison", dict(by), "direct solves", len(new))
    for name, d in [("fans", final), ("certificates", new), ("decisions", decisions), ("summary", summary0)]:
        files[name + ".json"] = json.dumps(d, separators=(",", ":"), sort_keys=True) + "\n"
    out.mkdir(exist_ok=True)
    for name, txt in files.items():
        p = out / name
        if verify_mode:
            assert p.read_bytes() == txt.encode(), p
        else:
            p.write_bytes(txt.encode())
