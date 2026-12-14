"""Build the split-worker edition of the same deficit search, or collect a run."""
from pathlib import Path
import argparse
import json
import shutil
from run import COMPARISON, HERE, compile_worker, menu, decode, key, direct_length_test


def bundle(folder, orderer=None):
    folder.mkdir(parents=True, exist_ok=True)
    data = menu(folder / "table", orderer)
    (folder/"menu.json").write_text(json.dumps(data))
    compile_worker(folder)
    prepare(folder)


def prepare(folder):
    # Use exactly the serial worker's quotas with the shared-queue scheduler.
    for f in [COMPARISON / "vertex_domains.hpp", HERE / "metric.hpp"]:
        shutil.copy(f, folder / f.name)
    src = (COMPARISON / "split_vertex.cpp").read_text()
    stock = (HERE / "growth.cpp").read_text()
    init = stock[stock.index("    ledger = Ledgers{};"):stock.index("    lower = jobs;")]
    init = """
    int lo = stoi(argv[4]), hi = lo;
    int n = 0;
    while (n < int(required.size()) && required[n]) ++n;
    if (lo < 3 || lo > 12 || last >= n) throw runtime_error("scope");
""" + init
    for a,b in [('#include "vertex_growth.cpp"', '#include "worker.hpp"'),
                (' || string(argv[4]) != "0"', ''),
                ('table first last 0 output','table first last d output'),
                ('    read_data(argv[1]);', '    read_data(argv[1]);' + init)]:
        if src.count(a) != 1:
            raise RuntimeError(a)
        src = src.replace(a,b)
    (folder/"parallel.cpp").write_text(
        '#define WIDE_FOLDS\n#define Z_HOLE_BUDGET\n#define Z_TIMING_LOG\n'+src)


def collect(folder,d,out,terminal=False):
    words, roots, stats = json.loads((folder/"menu.json").read_text())
    log = [list(map(float, t.split())) for t in (folder/f"d{d}.log").read_text().splitlines()]
    report = json.loads((folder/f"d{d}.stats").read_text())
    if bool(report.get("terminal_only")) != terminal:
        raise ValueError("worker mode mismatch")
    if [x[0] for x in log] != list(range(len(roots))) or not all(r[5] == 1 << (d-3) for r in log):
        raise ValueError("scope")
    remaining = [int(r[0]) for r in log if not r[3]]
    if len(remaining)!=report["open_roots"] or sum(r[1] for r in log)!=report["nodes"]:
        raise ValueError("incomplete log")
    maps = {}
    count = 0
    with (folder/f"d{d}.maps").open() as stream:
        for line in stream:
            k, fs = decode(line, words)
            if k != d:
                raise ValueError("wrong deficit")
            code = key(fs)
            if code not in maps or fs < maps[code]:
                maps[code] = fs
            count += 1
    if count != report["closed"] or count != sum(r[2] for r in log):
        raise ValueError("map count")
    out.mkdir(parents=True,exist_ok=True)
    survivors=0
    with (out/("partial.jsonl" if remaining else "positive.jsonl")).open("w") as stream:
        for code,fs in sorted(maps.items()):
            edges = {tuple(sorted((x, v[i-1]))) for v, w in fs for i,x in enumerate(v)}
            if direct_length_test(fs,edges):
                print(json.dumps(dict(d=d,faces=fs),separators=(",",":")),file=stream)
                survivors+=1
    row = dict(open=len(remaining),rooted=count,angular=len(maps),positive=survivors,
               angular_exhausted=not remaining,open_roots=remaining)
    print(report,row)
    data = dict(menu=stats,sweeps=[dict(**report,deficits={d:row})],
                angular_exhausted=[] if remaining else [d],root_words=roots)
    if terminal:
        data.update(terminal_only=True,scope="Terminal maps with R and Z only, subject to support and fold tests")
    (out/"summary.json").write_text(json.dumps(data,indent=2)+"\n")
    shutil.copy(folder/f"d{d}.log",out/"roots.log")


def main(builder=bundle, collector=collect, description=__doc__):
    parser = argparse.ArgumentParser(description=description)
    sub = parser.add_subparsers(dest="action", required=True)
    for mode in ("build", "collect", "run"):
        p = sub.add_parser(mode)
        p.add_argument("folder", type=Path, help="C++ working directory")
        if mode != "build":
            p.add_argument("--d", required=True, type=int, choices=range(3,13))
            p.add_argument("--output", required=True, type=Path)
        if mode == "run":
            p.add_argument("--workers", default=1, type=int)
            p.add_argument("--seconds", default=0, type=int, help="Wall budget, 0 for exhaustive")
    args = parser.parse_args()
    folder = args.folder.resolve()
    if args.action != "collect":
        builder(folder)
    if args.action == "build":
        return
    if args.action == "run":
        import os, shlex, subprocess
        _, roots, _ = json.loads((folder/"menu.json").read_text())
        subprocess.run([*shlex.split(os.environ.get("CXX","c++")), "-O3", "-std=c++17",
                        "parallel.cpp","-o","search"], cwd=folder, check=True)
        name = f"d{args.d}"
        with (folder/(name+".log")).open("w") as log, (folder/(name+".stats")).open("w") as stats:
            proc = subprocess.run(["./search","table","0",str(len(roots)-1),str(args.d),
                                   name+".maps",str(args.workers),str(args.seconds)], cwd=folder,
                                  stdout=log,stderr=stats,env=dict(os.environ,Z_TIMING_LOG=name+".progress"))
        if proc.returncode:
            raise RuntimeError((folder/(name+".stats")).read_text())
    collector(folder,args.d,args.output)


if __name__ == "__main__":
    main()
