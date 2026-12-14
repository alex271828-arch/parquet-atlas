"""Count-first census of the 1,258 decagonal rims, with per-layer checkpoints.

Run on two Macs with --shard 1/2 and --shard 2/2 in separate local output
directories. Repeat either command to resume. Combine with --merge DIR DIR.
Use --help for selection, progress, audit export, and worker controls.
"""
import argparse
from collections import Counter, defaultdict
from concurrent.futures import FIRST_COMPLETED, ProcessPoolExecutor, wait
from contextlib import closing, contextmanager
import fcntl
from functools import lru_cache
import hashlib
from importlib.metadata import version
import json
import multiprocessing as mp
import os
from pathlib import Path
import signal
import sqlite3
import sys
import time

from parquet_rim10_exhaust import input_signature as legacy_signature
from parquet_rim10_sweep_store import export_rim, initialize, store_cert, summary, write_json

ROOT = Path(__file__).resolve().parents[1]
DEFAULT_OUTPUT = ROOT / "output/rim10-count-sweep"
TERMINAL = frozenset(("certified", "open", "audit_error"))


def signature():
    # The existing driver's digest includes scientific dependencies in the
    # project and the two original input tables. Hash all sweep additions too.
    h = hashlib.sha256(legacy_signature().encode())
    for path in sorted(Path(__file__).parent.glob("parquet_rim10_sweep*.py")):
        h.update(path.name.encode() + b"\0" + path.read_bytes())
    for name in ("python-flint", "numpy", "scipy", "networkx"):
        h.update((name + "=" + version(name) + "\n").encode())
    return h.hexdigest()


def rim_name(rim):
    return "-".join(map(str,rim))


def shard_number(value):
    try:
        part, total = map(int,value.split("/"))
        if 1 <= part <= total:
            return part,total
    except ValueError:
        pass
    raise argparse.ArgumentTypeError("Use a one-based shard such as 1/2.")


def choose_rims(db, rims, shards):
    assignments = dict(db.execute("SELECT DISTINCT rim,rank FROM plan"))
    if rims:
        requested = {rim_name(r) for r in rims}
        if missing := requested - assignments.keys():
            raise ValueError(f"Unknown canonical rim(s): {', '.join(sorted(missing))}")
        assignments = {r:assignments[r] for r in requested}
    if shards:
        denominators = {n for _,n in shards}
        if len(denominators) != 1:
            raise ValueError("Repeated --shard selections must use the same denominator.")
        total, = denominators
        parts = {i for i,_ in shards}
        assignments = {r:rank for r,rank in assignments.items() if 1+rank%total in parts}
    if not assignments:
        raise ValueError("No canonical rims in this selection.")
    return assignments


@lru_cache(maxsize=1)
def arc_data():
    return json.loads((ROOT/"output/parquet-rim10-arc-table.json").read_text())["orientations"]


@lru_cache(maxsize=8)
def frame_for(rim):
    from parquet_rim8_frames import face_frames
    arcs = [arc_data()[i-1] for i in rim]
    paths = tuple(tuple(map(tuple,a["path"])) for a in arcs)
    return paths,face_frames(paths,10),arcs


def count_result(cert, audit):
    leaves = audit["search"].setdefault("closed_leaves",0)
    goal = cert["family"]["oriented"]
    if audit["unresolved_boundaries"]:
        reason = "unresolved"
    elif leaves != goal:
        reason = "excess" if leaves > goal else "deficit"
    else:
        reason = None
    return dict(cert, method="count", status="needs_detail" if reason else "certified",
                exception_reason=reason, count_audit=audit)


def process_layer(cert, output):
    from flint import ctx
    from parquet_rim10_search import search
    from parquet_rim10_search_disks import _initial_disk
    from parquet_rim10_sweep_detail import detail_layer

    rim = tuple(cert["rim"])
    key = tuple(cert["strip_assignments"]),tuple(map(tuple,cert["bridge_words"]))
    with ctx.workprec(192):
        try:
            paths,frames,arcs = frame_for(rim)
            disk,issue = _initial_disk(paths,frames,arcs,*key)
        except (AssertionError,ValueError,RuntimeError) as error:
            disk,issue = None,f"Initial disk: {type(error).__name__}: {error}"
        if "count_audit" not in cert:
            if issue is None:
                try:
                    _,audit = search(disk,on_closed=lambda facets: None)
                except (AssertionError,ValueError,RuntimeError) as error:
                    message = f"{type(error).__name__}: {error}"
                    audit = {"search":{"nodes":0}, "rejections":{}, "unresolved_boundaries":[{"reason":message}]}
                    return count_result(dict(cert,count_error=message),audit)
            else:
                audit = {"search":{"nodes":0}, "rejections":{}, "unresolved_boundaries":[{"reason":issue}]}
            return count_result(cert,audit)
        path = Path(output)/"exceptions"/rim_name(rim)/str(cert["index"])
        try:
            detail = detail_layer(path,rim,cert["index"],key,disk,issue,cert["family"]["marked"],
                                  input_sha256=cert["input_sha256"])
        except (RuntimeError, AssertionError, ValueError) as error:
            return dict(cert, method="detail", status="audit_error",
                        detail_error=f"{type(error).__name__}: {error}")
        detailed_audit = detail["angular_audit"]
        # Choice indices may depend on process-local numbering. Compare the
        # leaf count and completeness; preserve both underlying audits.
        error = None
        if "count_error" in cert:
            error = "Count traversal failed: " + cert["count_error"]
        elif cert["exception_reason"] == "deficit":
            error = "The complete count fell below the oriented family lower bound."
        elif (cert["count_audit"]["search"]["closed_leaves"] != detailed_audit["search"].get("closed_leaves",0)
              or bool(cert["count_audit"]["unresolved_boundaries"]) != bool(detailed_audit["unresolved_boundaries"])):
            error = "The fast and detailed traversals disagree on leaves or closure."
        if error:
            return dict(cert,method="detail",status="audit_error",detail=detail,detail_error=error)
        return dict(cert,method="detail",status="certified" if detail["exhausted"] else "open",detail=detail)


def selected_work(db, selected, stamp, maximum):
    # Work through one rim at a time in this ordering, allowing workers to
    # spill into subsequent rims immediately. Start costly layers early.
    counts = defaultdict(Counter)
    todo = []
    rows = db.execute("""SELECT p.id,p.rim,p.idx,p.strips,p.bridges,p.counts,r.status,
                         CASE WHEN r.status='needs_detail' THEN r.cert END
                         FROM plan p LEFT JOIN results r ON p.id=r.id ORDER BY p.rank,p.idx""")
    for layer,rim,index,strips,bridges,raw,status,saved in rows:
        if rim not in selected:
            continue
        counts[rim][status or "pending"] += 1
        if maximum == 0 or status in TERMINAL:
            continue
        family = json.loads(raw)
        cert = json.loads(saved) if saved else {
            "input_sha256":stamp, "layer_id":layer, "rim":list(map(int,rim.split("-"))),
            "index":index, "strip_assignments":json.loads(strips), "bridge_words":json.loads(bridges),
            "family":family}
        todo.append((0 if saved else 1,selected[rim],-family["oriented"],index,cert))
    todo.sort(key=lambda entry:entry[:4])
    if maximum is not None:
        todo = todo[:maximum]
    return counts,[entry[-1] for entry in todo]


class Progress:
    def __init__(self, counts, jobs, secs, scope):
        self.counts, self.jobs, self.secs, self.scope = counts, jobs, secs, scope
        self.last = 0

    def update(self, old, new):
        states = self.counts[rim_name(new["rim"])]
        states[old.get("status","pending")] -= 1
        states[new["status"]] += 1

    def show(self, force=False):
        now = time.monotonic()
        if not force and now-self.last < self.secs:
            return
        self.last = now
        processed = certified = layers = done = 0
        for counts in self.counts.values():
            total = sum(counts.values())
            final = sum(counts[s] for s in TERMINAL)
            processed += final == total
            certified += counts["certified"] == total
            done += final
            layers += total
        n = len(self.counts)
        print(f"{time.strftime('%H:%M:%S')} [{self.scope}] {100*processed/n:.2f}% of assigned rims processed "
              f"({processed:,}/{n:,}); {certified:,} rims certified; "
              f"{done:,}/{layers:,} layers processed ({100*done/layers:.2f}%); workers {self.jobs}",
              file=sys.stderr,flush=True)


def worker_init():
    # The coordinator handles terminal interrupts after committing returned layers.
    signal.signal(signal.SIGINT,signal.SIG_IGN)


def run_pool(db, tasks, output, progress):
    if not tasks:
        return
    # Each slot recycles independently to bound its exact-geometry caches.
    # A slow layer in one slot never holds up other slots at a batch barrier.
    tasks = iter(tasks)
    pools, uses, running = {}, Counter(), {}
    context = mp.get_context("spawn")

    def submit(slot, task):
        if slot not in pools or uses[slot] == 128:
            if slot in pools:
                pools[slot].shutdown()
            pools[slot] = ProcessPoolExecutor(1,mp_context=context,initializer=worker_init)
            uses[slot] = 0
        future = pools[slot].submit(process_layer,task,output)
        running[future] = slot,task
        uses[slot] += 1

    try:
        for slot in range(progress.jobs):
            submit(slot,next(tasks))
        while running:
            timeout = max(0,progress.last+progress.secs-time.monotonic())
            finished,_ = wait(running,timeout=timeout,return_when=FIRST_COMPLETED)
            for future in finished:
                slot,old = running.pop(future)
                result = future.result()
                with db:
                    store_cert(db,result)
                progress.update(old,result)
                if result["status"] == "needs_detail":
                    submit(slot,result)
                else:
                    task = next(tasks,None)
                    if task is not None:
                        submit(slot,task)
            progress.show()
    except BaseException:
        # On 3.10 shutdown(cancel_futures=True) alone waits for a running
        # search. Terminate children; committed layer records remain valid.
        for pool in pools.values():
            for child in list((pool._processes or {}).values()):
                if child.is_alive():
                    child.terminate()
        raise
    finally:
        for pool in pools.values():
            pool.shutdown(wait=True,cancel_futures=True)


@contextmanager
def writer_lock(directory):
    directory.mkdir(parents=True,exist_ok=True)
    with (directory/".sweep.lock").open("a") as lock:
        try:
            fcntl.flock(lock,fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError:
            raise ValueError(f"Another coordinator is writing to {directory}. Use --status to read progress.") from None
        yield


def run(args, stamp):
    from parquet_rim10_sweep_merge import merge_sources

    output = args.output.resolve()
    database = output/"sweep.sqlite"
    def scope_name():
        shards = ",".join(f"{i}/{n}" for i,n in args.shard or ()) or "all"
        return shards + (" selected rims" if args.rim else "")
    if args.status or args.export_rim:
        if not database.is_file():
            raise ValueError(f"No checkpoint at {database}")
        with closing(sqlite3.connect(database.as_uri()+"?mode=ro",uri=True)) as db:
            if db.execute("SELECT value FROM meta WHERE key='signature'").fetchone() != (stamp,):
                raise ValueError("Checkpoint uses different source or scientific inputs.")
            if args.export_rim:
                name = rim_name(args.export_rim)
                path = output/f"certificates-{name}.json"
                export_rim(db,name,path)
                print(path)
            else:
                if not args.rim and not args.shard:
                    last = db.execute("SELECT value FROM meta WHERE key='last_selection'").fetchone()
                    if last:
                        args.rim,args.shard = json.loads(last[0])
                selected = choose_rims(db,args.rim,args.shard)
                counts,_ = selected_work(db,selected,stamp,0)
                Progress(counts,0,0,scope_name()).show(True)
        return 0
    with writer_lock(output), closing(sqlite3.connect(database)) as db:
        print("Checking the sweep plan and checkpoint.",file=sys.stderr,flush=True)
        initialize(db,stamp)
        selected = choose_rims(db,args.rim,args.shard)
        if args.merge:
            imported = merge_sources(db,args.merge,stamp)
            print(f"Merged {imported:,} new or upgraded layer records.",file=sys.stderr,flush=True)
        with db:
            db.execute("INSERT OR REPLACE INTO meta VALUES('last_selection',?)",(json.dumps([args.rim,args.shard]),))
        scope = scope_name()
        counts,tasks = selected_work(db,selected,stamp,args.max_layers if not args.merge else 0)
        jobs = min(args.jobs,len(tasks))
        progress = Progress(counts,jobs,args.progress_seconds,scope)
        progress.show(True)
        try:
            run_pool(db,tasks,output,progress)
        finally:
            report = summary(db,selected.keys())
            report.update(input_sha256=stamp,plan_sha256=db.execute(
                "SELECT value FROM meta WHERE key='plan_sha256'").fetchone()[0], shard=scope)
            write_json(output/"report.json",report)
            progress.show(True)
        print(f"Report: {output/'report.json'}")
        print(f"New unmarked PP types in selection: {report['new_pp_type_count']}. "
              f"Whole census exhausted: {report['global_exhausted']}.")
        return 0 if report["selection_complete"] else 2


def main():
    parser = argparse.ArgumentParser(description=__doc__,formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--output",type=Path,default=DEFAULT_OUTPUT,help="local checkpoint directory")
    parser.add_argument("--jobs",type=int,default=len(os.sched_getaffinity(0)) if hasattr(os,"sched_getaffinity") else os.cpu_count() or 1,
                        help="parallel layer workers (default: available logical CPUs)")
    parser.add_argument("--shard",type=shard_number,action="append",metavar="I/N",help="assigned whole rims; repeat for more shards")
    parser.add_argument("--rim",type=int,nargs=3,action="append",metavar=("A","M","C"),help="restrict to a canonical rim (repeatable)")
    parser.add_argument("--max-layers",type=int,help="attempt at most N remaining layers this invocation")
    parser.add_argument("--progress-seconds",type=float,default=30,help="seconds between progress lines (default: 30)")
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--status",action="store_true",help="read local progress, optionally restricted to --shard or --rim")
    mode.add_argument("--export-rim",nargs=3,type=int,metavar=("A","M","C"),help="export the rim's saved layer certificates to JSON")
    mode.add_argument("--merge",nargs="+",type=Path,metavar="CHECKPOINT",help="import local checkpoint files or directories without searching")
    args = parser.parse_args()
    if not __debug__ or os.environ.get("PYTHONOPTIMIZE"):
        parser.error("The geometry verifier needs Python assertions enabled.")
    import math
    if args.jobs<1 or (args.max_layers is not None and args.max_layers<0) or not (math.isfinite(args.progress_seconds) and args.progress_seconds>0):
        parser.error("Positive jobs and progress interval, and a nonnegative layer limit, are required.")
    if args.merge and (args.rim or args.shard or args.max_layers is not None):
        parser.error("--merge audits the entire combined checkpoint; omit selection and layer limits.")
    # Parallelize across layers, keeping dense linear algebra single-threaded
    # inside each spawned worker (including Accelerate on macOS).
    for name in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","VECLIB_MAXIMUM_THREADS","BLIS_NUM_THREADS"):
        os.environ[name] = "1"
    try:
        return run(args,signature())
    except KeyboardInterrupt:
        print("Interrupted. Rerun the same command to resume committed work.",file=sys.stderr)
        return 130
    except (ValueError,OSError,sqlite3.Error) as error:
        parser.exit(2,f"{error}\n")


if __name__ == "__main__":
    sys.exit(main())
