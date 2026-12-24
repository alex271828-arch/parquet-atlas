"""Enumerate maximum face sizes in proof order, then independently audit each pass."""

import argparse
import fcntl
import hashlib
import json
import os
import platform
import sqlite3
import subprocess
import sys
import time
import uuid
from datetime import datetime, timezone
from pathlib import Path

from . import verify
from .combinatorics import ODD, ORDER, sizes

ROOT = Path(__file__).resolve().parent
VERSION = "2.0"  # The catalogue format read by Filter.
BRIDGE = "ambient"
DEFAULT = Path("census-runs")


def plan(selection):
    if selection == "all":
        return (*ODD, BRIDGE, *ORDER[3:])
    n = int(selection)
    return (9, 7, BRIDGE, n) if n in (10, 8) else (n,)


def label(stage):
    return BRIDGE if stage == BRIDGE else f"pass-{stage:02d}"


def now():
    return datetime.now(timezone.utc).isoformat(timespec="seconds")


def generate(stage, root, run_id, workers, seconds):
    """Start every proof from the regenerated menu in the current run."""
    folder = root / label(stage)
    folder.mkdir(exist_ok=True)
    if stage == BRIDGE:
        from .marked import exclude_odd

        return exclude_odd(root / label(7), root / label(9), folder, workers, run_id)
    if stage in ODD:
        from .marked import enumerate_pass

        return enumerate_pass(stage, folder, workers, run_id)

    from .disk import enumerate_pass

    return enumerate_pass(stage, folder, workers, run_id, seconds)


def audit(stage, folder, run_id, workers, deep):
    """Require exhaustive coverage and independently validated canonical rows."""
    info = summary(folder)
    config = (
        "marked-configuration.json" if stage in ODD or stage == BRIDGE else "configuration.json"
    )
    if load(folder / config)["run_id"] != run_id:
        raise ValueError(f"{folder.name}: unrelated checkpoint")
    if info["enumeration_exhausted"] is not True:
        raise ValueError(f"{folder.name} is incomplete")
    if stage == BRIDGE:
        verify.check_ambient(folder, info)
        return dict(excluded_sizes=info["excluded_sizes"])
    menu = load(folder / ("link-domain.json" if stage in ODD else "collars.json"))
    count = verify.check_words(stage, menu)
    if stage in ODD:
        verify.check_odd(folder, stage, info)
    else:
        verify.check_roots(folder, menu, info)
    report = verify.audit(folder, stage, workers, deep)
    if report["candidates"] != info["candidates"] or report["pass_number"] != stage:
        raise ValueError("Verifier and engine disagree")
    report.update(vertex_words=count, face_sizes=sizes(stage))
    return report


def execute(args, root, stages):
    path = root / "run.json"
    receipts = root / "receipts"
    if args.resume or args.verify:
        manifest = load(path)
        if args.resume and args.deep and not manifest["deep"]:
            raise ValueError("Use --verify --deep after the run to upgrade all checks.")
        args.deep = args.deep or manifest["deep"]
        if manifest["version"] != VERSION:
            raise ValueError("Wrong Census release")
        if manifest["plan"] != list(stages) or manifest["sources"] != sources(stages):
            raise ValueError("The selected plan or code differs from the original run.")
        if args.resume and (root / "complete.json").exists():
            raise ValueError("This run is already closed. Use --verify or a new directory.")
        if args.resume:
            # Finished proofs are checked from their receipts below. Only unfinished
            # stages need the libraries or compiler that produced the checkpoints.
            pending = [s for s in stages if not (receipts / (label(s) + ".json")).exists()]
            for key, value in runtime(pending).items():
                if manifest["runtime"].get(key) != value:
                    raise ValueError(f"Cannot resume with a different {key} runtime")
    else:
        if any(p.name != ".lock" for p in root.iterdir()):
            raise ValueError("Choose an empty output root. Use --resume only for this same run.")
        manifest = dict(
            version=VERSION,
            run_id=str(uuid.uuid4()),
            started=now(),
            plan=stages,
            deep=args.deep,
            sources=sources(stages),
            runtime=runtime(stages),
        )
        save(path, manifest)
    run_id = manifest["run_id"]
    if not args.verify:
        receipts.mkdir(exist_ok=True)
    for stage in stages:
        name = label(stage)
        folder, record = root / name, receipts / (name + ".json")
        if record.exists() or args.verify:
            receipt = load(record)
            check_receipt(run_id, stage, folder, receipt)
            if args.verify:
                report = audit(stage, folder, run_id, args.workers, args.deep)
                print(name, "verified", json.dumps(report))
            else:
                print(name, "already verified in this run")
            continue
        if sources(stages) != manifest["sources"]:
            raise ValueError("Source files changed during the run")
        print(now(), name, "starting", "workers", args.workers)
        start = time.monotonic()
        generate(stage, root, run_id, args.workers, args.seconds)
        if summary(folder)["enumeration_exhausted"] is not True:
            print(name, "incomplete. Resume with --resume after checking the summary.")
            return 1
        print(now(), name, "checking")
        report = audit(stage, folder, run_id, args.workers, args.deep)
        if sources(stages) != manifest["sources"]:
            raise ValueError("Source files changed during the run")
        save(
            record,
            dict(
                run_id=run_id,
                stage=stage,
                report=report,
                evidence=evidence(folder),
                finished=now(),
                workers=args.workers,
                seconds=time.monotonic() - start,
            ),
        )
        print(now(), name, "complete", json.dumps(report))
    if not args.verify:
        save(
            root / "complete.json",
            dict(
                run_id=run_id,
                plan=stages,
                receipts={label(s): digest(receipts / (label(s) + ".json")) for s in stages},
            ),
        )
    else:
        done = load(root / "complete.json")
        if done["run_id"] != run_id or done["receipts"] != {
            label(s): digest(receipts / (label(s) + ".json")) for s in stages
        }:
            raise ValueError("Completion record mismatch")
    return 0


# Run identity and checkpoint storage.


def needs_marked(stages):
    return any(s in ODD or s == BRIDGE for s in stages)


def needs_disks(stages):
    return any(s not in ODD and s != BRIDGE for s in stages)


def sources(stages):
    """Bind each run or proof to precisely the source branches in its plan."""
    package = ROOT.parent.parent
    files = [
        package / "census",
        ROOT / "census.py",
        ROOT / "combinatorics.py",
        ROOT / "verify.py",
    ]
    if needs_disks(stages):
        files.extend((ROOT / "disk.py", ROOT / "disks.cpp"))
    if needs_marked(stages):
        files.append(ROOT / "marked.py")
        if 7 in stages or BRIDGE in stages:
            files.append(ROOT / "heptagon.py")
    return {str(p.relative_to(package)): digest(p) for p in sorted(files)}


def runtime(stages):
    """Record the numerical tools actually used by this search."""
    info = dict(python=platform.python_version(), os=platform.system(), arch=platform.machine())
    if needs_marked(stages):
        import flint

        info.update(python_flint=flint.__version__, flint=flint.__FLINT_VERSION__)
    if needs_disks(stages):
        compiler = os.environ.get("CXX", "c++")
        info["compiler"] = subprocess.check_output(
            [compiler, "--version"], text=True
        ).splitlines()[0]
    return info


def digest(path):
    h = hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def load(path):
    return json.loads(path.read_bytes())


def save(path, data):
    tmp = path.with_suffix(path.suffix + ".tmp")
    tmp.write_text(json.dumps(data, indent=2, sort_keys=True) + "\n")
    tmp.replace(path)


def bind(path, config):
    """Bind all work in a directory to one run, stage and source digest."""
    if path.exists():
        if load(path) != config:
            raise ValueError(f"{path.parent}: configuration changed. Choose a fresh output root.")
        return "resumed"
    if any(path.parent.iterdir()):
        raise ValueError(f"{path.parent}: missing configuration for existing work")
    save(path, config)
    return "fresh"


def summary(folder):
    return load(folder / "summary.json")


def latest(folder):
    paths = [folder / key for key in ("summary.json", "status.json") if (folder / key).is_file()]
    return load(max(paths, key=lambda p: p.stat().st_mtime_ns)) if paths else {}


def status(root):
    manifest = load(root / "run.json")
    progress = {}
    for stage in manifest["plan"]:
        name = label(stage)
        info = latest(root / name)
        row = {
            k: info[k]
            for k in (
                "stage",
                "tested_collars",
                "disk_exhausted_collars",
                "geometry_excluded_collars",
                "wall_seconds",
                "candidates",
                "collars",
                "open_collars",
                "exhausted_collars",
                "enumeration_exhausted",
                "run_state",
            )
            if k in info
        }
        row["verified"] = (root / "receipts" / (name + ".json")).is_file()
        progress[name] = row
    return dict(
        run_id=manifest["run_id"],
        output=str(root),
        stages=progress,
        complete=(root / "complete.json").exists()
        and all(v["verified"] for v in progress.values()),
    )


def evidence(folder):
    """Bind reports, word inventories and the interval databases for the proof audit."""
    return {
        str(p.relative_to(folder)): digest(p)
        for p in sorted(folder.rglob("*"))
        if p.suffix in {".json", ".sqlite", ".done"} and p.is_file()
    } | {p.name: digest(p) for p in (folder / "collar-certificates.jsonl",) if p.is_file()}


def check_receipt(run_id, stage, folder, receipt):
    if (
        receipt["run_id"] != run_id
        or receipt["stage"] != stage
        or receipt["evidence"] != evidence(folder)
        or summary(folder)["enumeration_exhausted"] is not True
    ):
        raise ValueError(f"{folder.name}: completed evidence changed")
    if stage != BRIDGE:
        if digest(folder / "candidates.jsonl") != receipt["report"]["catalogue_sha256"]:
            raise ValueError(f"{folder.name}: catalogue changed")


def workers_available():
    try:
        return len(os.sched_getaffinity(0))
    except AttributeError:
        return os.cpu_count() or 1


def _run():
    p = argparse.ArgumentParser(prog="census", description=__doc__)
    p.add_argument(
        "selection",
        choices=["all", *map(str, ORDER)],
        metavar="N|all",
        help="maximum face size 3 through 11, or all passes in proof order",
    )
    p.add_argument("--version", action="version", version="SRP Census " + VERSION)
    p.add_argument(
        "--output",
        type=Path,
        default=DEFAULT,
        help="new run root containing pass-NN subdirectories (default: %(default)s)",
    )
    p.add_argument(
        "--workers",
        type=int,
        default=workers_available(),
        help="available worker processes (default: %(default)s)",
    )
    p.add_argument("--seconds", type=float, help="pause a single disk search after a time budget")
    p.add_argument(
        "--deep", action="store_true", help="independently canonicalize every exported map"
    )
    mode = p.add_mutually_exclusive_group()
    mode.add_argument(
        "--resume",
        action="store_true",
        help="continue the identical run, using its own checkpoints",
    )
    mode.add_argument(
        "--verify",
        action="store_true",
        help="verify all evidence and exported maps of the closed run",
    )
    mode.add_argument("--status", action="store_true", help="inspect a running or stopped job")
    mode.add_argument(
        "--plan", action="store_true", help="print order and permitted face alphabets"
    )
    mode.add_argument(
        "--links", action="store_true", help="derive vertex words for one pass without searching"
    )
    a = p.parse_args()
    if a.workers <= 0:
        p.error("workers must be positive")
    stages = plan(a.selection)
    if a.seconds is not None and (
        not 0 < a.seconds < float("inf")
        or stages[-1] in ODD
        or a.selection == "all"
        or a.verify
        or a.status
        or a.plan
        or a.links
    ):
        p.error("--seconds needs a positive finite budget and one disk pass")
    root = a.output.resolve()
    if a.plan:
        print(
            json.dumps(
                [
                    dict(stage=label(s), face_sizes=sizes(s))
                    if s != BRIDGE
                    else dict(stage=BRIDGE, purpose="prove odd-face exclusions for 10 and 8")
                    for s in stages
                ],
                indent=2,
            )
        )
        return 0
    if a.links:
        if a.selection == "all":
            p.error("--links expects one pass")
        n = int(a.selection)
        if n in ODD:
            from .marked import audit_domain

            data = audit_domain(n)
            words = data["retained"]
        else:
            from .disk import link_domain

            data = link_domain(n)
            words = data["links"]
        verify.check_words(n, data)
        print(
            json.dumps(
                dict(
                    pass_number=n,
                    face_sizes=sizes(n),
                    links=words,
                    marked_links=[w for w in words if n in w],
                )
            )
        )
        return 0
    if a.status:
        print(json.dumps(status(root), indent=2))
        return 0
    if not (a.resume or a.verify):
        if root.exists() and any(p.name != ".lock" for p in root.iterdir()):
            p.error("Choose an empty output root or explicitly use --resume for the same run")
        root.mkdir(parents=True, exist_ok=True)
    with (root / ".lock").open("rb" if a.verify or a.resume else "a+b") as lock:
        fcntl.flock(lock, (fcntl.LOCK_SH if a.verify else fcntl.LOCK_EX) | fcntl.LOCK_NB)
        return execute(a, root, stages)


def main():
    try:
        return _run()
    except ModuleNotFoundError as exc:
        if exc.name != "flint":
            raise
        print(
            "This command uses marked-face proofs and requires python-flint. "
            "Install it with 'python -m pip install python-flint==0.9.0'.",
            file=sys.stderr,
        )
        return 1
    except (
        OSError,
        ValueError,
        KeyError,
        TypeError,
        ArithmeticError,
        ImportError,
        RuntimeError,
        sqlite3.Error,
        subprocess.CalledProcessError,
    ) as exc:
        print(f"Census stopped: {exc}", file=sys.stderr)
        return 1
