"""Filter one pass or a full verified Census, in canonical parent order."""

import argparse
import fcntl
import json
import os
import platform
import signal
import sqlite3
import subprocess
import uuid
from contextlib import closing, contextmanager
from functools import cache
from importlib.metadata import PackageNotFoundError, version
from pathlib import Path

from . import journal
from .journal import STAGES

PASSES = (11, 9, 7, 10, 8, 6, 5, 4, 3)


def evaluate(stage, faces):
    """Return only the evidence needed for this decision."""
    try:
        result = DECIDE[stage](faces)
    except ArithmeticError:
        return dict(excluded=False, reason="arithmetic_inconclusive")
    if type(result.get("excluded")) is not bool or not isinstance(result.get("reason"), str):
        raise ValueError("Invalid geometric verdict")
    if not result["excluded"]:
        return dict(excluded=False, reason=result["reason"])
    if stage == "F":
        if result["check"]["excluded"] is not True:
            raise ValueError("Missing standard contradiction")
        return result
    if stage == "FE":
        if not result.get("routes") or not result.get("input_sha256"):
            raise ValueError("Missing FE evidence")
        return result
    if not result.get("certificate"):
        raise ValueError("Missing FDE certificate")
    return dict(excluded=True, reason=result["reason"], certificate=result["certificate"])


def reproduce(stage, faces, verdict):
    if verdict.get("excluded") is not True:
        return False
    proof = verdict["certificate"] if stage == "FDE" else verdict
    return REPLAY[stage](faces, proof)


# F. Each order contains exactly the same eight necessary conditions.
TESTS = ("gram", "bins256", "linear", "psd", "rank", "propagation", "stars", "bins1024")
ORDERS = {
    10: "gram bins256 rank stars propagation linear psd bins1024".split(),
    6: "gram bins256 stars rank psd bins1024 linear propagation".split(),
    5: "gram bins256 stars rank linear propagation bins1024 psd".split(),
}


def evaluate_f(faces):
    order = ORDERS.get(max(map(len, faces)), TESTS)
    if len(order) != len(TESTS) or set(order) != set(TESTS):
        raise ValueError("F order must test every predicate exactly once")
    for name in order:
        check = test_f(name, faces)
        if check["excluded"]:
            reason = check.get("kind") or check.get("reason") or name
            return dict(excluded=True, reason=reason, stage=name, check=check)
    return dict(excluded=False, reason="undecided")


@cache
def fold_cover(bins):
    from .folds import FoldCover

    return FoldCover(bins)


@cache
def numerical_tests():
    from . import placement, proposals

    return {
        "linear": proposals.linear,
        "psd": proposals.psd,
        "rank": proposals.check,
        "propagation": placement.face_seed,
        "stars": placement.fan_seeds,
    }


def test_f(name, faces):
    """Only discovery and placement use floating-point proposals."""
    try:
        if name == "gram":
            from . import folds

            return folds.check(faces)
        if name in ("bins256", "bins1024"):
            return fold_cover(256 if name == "bins256" else 1024).check(faces)
        import numpy as np

        try:
            with np.errstate(over="ignore", divide="ignore", invalid="ignore"):
                return numerical_tests()[name](faces)
        except np.linalg.LinAlgError:
            return dict(excluded=False, reason="arithmetic_inconclusive", filtering_complete=False)
    except ArithmeticError:
        return dict(excluded=False, reason="arithmetic_inconclusive", filtering_complete=False)


def replay_f(faces, receipt):
    """Check the saved integer witnesses, or rerun the indicated obstruction."""
    from . import certificates, folds

    name = receipt["stage"]
    check = receipt["check"]
    if (
        name not in TESTS
        or check.get("excluded") is not True
        or (check.get("kind") or check.get("reason") or name) != receipt["reason"]
    ):
        return False
    if name in ("linear", "psd"):
        verify = certificates.verify_linear if name == "linear" else certificates.verify_psd
        gap = verify(faces, check["certificate"])
        return gap is not None and gap == check["verification"]
    if name == "rank":
        proof = check["certificate"]
        return (
            proof["format"] == "forced-distance-minor-1"
            and proof["kind"] == check["kind"]
            and certificates.verify(faces, proof)
        )
    if name == "gram":
        return folds.reference(faces) == check
    return test_f(name, faces) == check


# FE. Local stars, coupled belts and hinge covers.
def evaluate_fe(faces):
    """Use a fixed Arb precision for reproducible, process-local geometric decisions."""
    from flint import ctx

    from .certificates import fingerprint

    try:
        with ctx.workprec(120):
            return _check_stars(faces)
    except ArithmeticError as exc:
        # A missing enclosure cannot prove nonexistence. Native/parsing
        # failures propagate to the driver and may never become exclusions.
        return dict(
            excluded=False,
            reason="arithmetic_inconclusive",
            method="first-emptiness-v2.1",
            input_sha256=fingerprint(faces),
            routes={},
            detail=str(exc),
        )


def _check_stars(faces):
    """An exclusion requires a fully disproved geometric subsystem."""
    from . import belts, panels, stars
    from .certificates import fingerprint

    if not faces or any(
        not 3 <= len(f) <= 11
        or len(f) != len(set(f))
        or any(type(v) is not int or v < 0 for v in f)
        for f in faces
    ):
        raise ValueError(
            "FE expects polygon face cycles with sizes 3 through 11 and distinct integer labels"
        )
    ident = fingerprint(faces)
    reports = {}

    def result(excluded, reason):
        return dict(
            excluded=excluded,
            reason=reason,
            method="first-emptiness-v2.1",
            input_sha256=ident,
            routes=reports,
        )

    try:
        links = stars.map_stars(faces)
    except ValueError as exc:
        return result(False, "unsupported_vertex_links_" + str(exc).replace(" ", "_"))

    report = stars.check_fragments(links)
    if report["status"] == "empty":
        reports["fragments"] = report
        return result(True, report["method"])
    reports["fragments"] = {key: report[key] for key in ("status", "domain_updates")}

    quick = stars.check_network(faces, grids=(128,), budgets=(24,))
    reports["quick_shared_stars"] = quick
    if quick["excluded"]:
        return result(True, quick["reason"])
    report = belts.check_belts(faces, links)
    reports["coupled_belts"] = report
    if report["excluded"]:
        return result(True, report["reason"])
    report = belts.check_folded(faces)
    reports["folded_polygon_belt"] = report
    if report["excluded"]:
        return result(True, report["reason"])
    report = panels.check(faces)
    reports["panels_and_mirrors"] = report
    if report["excluded"]:
        return result(True, report["reason"])
    final = stars.check_network(faces, pins=report.get("hinge_pins", []))
    reports["shared_star_network"] = final
    return result(final["excluded"], final["reason"] if final["excluded"] else "undecided")


def replay_fe(faces, receipt):
    """Recompute a recorded exclusion on the bound face cycles."""
    from .certificates import fingerprint

    if not isinstance(receipt, dict) or receipt.get("excluded") is not True:
        return False
    if receipt.get("input_sha256") != fingerprint(faces):
        return False
    actual = evaluate_fe(faces)
    return actual["excluded"] and json.loads(json.dumps(actual)) == json.loads(json.dumps(receipt))


# FDE. Distance completion, refined panels and symbolic hinge charts.
def evaluate_fde(faces):
    """An unresolved branch or an arithmetic failure cannot exclude a map."""
    from . import completion, symbolic

    faces = tuple(tuple(face) for face in faces)
    if not faces or any(
        not 3 <= len(f) <= 11 or len(set(f)) != len(f) or any(type(v) is not int for v in f)
        for f in faces
    ):
        raise ValueError("expected simple polygon cycles of sizes 3 through 11")
    try:
        panels = completion.evaluate(faces)
        if panels["excluded"]:
            return panels
        charts = symbolic.evaluate(faces)
    except ArithmeticError:
        return dict(excluded=False, reason="arithmetic_inconclusive", certificate=None)

    return dict(
        excluded=charts["excluded"],
        reason=charts["reason"] if charts["excluded"] else "cover_inconclusive",
        certificate=charts.get("certificate"),
        refined_charts={k: v for k, v in panels.items() if k != "certificate"},
        symbolic_charts={k: v for k, v in charts.items() if k != "certificate"},
    )


def replay_fde(faces, proof):
    """Reconstruct the recorded geometric exclusion from the bound input."""
    from . import completion, symbolic

    if not isinstance(proof, dict):
        return False
    try:
        if proof.get("format") == completion.FORMAT:
            return completion.replay(faces, proof)
        if proof.get("format") in symbolic.VERSIONS:
            return symbolic.replay(faces, proof)
        return False
    except (ArithmeticError, KeyError, IndexError, TypeError, ValueError):
        return False


DECIDE = {"F": evaluate_f, "FE": evaluate_fe, "FDE": evaluate_fde}
REPLAY = {"F": replay_f, "FE": replay_fe, "FDE": replay_fde}


def prewarm(stage):
    """Build each kernel before dispatching the stage to parallel workers."""
    if stage == "F":
        from . import certificates, folds

        folds.native()
        certificates.native()
    elif stage == "FE":
        from . import panels, stars

        for kind in ("panel", "mirror"):
            panels.native(kind)
        for bins in stars.GRIDS:
            stars.native(bins)
    elif stage == "FDE":
        from . import panels, symbolic

        panels.native("panel")
        symbolic.native()


def runtime(stage, replay=None):
    """Bind the tools used for an active stage or its requested checks."""
    tools = dict(os=platform.system(), arch=platform.machine(), python=platform.python_version())
    packages = []
    compiler = True
    if stage == "F":
        if replay is None or replay & {"stars", "propagation"}:
            packages.extend(("numpy", "scipy"))
        if replay is None:
            packages.append("clarabel")
        else:
            compiler = bool(replay & {"stars", "propagation", "rank"})
    else:
        packages.append("python-flint")
    for package in packages:
        try:
            tools[package] = version(package)
        except PackageNotFoundError:
            raise ValueError(f"Stage {stage} requires {package}. See requirements.txt.") from None
    if stage != "F":
        import flint

        tools["flint"] = flint.__FLINT_VERSION__
    if compiler:
        command = [os.environ.get("CXX", "c++"), "--version"]
        tools["compiler"] = subprocess.check_output(command, text=True).splitlines()[0]
    return tools


# Run control. Published stages are read from the journal without loading their solvers.
def workers():
    return (
        len(os.sched_getaffinity(0)) if hasattr(os, "sched_getaffinity") else (os.cpu_count() or 1)
    )


@contextmanager
def lock(path, readonly):
    with path.open("rb" if readonly else "a+b") as f:
        try:
            fcntl.flock(f, (fcntl.LOCK_SH if readonly else fcntl.LOCK_EX) | fcntl.LOCK_NB)
        except BlockingIOError:
            raise ValueError(f"Another job is writing {path.parent}") from None
        yield


def summary(db, out, verify=False):
    info = journal.status(db)
    info["stages"] = {s: t for s, t in info["stages"].items() if t["published"]}
    info["version"] = journal.VERSION
    info["completed_through"] = next(
        (s for s in reversed(STAGES) if info["stages"].get(s, {}).get("published")), None
    )
    info["complete"] = info["completed_through"] == "FDE"
    if verify:
        if journal.read(out / "summary.json") != info:
            raise ValueError("Published summary differs from journal")
    else:
        journal.save(out / "summary.json", info)
    return info


def execute(db, args, folder, out, manifest):
    audit = args.verify or args.replay
    cfg = journal.settings(db)
    if (
        cfg["version"] != journal.VERSION
        or cfg["source"] != manifest
        or cfg["files"] != journal.sources()
    ):
        raise ValueError(
            "Code, Census run or catalogue changed. Use the matching input and release."
        )
    n = args.n
    total, sha = manifest["records"], manifest["sha256"]
    info = journal.status(db)
    through = args.through
    if not through:
        through = (
            next((s for s in reversed(STAGES) if info["stages"].get(s, {}).get("published")), None)
            if audit
            else "FDE"
        )
    if not through:
        raise ValueError("No published stages to check")
    replays = expected = 0
    for s in STAGES:
        source = journal.parent(folder, out, n, s)
        if audit:
            status = info["stages"].get(s)
            if not status or not status["published"] or total != status["parents"]:
                raise ValueError(f"Incomplete or inconsistent {n}{s}")
            total, sha, reasons = journal.publish(
                db, source, journal.catalogue(out, n, s), n, s, sha, verify=True
            )
            if journal.read(out / f"{n}{s}.json") != journal.report(db, s, reasons):
                raise ValueError(f"Published report differs from journal for {n}{s}")
            if args.replay:
                tests = journal.rejection_types(db, s, args.replay)
                count = 0
                if tests:
                    journal.bind_runtime(db, s, runtime(s, tests), replay=True)
                    count = journal.replays(db, s, source, n, args.workers, args.replay, reproduce)
                if args.replay == "all" and count != status["excluded"]:
                    raise ValueError("Incomplete exclusion replay")
                replays += count
                expected += status["excluded"]
                print(f"{n}{s}  reproduced {count:,} exclusions")
            else:
                print(f"{n}{s}  verified {total:,} survivors")
        else:
            done = info["stages"].get(s, {}).get("processed", 0)
            if done < total:
                journal.bind_runtime(db, s, runtime(s))
                prewarm(s)
            total, sha = journal.run_stage(
                db, source, out, n, s, total, sha, args.workers, evaluate
            )
            if journal.sources() != cfg["files"]:
                raise ValueError("Filter source changed during the run")
            summary(db, out)
        if s == through:
            break
    if args.replay and replays != (expected if args.replay == "all" else 1):
        raise ValueError("Expected exclusion not found")
    result = summary(db, out, verify=audit)
    if not audit:
        print(json.dumps(result, indent=2))


def run(args):
    if args.status:
        path = (args.output / "filter.sqlite").resolve()
        with closing(sqlite3.connect(path.as_uri() + "?mode=ro", uri=True)) as db:
            data = journal.status(db)
            if data["pass_number"] != args.n:
                raise ValueError("Wrong pass for this journal")
            print(json.dumps(data, indent=2))
        return
    folder = journal.resolve(args.input, args.n)
    manifest = journal.bind(folder, args.n)
    out = args.output.expanduser().resolve()
    if out == folder.parent or out.is_relative_to(folder) or folder.is_relative_to(out):
        raise ValueError("Keep Filter output separate from Census data")
    print(f"Pass {args.n}  {manifest['records']:,} candidates  {out}")
    audit = bool(args.verify or args.replay)
    database = out / "filter.sqlite"
    if args.resume or audit:
        if not database.is_file():
            raise ValueError("No matching journal. Start with a clean output directory.")
    else:
        if out.exists() and any(
            p.name != "run.lock" and not p.name.startswith(".filter-init-") for p in out.iterdir()
        ):
            raise ValueError("Output must be empty. Use --resume for the same run.")
        out.mkdir(parents=True, exist_ok=True)
    with lock(out / "run.lock", audit):
        if not (args.resume or audit):
            if database.exists():
                raise ValueError("Journal already exists")
            cfg = dict(
                version=journal.VERSION,
                run_id=str(uuid.uuid4()),
                source=manifest,
                files=journal.sources(),
                runtime={"F": runtime("F")},
                order=list(ORDERS.get(args.n, TESTS)),
            )
            # Never expose a partially initialized database as resumable.
            pending = out / (".filter-init-" + cfg["run_id"])
            with closing(sqlite3.connect(pending)) as fresh:
                journal.init(fresh, cfg)
            pending.replace(database)
        with closing(
            sqlite3.connect(database.as_uri() + ("?mode=ro" if audit else "?mode=rwc"), uri=True)
        ) as db:
            if not audit:
                db.execute("PRAGMA synchronous=NORMAL")
                db.execute("PRAGMA cache_size=-65536")
            try:
                execute(db, args, folder, out, manifest)
            except BaseException:
                db.rollback()
                raise


def main():
    p = argparse.ArgumentParser(prog="filter", description=__doc__)
    p.add_argument("--version", action="version", version="SRP Filter " + journal.VERSION)
    p.add_argument("n", choices=["all", *map(str, PASSES)], metavar="N|all")
    p.add_argument("--input", type=Path, help="Census 2.0 run root or a verified pass directory")
    p.add_argument(
        "--output", type=Path, required=True, help="output pass directory, or root for all passes"
    )
    p.add_argument("--through", choices=STAGES, help="last stage to publish, default FDE")
    p.add_argument("--workers", type=int, default=workers())
    group = p.add_mutually_exclusive_group()
    group.add_argument("--resume", action="store_true", help="continue the same Filter run")
    group.add_argument("--status", action="store_true", help="read progress from --output")
    group.add_argument(
        "--verify",
        action="store_true",
        help="audit parent order, stage digests, labels and exclusions",
    )
    group.add_argument(
        "--replay", metavar="ID|all", help="reproduce a geometric rejection or all of them"
    )
    args = p.parse_args()
    if not __debug__:
        p.error("Run with Python assertions enabled")
    if not args.status and not args.input:
        p.error("Provide a verified Census with --input")
    if args.workers <= 0:
        p.error("Choose a positive worker count")
    if args.n == "all" and (args.through or args.replay not in (None, "all")):
        p.error("Select an individual pass to use --through or replay an individual rejection")
    if (
        args.replay is not None
        and args.replay != "all"
        and (len(args.replay) != 64 or not set(args.replay) <= set("0123456789abcdef"))
    ):
        p.error("Choose an entire canonical ID or all")

    def stop(*_):
        raise KeyboardInterrupt

    signal.signal(signal.SIGTERM, stop)
    try:
        if args.n == "all":
            all_passes(args)
        else:
            args.n = int(args.n)
            run(args)
    except KeyboardInterrupt:
        p.exit(130, "Stopped. Committed batches are preserved.\n")
    except (
        OSError,
        KeyError,
        ValueError,
        RuntimeError,
        sqlite3.Error,
        ImportError,
        subprocess.SubprocessError,
    ) as exc:
        p.exit(1, f"Filter stopped: {exc}\n")


def all_passes(args):
    """Apply the same single-pass driver to each pass, with an aggregate receipt."""
    out = args.output.expanduser().resolve()
    if args.status:
        if not (out / "selection.json").is_file():
            raise ValueError("No nine-pass run here")
        for n in PASSES:
            folder = out / f"pass-{n:02}"
            if (folder / "filter.sqlite").exists():
                run(argparse.Namespace(**(vars(args) | dict(n=n, output=folder))))
            else:
                print(f"Pass {n} has not started")
        return
    source = args.input.expanduser().resolve()
    if out.is_relative_to(source) or source.is_relative_to(out):
        raise ValueError("Keep the Census and Filter roots separate")
    audit = args.verify or args.replay
    if args.resume or audit:
        if not (out / "selection.json").exists():
            raise ValueError("Missing nine-pass journal")
    elif out.exists() and any(out.iterdir()):
        raise ValueError("Choose an empty output or use --resume")
    out.mkdir(parents=True, exist_ok=True)
    with lock(out / "sequence.lock", bool(audit)):
        census = journal.read(source / "run.json")
        complete = journal.read(source / "complete.json")
        if (
            census["run_id"] != complete["run_id"]
            or census["plan"] != complete["plan"]
            or tuple(n for n in census["plan"] if n != "ambient") != PASSES
        ):
            raise ValueError("Expected a completed nine-pass Census")
        records = {}
        for n in PASSES:
            part = f"pass-{n:02}"
            records[part] = journal.bind(source / part, n)
            if records[part]["receipt_sha256"] != complete["receipts"][part]:
                raise ValueError(f"Changed receipt for {part}")
        selection = dict(
            filter=journal.VERSION,
            files=journal.sources(),
            passes=list(PASSES),
            inputs=records,
            census=census["run_id"],
            orders={str(n): order for n, order in ORDERS.items()},
        )
        frozen = bool(audit or (out / "complete.json").exists())
        if args.resume or audit:
            if journal.read(out / "selection.json") != selection:
                raise ValueError("Census or Filter changed")
        elif (out / "selection.json").exists():
            raise ValueError("Another writer initialized this run")
        else:
            journal.save(out / "selection.json", selection)
        reports = {}
        for n in PASSES:
            folder = out / f"pass-{n:02}"
            options = argparse.Namespace(**(vars(args) | dict(n=n, output=folder, input=source)))
            if not frozen:
                options.resume = (folder / "filter.sqlite").is_file()
                run(options)
            options.resume = False
            options.verify = not bool(options.replay)
            run(options)
            data = journal.read(folder / "summary.json")
            if not data["complete"] or journal.sources() != selection["files"]:
                raise ValueError(f"Incomplete pass or code changed in pass {n}")
            reports[str(n)] = dict(
                run_id=data["run_id"],
                summary_sha256=journal.sha(folder / "summary.json"),
                counts={s: data["stages"][s]["retained"] for s in STAGES},
            )
        totals = {s: sum(r["counts"][s] for r in reports.values()) for s in STAGES}
        receipt = dict(
            selection=journal.sha(out / "selection.json"), reports=reports, totals=totals
        )
        if frozen:
            if journal.read(out / "complete.json") != receipt:
                raise ValueError("Nine-pass report changed")
        else:
            journal.save(out / "complete.json", receipt)
        print("All nine passes verified.", totals)
