"""Maximal parquet fans outside the four infinite series from all sixty chamber words.

Assume the planar dictionary, the reduction for the four infinite series
and the large constant facet theorem with its cap completions. Use the
ordinary local refinement and separation lemmas, angular uniqueness,
equilibrium, and the strict/weak link obstructions described in lib/geometry.md.
The exceptional mixed case is computed. No classification is input.

A digit is the denominator of a node sector, with ':' for 10. Angles
and spherical excess are in units of pi/180. Keep assertions enabled.
"""

import argparse, os, sys, time
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from itertools import product
from pathlib import Path
from tempfile import TemporaryDirectory

if not __debug__:
    raise RuntimeError("Keep assertions enabled")
for name in ("VECLIB_MAXIMUM_THREADS", "OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[name] = "1"


def decode(w):
    return tuple(ord(c) - 48 for c in w)


def orbit(w):
    return {s[i:] + s[:i] for s in (w, w[::-1]) for i in range(len(w))}


def polar(w):
    return [180 - 360 // k for k in decode(w)]


def admissible(w):
    a = polar(w)
    return 2 * max(a) < sum(a) < 360


def area(w):
    return 360 - sum(polar(w))


def excess(w):
    return area(w) - 12 * w.count("5")


def charge(w):
    return excess(w) - 15 * w.count("8") - 6 * w.count(":")


words = sorted("".join(w) for m in (3, 4, 5) for w in product("34568:", repeat=m) if admissible(w))
reps = {min(orbit(w)) for w in words}
assert len(words) == 261 and len(reps) == 60


def list_words():
    """Print the full local menu. This part only needs integer arithmetic."""
    for size in (3, 4, 5):
        group = sorted(w for w in reps if len(w) == size)
        count = sum(len(orbit(w)) for w in group)
        print(f"{size} sides, {len(group)} words, {count} readings")
        print(" ".join(w.replace(":", "(10)") for w in group))


if __name__ == "__main__" and sys.argv[1:] == ["--words"]:
    list_words()
    sys.exit()

LIB = Path(__file__).resolve().parent / "lib"
sys.path.insert(0, str(LIB / "ordinary"))
import inventory as inv, search, stage, judge, frontier, tables

(first,) = [w for w in reps if charge(w) < 0]
assert first == "558" and all(charge(w) % 30 == 0 and area(w) >= 6 for w in reps)

# Partition the work. The first job precedes the bound on N5, since 558
# alone has negative charge. The labels here specify priorities only.
late = ["46:", "468", "456", "466", "566"]
tri = sorted((w for w in reps - {first} - set(late) if len(w) == 3), key=lambda w: (-area(w), w))
early = tri + ["3338", "333:", "334:", "3348", "3454"]
high = ["3438", "343:"]
order = [first] + early + ["3445"] + late[:-1] + high + late[-1:]
priority = {w: i for i, root in enumerate(order) for w in orbit(root)}
assert len(order) == len(set(order)) and set(order) <= reps
assert priority["3445"] == 34  # the conditional position used by local.hpp

# Dispatch order is independent of priority. Group the two special jobs last.
jobs = [(-1, first)]
jobs += [(n, w) for n in range(13) for w in early[:-1] + high if w.count("5") <= n]
jobs += [(n, "3454") for n in range(1, 13)] + [(12, "3445")]


def menu(n, root):
    """Representatives at a prefix root, before the local geometry tests."""
    if (n, root) not in jobs:
        raise ValueError((n, root))
    if n == -1:
        return set(reps)
    earlier = set(order[: priority[root]])
    if n < 12:
        earlier.discard("3445")
    return {
        w
        for w in reps - earlier
        if w.count("5") <= n
        and excess(w) <= 720 - 60 * n
        and (n <= 10 or "8" not in w)
        and (n <= 11 or ":" not in w)
    }


def residual(n, free=False):
    """Menu for the main search. Leave its ordinary area tests to the worker."""
    if type(n) is not int or n not in range(13):
        raise ValueError(n)
    bank = reps - {first} - set(early)
    if n == 12:
        bank = {w for w in bank if excess(w) == 0 and w != "3445"}
    if free:
        bank = {w for w in bank if len(w) > 3} - set(high)
    return sorted(w for w in bank if w.count("5") <= n)


def coverage():
    """Remove roots in priority order, checking all intermediate menus."""
    assert len(set(jobs)) == len(jobs) == 439 and menu(-1, first) == reps
    assert {w for w in residual(11) if len(w) == 3} == set(late)
    for n in range(13):
        bank = {
            w
            for w in reps - {first}
            if w.count("5") <= n
            and excess(w) <= 720 - 60 * n
            and (n <= 10 or "8" not in w)
            and (n <= 11 or ":" not in w)
        }
        for root in order[1:]:
            if root == late[0]:
                assert bank <= set(residual(n))
                if n == 12:
                    assert all("4" not in w for w in bank)
            if root == late[-1]:
                # The pivot branch omits 8 and 10 when 566 is the only triangle.
                assert all(not set(w) & set("8:") for w in bank)
            if root not in bank or (root == "3445" and n < 12):
                continue
            if root not in late:
                assert menu(n, root) == bank
            bank.remove(root)
        assert bank <= set(residual(n, free=True))


def plan():
    """For each number of C5 nodes, cover the cases with and without triangles."""
    for n in range(13):
        yield "free", n
        # These variants differ only in the pivot or optional-diagonal test.
        variant = {0: "triangle", 1: "triangle", 9: "support", 10: "pivot", 11: "pivot"}
        yield variant.get(n, "split"), n


def prepare(root):
    """Derive all jobs from the polar inequalities, including the two cases without pentagons."""
    coverage()
    counts = Counter(map(len, reps))
    print("Polar words by size", dict(sorted(counts.items())), flush=True)
    assert counts == {3: 34, 4: 23, 5: 3}
    tables.separation(words)
    tables.check_base(reps)
    tables.prepare(root / "early", words, priority, jobs)
    inv.kit.configure(residual, late)
    for variant, n in plan():
        inv.prepare(root / f"{variant}-{n}", variant, n)
    return ["early", *inv.BASE, *(f"{b}-{n}" for b, n in plan())]


def grow(folder, workers):
    """Complete each queued prefix exactly once. No prior answer is read."""
    if folder.name in inv.BASE:
        inv.base_job(folder, folder.name, regrow=(folder / "audit.json").exists())
    elif not search.run(folder, workers, 6200):
        raise RuntimeError(f"Unfinished disk search in {folder}")


def screen(folder, workers, pool, links):
    """Keep every map surviving balance, interval and exact metric tests."""
    maps, good, pending = stage.prepare(folder, pool=pool)
    intervals = stage.screen(folder, pending, workers, links, deep=True)
    live = {k: c for k, c in good.items() if not intervals.get(k, {}).get("excluded")}
    inv.dump(folder / "screened.json", dict(maps=len(maps), positive=len(good), live=live))
    stalled = {k: c for k, c in live.items() if k in pending}
    proofs = judge.metrics(folder / "stalls.json", stalled, intervals, pool, None, False)
    assert proofs.keys() == stalled.keys()
    assert all(pool.map(frontier.check, ((c, proofs[k]) for k, c in stalled.items()), chunksize=16))


def schedule(root, names, collect):
    """In a distributed run the 26 large ledgers arrive in arbitrary order."""
    pending = list(names)
    while pending:
        for name in pending[:]:
            if collect and name not in (*inv.BASE, "early") and not (root / name / "done.json").exists():
                continue
            pending.remove(name)
            yield name
        if pending:
            time.sleep(2)


def enumerate_maxima(run, workers, mode):
    import mixed
    from lib import fans

    names = prepare(run / "jobs")
    if mode == "prepare":
        return
    # Three independent reductions outside the ordinary node dictionary.
    initial = mixed.run(run / "mixed.json")
    initial.update(fans.certified_models("cap-"))
    initial.update(fans.series_coarsenings())
    assert len(set(initial.values())) == len(initial)
    with TemporaryDirectory() as tmp, ProcessPoolExecutor(workers) as pool:
        links, match = Path(tmp) / "links", Path(tmp) / "match"
        stage.polar.compile_links(links)
        for name in schedule(run / "jobs", names, mode == "collect"):
            folder = run / "jobs" / name
            grow(folder, workers)
            screen(folder, workers, pool, links)
        # Include all early closures before any final decision on maximality.
        cases, proof, seeds, log, origins = frontier.gather(run, names, initial)
        frontier.build_match(match)
        new, decisions = frontier.classify(cases, proof, seeds, origins, match, pool)
    final = frontier.verify(cases, proof, new, decisions, workers)
    frontier.emit(run / "final", final, proof, new, decisions, log, False)
    print(len(final), "maximal fans outside the infinite series in", run / "final/fans.json")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__, epilog="Use --words alone to list the sixty words.")
    parser.add_argument("directory", type=Path, help="fresh work directory, or resume the same computation")
    parser.add_argument("-j", type=int, default=4, help="worker count")
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument(
        "--prepare",
        dest="mode",
        action="store_const",
        const="prepare",
        help="only prepare portable growth jobs",
    )
    mode.add_argument(
        "--collect",
        dest="mode",
        action="store_const",
        const="collect",
        help="wait for the 26 distributed jobs as they arrive",
    )
    args = parser.parse_args()
    if args.j < 1:
        parser.error("choose a positive number of workers")
    start = time.monotonic()
    enumerate_maxima(args.directory.resolve(), args.j, args.mode)
    print("Elapsed seconds", round(time.monotonic() - start, 1))
