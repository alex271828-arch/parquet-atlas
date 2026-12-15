"""Enumerate the B pass by angular bases, inverse reductions and opening orbits.

Only the residual words are inputs. The large-face lemmas and reduction
hypotheses are specified in the proof note. The two C++ searches construct
only bases with no angle label above six.
"""

from collections import Counter
import csv
import gzip
from hashlib import sha256
import json
from multiprocessing import get_context
from pathlib import Path
from tempfile import TemporaryDirectory

import angular
import b_inverse
from b_inverse import _maps, _record, _summary, branch
import domains
import links
import phase
import reduction
from reduction import CoreTopology, base, fans_of, load_maps
import screening


def alphabet():
    with (Path(__file__).resolve().parent / "input/order.tsv").open(encoding="ascii", newline="") as f:
        passes = {
            r["pass_id"]: tuple(map(int, r["word"].split())) for r in csv.DictReader(f, delimiter="\t")
        }
    words = {w for name, w in passes.items() if int(name[:2]) >= 17}
    if passes.get("17-B") != (3, 6, 6, 6, 6) or words != {
        (3, 6, 6, 6, 6),
        (3, 6, 3, 6),
        (3, 3, 6, 6),
        *((k,) * k for k in (3, 4, 5, 6, 8, 10, 12, 16, 20)),
    }:
        raise ValueError("Expected the residual alphabet beginning at B")
    return sorted("".join(map(str, w)) for w in words if max(w) <= 6)


def seven_menu():
    stars = sorted(angular.link_words())
    rings = []
    for word, ring in angular._collars(stars, alphabet()):
        if not angular._reduced(word, ring):
            continue
        # No edge of an angular base has four 120-degree sectors.
        if any(a[0] == b[0] == a[1] == b[-1] == "6" for a, b in zip(ring, ring[1:] + ring[:1])):
            continue
        rings.append(ring)
    live, trace = angular._propagate(stars, rings)

    def other(r):
        return len(r) < 5 or r[0][0] == "5"

    rows = sorted(live, key=lambda r: (other(r), -len(r), *angular._order(r)))
    h = sum(len(r) == 6 for r in rows)
    n = sum(not other(r) for r in rows)
    if not 3 <= h < n or any(len(r) != 6 for r in rows[:h]):
        raise ValueError("Expected a block of hexagonal collars")
    # Defer three expensive H roots. They remain available in the second
    # search. No existing B is allowed there, so a future B has to be marked.
    rows = rows[: h - 3] + rows[h:n] + rows[h - 3 : h] + rows[n:]
    info = dict(
        stars=len(stars),
        raw=len(rings),
        iterations=trace,
        retained=len(rows),
        roots=n,
        ordered=n - 3,
        by_word=Counter("".join(s[0] for s in r) for r in rows),
    )
    return stars, rows, [live[r] for r in rows], info


def markings(table, stars):
    """Mark a triangular-grid face becoming B and exempt one acute corner.

    At most one old 3 survives. If all are cut, any exemption covers
    that possibility. At a 355 site the partner test can wait.
    """
    lines = table.splitlines()
    n, m = map(int, lines[0].split())
    labels = {"33333": 6, "3535": 5, "3434": 4, "3333": 3, "355": 1}
    seen = set()
    for line in lines[3 + n : 3 + n + m]:
        q, z, size, *rest = map(int, line.split())
        if q in seen:
            continue
        seen.add(q)
        corners = [stars[i] for i in rest[:-2:2]]
        if corners[0][0] in "45":
            continue
        acute = [i for i, x in enumerate(corners) if x[0] == "3"]
        # At this one symmetric triangle all three choices are rotations.
        for left in acute[:1] if corners == ["3535"] * 3 else acute:
            required = [
                labels.get(x, 0) if i in acute and i != left else 0 for i, x in enumerate(corners)
            ]
            if all(required[i] or i == left for i in acute):
                yield [q, size, *required, *corners]


def tables(stars, rings, cells, info, path):
    """Split a single generated table into a least-collar and a marked part."""
    domains.write_inputs(path, stars, rings, cells)
    rows = (path / "table").read_bytes().splitlines()
    n, m = map(int, rows[0].split())
    split = info["ordered"]
    rest = []
    for j in range(n + 3, n + 3 + m):
        line = rows[j]
        i = int(line.split(b" ", 1)[0])
        if i >= info["roots"]:
            # This collar may be present but is never an initial B or H.
            if not line.endswith(b" 1 1"):
                raise ValueError("Malformed collar flags")
            rows[j] = line[:-1] + b"0"
        if i >= split:
            rest.append(str(i - split).encode() + b" " + rows[j].split(b" ", 1)[1])
    ordered = b"\n".join(rows) + b"\n"
    marked = (
        b"\n".join([f"{n} {len(rest)}".encode(), *rows[1 : n + 3], *rest, *rows[n + 3 + m :]]) + b"\n"
    )
    cuts = list(markings(marked, stars))
    # None of the old B collars can remain in the second part.
    if any(len(r) == 5 and r[0][0] != "5" for r in rings[split:]) or not cuts:
        raise ValueError("Incomplete split of the seven-word menu")
    marks = "".join(" ".join(map(str, row)) + "\n" for row in cuts).encode("ascii")
    return (path / "pins").read_bytes(), (
        ("ordered", split, ordered, None),
        ("marked", len(cuts), marked, marks),
    )


def unmark(lines, stars, table, marks, counts, pool):
    """Check the rooting rules before taking the union up to reflection."""
    rows = table.splitlines()
    n, m = map(int, rows[0].split())
    owners, preferred = {}, {}
    for line in rows[3 + n : 3 + n + m]:
        family, z, k, *rest = map(int, line.split())
        face = tuple(rest[:-2:2])
        if len(face) != k or owners.setdefault(face, family) != family:
            raise ValueError("Ambiguous directed collar")
        preferred.setdefault(family, face)
    expected = Counter()
    if marks is None:
        expected.update(counts)
    else:
        for i, row in enumerate(marks.splitlines()):
            # Different exempt corners can give the same marked face.
            expected[int(row.split()[0])] += counts[i]
    actual = Counter()
    codes = set()
    for code, faces, d in pool.imap(
        angular._unmark, ((line, stars, 6) for line in lines), chunksize=64
    ):
        ids = [owners[f] for f in faces]
        root = ids[0]
        if (
            not 0 <= d <= 12
            or root not in expected
            or preferred[root] != faces[0]
            or (marks is None and min(ids) != root)
        ):
            raise ValueError("Incorrect root, face reading or residual charge")
        actual[root] += 1
        codes.add(code)
    if actual != expected:
        raise ValueError("Wrong multiplicity of a rooted collar")
    return codes


def seven_search(folder, work, jobs, binary, workers, *, verify, replay, collect):
    stars, rings, cells, info = seven_menu()
    print(f"Seven words, {len(stars)} stars, {len(rings):,} collars", flush=True)
    if not verify:
        folder.mkdir(parents=True)
    menu = dict(stars=stars, collars=rings, cells=[[format(x, "032x") for x in row] for row in cells])
    encoded = json.dumps(menu, separators=(",", ":")).encode("ascii")
    if verify:
        if gzip.decompress((folder / "menu.json.gz").read_bytes()) != encoded:
            raise ValueError("Incorrect seven-word menu")
    else:
        (folder / "menu.json.gz").write_bytes(gzip.compress(encoded, mtime=0))
    print("Constructing exact transports and both root tables", flush=True)
    pins, groups = tables(stars, rings, cells, info, work)
    raw = set()
    coverage = {}
    if not collect:
        jobs.mkdir(exist_ok=True, parents=True)
    with get_context("spawn").Pool(min(8, workers)) as pool:
        for name, end, table, marks in groups:
            scope = (name, None, 0, end, 0, name)
            if marks is not None:
                _record(folder / "marks.txt", marks, verify)
            ledger, lines, counts = angular.worker_group(
                scope,
                table,
                pins,
                folder,
                jobs,
                binary,
                workers,
                collect=collect,
                verify=verify,
                replay=replay,
                marks=marks,
            )
            codes = unmark(lines, stars, table, marks, counts, pool)
            if raw & codes:
                raise ValueError("The two root searches must be disjoint")
            raw.update(codes)
            coverage[name] = dict(
                jobs=end,
                nodes=sum(r[1] for r in ledger),
                rooted=len(lines),
                unrooted=len(codes),
                table_sha256=sha256(table).hexdigest(),
            )
    _maps(folder / "raw.json.gz", raw, verify)
    report = dict(
        menu=info,
        pins_sha256=sha256(pins).hexdigest(),
        groups=coverage,
        jobs=sum(row["jobs"] for row in coverage.values()),
        open_jobs=0,
        nodes=sum(row["nodes"] for row in coverage.values()),
        rooted=sum(row["rooted"] for row in coverage.values()),
        unrooted=len(raw),
    )
    _summary(folder / "coverage.json", report, verify)
    print(f"Seven-word search finished, {len(raw):,} distinct angular maps", flush=True)
    return report


def possible_b(t):
    """At most one old acute corner may lack even a potential cut."""
    cuttable = set()
    for star in t.stars:
        w = tuple(t.label[d] for d in star)
        if w in ((3,) * 5, (3,) * 4, (3, 4) * 2, (4, 3) * 2, (3, 5) * 2, (5, 3) * 2) or sorted(w) == [
            3,
            5,
            5,
        ]:
            cuttable.update(star)
    return any(
        t.label[f[0]] in (3, 6)
        and len(f) < 6
        and sum(t.label[d] == 3 and d not in cuttable for d in f) <= 1
        for f in t.faces
    )


def screen_seven(code, cache, proc, recorded):
    """A flat witness is checked exactly. Failed numerical proposals never prune."""
    t = CoreTopology(code)
    assert max(t.label) <= 6 and all(3 <= len(s) <= 5 for s in t.stars)
    if reduction.wheels(t) or reduction.fuse(code) != code or reduction.suppress(code) != code:
        return "not reduced", None
    if not possible_b(t):
        return "no possible B", None
    if not reduction.valid(t):
        return "local fold conflict", None
    fans, n = fans_of(t)
    if recorded is None:
        tag, proof = screening._weak(fans, n, cache, proc)
    elif recorded[0] == "flat":
        tag, proof = recorded
    else:
        tag, proof = ("interval" if screening._interval(proc, fans, n) is None else None), None
    if tag == "flat":
        assert links.verify(fans, n, proof)
    return tag or "screened", proof


def cut_choices(t, cut, pentagons):
    """All but one of the original acute corners must be cut.

    At an inserted wheel a new contact can supply the final acute corner.
    This necessary test allows the wheel case before reconstructing any child.
    """
    wheel = {i for p in pentagons for i in p}
    for f in t.faces:
        if t.label[f[0]] not in (3, 6):
            continue
        acute = [d for d in f if t.label[d] == 3]
        free = [d for d in acute if d not in cut]
        if len(free) > 1:
            continue
        ids = {cut[d] for d in acute if d in cut}
        if free or ids & wheel:
            yield frozenset(ids), frozenset()
        if not free:
            for i in ids:
                yield frozenset(ids - {i}), frozenset({i})


def viable(code):
    """Test the corrected equations, leaving large faces to their own lemmas.

    At a restored wheel a small common amount can be transferred from the
    corrections to the five radii without altering any corrected side. This
    makes all old lengths positive, including vanished contacts.
    """
    t = CoreTopology(code)
    edge = {d: i for i, d in enumerate(d for d, e in enumerate(t.twin) if d < e)}
    cut, wheels, n = screening.slots(t, code, len(edge))
    choices = set(cut_choices(t, cut, wheels))
    if not choices:
        return False
    cols = phase.equations(t, edge, cut, wheels, n, omit_large=True)
    required = set(edge.values())
    if len(choices) > 1 and not phase.feasible(cols, required, set()):
        return False
    return any(
        phase.feasible(cols, required | yes, no)
        for yes, no in sorted(choices, key=lambda z: (len(z[1]), len(z[0]), sorted(z[0]), sorted(z[1])))
    )


def large_bases(folder, work, workers, verify):
    """Regenerate large-label bases even in the ordinary verifier."""
    import b_caps
    import decagon

    if not verify:
        folder.mkdir(parents=True)
    ten = work / "ten" if verify else folder / "ten"
    print("Enumerating decagonal bases and adjacent decagon families", flush=True)
    ten_report = decagon.search(ten, workers)
    if verify:
        for name in ("angular", "raw", "paired"):
            _maps(folder / "ten" / (name + ".json.gz"), load_maps(ten / (name + ".json.gz")), True)
        for name in ("summary.json", "walk.json"):
            _summary(folder / "ten" / name, json.loads((ten / name).read_bytes()), True)
    print("Checking octagons, continuous folds and the larger caps", flush=True)
    eight, big, audit = b_caps.short_search()
    _summary(folder / "octagon-tests.json", audit, verify)
    _maps(folder / "octagons.json.gz", eight, verify)
    _maps(folder / "caps.json.gz", big, verify)
    return ten_report, eight, big, load_maps(ten / "raw.json.gz"), load_maps(ten / "paired.json.gz")


def select(groups, out, workers, verify):
    import b_caps

    small, eight, big, ten, paired = groups
    all_maps = sorted(set().union(*groups))
    if len(all_maps) != sum(map(len, groups)) or any(base(c) != c for c in all_maps):
        raise ValueError("Overlapping branches or a nonreduced candidate")
    with phase.pool(workers) as pool:
        usable = pool.imap(viable, all_maps, chunksize=3)
        bases = {b for b, ok in zip(all_maps, usable, strict=True) if ok}
    if bases & eight != set(b_caps.shells()):
        raise ValueError("Octagonal construction and search disagree")
    for b in bases & eight:
        b_caps.sites(b)
    if bases.intersection(big) != {b for b, ok in big.items() if ok}:
        raise ValueError("Large cap disagreement")
    _maps(out / "candidates.json.gz", all_maps, verify)
    _maps(out / "bases.json.gz", bases, verify)
    report = dict(
        candidates=len(all_maps),
        bases=len(bases),
        before=Counter(map(branch, all_maps)),
        after=Counter(map(branch, bases)),
    )
    _summary(out / "bases.json", report, verify)
    print(f"{len(all_maps):,} candidates and {len(bases):,} angular bases to develop", flush=True)
    return report


def reconcile(folder, basis_report, core_report, total, verify):
    """Join the three stages on full maps and reconstruct the two totals.

    Distinct roots can give the same base. After the union, each ordinary
    core has a single parent, and the paired families bypass that step.
    """

    def rows(name):
        with (folder / name).open(encoding="ascii", newline="") as f:
            yield from csv.DictReader(f, delimiter="\t")

    bases = sorted(load_maps(folder / "bases.json.gz"))
    if len(bases) != basis_report["bases"] or len(bases) != core_report["bases"]:
        raise ValueError("Inconsistent base totals")
    by_parent = Counter()
    frequency = Counter()
    by_label = Counter()
    sizes = Counter()
    records = {}
    for kind, file in [("ordinary", "cores"), ("paired", "paired")]:
        codes = sorted(load_maps(folder / (file + ".json.gz")))
        if len(codes) != core_report["ordinary" if kind == "ordinary" else "paired_families"]:
            raise ValueError("Inconsistent core or family totals")
        records.update({(kind, str(j)): c for j, c in enumerate(codes)})
    for parent, count in zip(rows("parent.tsv"), rows("counts.tsv"), strict=True):
        kind, j = parent["kind"], parent["index"]
        if (kind, j) != (count["kind"], count["index"]):
            raise ValueError("Mismatched orbit and parent rows")
        c = records.pop((kind, j))
        n, k = int(count["types"]), int(parent["base"])
        if n < 1 or count["sha256"] != b_inverse.fingerprint(c) or not 0 <= k < len(bases):
            raise ValueError("Invalid orbit count or core identity")
        b = bases[k]
        if (kind == "paired") != b_inverse.paired(b) or (c if kind == "paired" else base(c)) != b:
            raise ValueError("An orbit was assigned to the wrong base")
        by_parent[k] += n
        frequency[k] += 1
        by_label[branch(b)] += n
        sizes[kind] += n
    expected = dict(
        ordinary=sizes["ordinary"],
        decorated=sizes["paired"],
        types=sum(by_parent.values()),
        by_label=by_label,
    )
    if records or len(by_parent) != len(bases) or total != expected:
        raise ValueError("Incomplete or inconsistent orbit reconciliation")
    lines = ["base\tbranch\tordinary_cores\tpaired_families\ttypes\tsha256"]
    for i, b in enumerate(bases):
        paired = int(b_inverse.paired(b))
        if paired and frequency[i] != 1:
            raise ValueError("Repeated paired family")
        lines.append(
            f"{i}\t{branch(b)}\t{frequency[i] - paired}\t{paired}\t{by_parent[i]}\t{b_inverse.fingerprint(b)}"
        )
    data = ("\n".join(lines) + "\n").encode("ascii")
    _record(folder / "by_base.tsv", data, verify)
    return dict(
        ordinary_bases=len(bases) - core_report["paired_families"],
        rows=sum(frequency.values()),
        by_base_sha256=sha256(data).hexdigest(),
    )


def enumerate_pass(folder, workers, *, collect=None, verify=False, replay=False):
    """Compile and traverse the two seven-word trees, then develop the union."""
    from five import build_worker

    evidence = folder / "evidence/17-B"
    results = folder / "results/17-B"
    if not verify:
        results.mkdir(parents=True)
    with TemporaryDirectory() as tmp:
        work = Path(tmp)
        binary = build_worker(work)
        jobs = work / "jobs" if collect is None else collect
        coverage = seven_search(
            evidence / "search",
            work / "inputs",
            jobs,
            binary,
            workers,
            collect=collect is not None,
            verify=verify,
            replay=replay,
        )
        screened = screening._run(
            evidence / "search", evidence / "recognition", workers, binary, verify, decide=screen_seven
        )
        small = load_maps(evidence / "recognition/bases.json.gz")
        if screened["raw"] != coverage["unrooted"] or screened["selected"] != len(small):
            raise ValueError("Incomplete seven-word screening")
        print(f"Retained {len(small):,} seven-word candidates", flush=True)
        report, eight, big, ten, paired = large_bases(evidence / "large", work, workers, verify)
        bases = select((small, eight, big, ten, paired), results, workers, verify)
        cores = b_inverse.cores(results, workers, verify)
        print(
            f"Developed {cores['ordinary']:,} cores and {cores['paired_families']:,} paired families",
            flush=True,
        )
        total = b_inverse.develop(results, workers, binary, verify)
        audit = reconcile(results, bases, cores, total, verify)
    print(
        f"Pass B reconciled {total['ordinary']:,} ordinary and {total['decorated']:,} decorated types, "
        f"{total['types']:,} in total.",
        flush=True,
    )
    return dict(
        coverage=coverage,
        screening=screened,
        decagons=report,
        bases=bases,
        cores=cores,
        reconciliation=audit,
        total=total,
    )
