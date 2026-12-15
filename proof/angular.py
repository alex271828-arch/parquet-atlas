"""Collars, root partitions and worker records for the five- and seven-word searches.

A collar lists the oriented stars around one face. The first sector of
each star belongs to that face. Its next and last sectors are across the
outgoing and incoming edges, respectively. A collar passing the local
tests is a candidate for the global search.
"""

from collections import Counter, defaultdict
from functools import cache
from itertools import product

from belts import BINS, DEGREES, fold_table, hinge_rank, link_words


def _mirror(s):
    return s[0] + s[:0:-1]


def _first(ring, word):
    """Keep the least reading among the symmetries fixing the face word."""
    for r in (ring, tuple(_mirror(s) for s in reversed(ring))):
        for i in range(len(r)):
            t = r[i:] + r[:i]
            if t < ring and "".join(s[0] for s in t) == word:
                return False
    return True


def _collars(stars, words):
    # Along an edge both endpoints must see the same opposite face and
    # the same fold. hinge_rank accounts for unattained extreme folds.
    pairs = {(w[i - 1], w[i]) for w in words for i in range(len(w))}
    bounds = {s: hinge_rank(s) for s in stars}
    choices = defaultdict(list)
    for a, b in product(stars, repeat=2):
        if (a[1], b[-1]) in pairs:
            lo, hi = bounds[a[1:] + a[0]]
            low, high = bounds[b]
            if max(lo, low) <= min(hi, high):
                choices[a, b[0]].append(b)

    def extend(word, ring):
        if len(ring) == len(word):
            if ring[0] in choices[ring[-1], word[0]] and _first(ring, word):
                yield word, ring
            return
        for s in choices[ring[-1], word[len(ring)]]:
            yield from extend(word, ring + (s,))

    for word in words:
        for s in stars:
            if s[0] == word[0]:
                yield from extend(word, (s,))


def _reduced(word, ring):
    # A base has no removable pentagonal wheel, rectangular bevel or
    # paired obtuse sectors on the long edge of a trapezoid, respectively.
    if word == "55555":
        return not all(s in ("566", "5353") for s in ring)
    if word == "4444":
        return not all(s in ("456", "465") for s in ring)
    if word == "3366":
        return not (ring[2][1] == ring[3][-1] == "6")
    return True


def _bits(mask):
    while mask:
        bit = mask & -mask
        yield bit.bit_length() - 1
        mask ^= bit


def _edge(a, b):
    """The same oriented edge on a face read in either direction."""
    return min((a, b), (_mirror(b), _mirror(a)))


def _propagate(stars, rings):
    # For each star the relation connects incoming to outgoing fold cells.
    forward = {s: fold_table(s) for s in stars}
    reverse = {s: [0] * BINS for s in stars}
    for s, table in forward.items():
        for i, mask in enumerate(table):
            for j in _bits(mask):
                reverse[s][j] |= 1 << i

    @cache
    def image(s, mask, backwards=False):
        table = (reverse if backwards else forward)[s]
        result = 0
        for j in _bits(mask):
            result |= table[j]
        return result

    def close(ring, domains):
        # domains[i] belongs to the edge entering corner i. Try each
        # possible starting cell on the most restricted edge. A backward
        # pass keeps exactly the cells on walks returning to that cell.
        n = len(ring)
        start = min(range(n), key=lambda i: domains[i].bit_count())
        support = [0] * n
        for b in _bits(domains[start]):
            path = [1 << b]
            for j in range(n):
                i = (start + j) % n
                path.append(image(ring[i], path[-1]) & domains[(i + 1) % n])
                if not path[-1]:
                    break
            if path[-1] & (1 << b):
                back = 1 << b
                for j in reversed(range(n)):
                    i = (start + j) % n
                    back = image(ring[i], back, True) & path[j]
                    support[i] |= back
        return support

    initial = {s: sum(1 << i for i, mask in enumerate(table) if mask)
               for s, table in forward.items()}
    live = {r: [initial[s] for s in r] for r in rings}
    iterations = []
    while True:
        available = defaultdict(int)
        for r in list(live):
            cells = close(r, live[r])
            if not all(cells):
                del live[r]
                continue
            live[r] = cells
            for i, s in enumerate(r):
                available[_edge(r[i - 1], s)] |= cells[i]
        iterations.append(len(live))

        # Look back along the edge from the neighboring face. Its central
        # sectors are obtained by rotating the two endpoint stars.
        changed = False
        for r, cells in live.items():
            for i, b in enumerate(r):
                a = r[i - 1]
                opposite = _edge(b[-1] + b[:-1], a[1:] + a[0])
                keep = cells[i] & available[opposite]
                if keep != cells[i]:
                    cells[i] = keep
                    changed = True
        if not changed:
            return live, iterations


def _order(ring):
    # Order by decreasing charge, breaking ties by size and then spelling.
    charge = sum((360 - sum(DEGREES[c] for c in s) - 12 * s.count("5")) // 30
                 for s in ring)
    return -charge, sum(map(len, ring)), ring


def five_menu(words):
    """Return the ordered stars, collars, surviving cell masks and pruning counts."""
    if sorted(words) != ["333", "3366", "3636", "4444", "55555"]:
        raise ValueError("expected the five reduced face words")
    stars = sorted(link_words())
    count, rings = 0, []
    for word, ring in _collars(stars, words):
        count += 1
        if _reduced(word, ring):
            rings.append(ring)
    live, iterations = _propagate(stars, rings)
    rows = sorted(live, key=_order)
    cells = [live[r] for r in rows]
    kinds = Counter("".join(s[0] for s in r) for r in rows)
    trace = dict(stars=len(stars), edge_compatible=count, reduced=len(rings),
                 iterations=iterations, retained=len(rows), by_face=dict(kinds),
                 cell_incidences=sum(m.bit_count() for row in cells for m in row))
    return stars, rows, cells, trace


def _cyclic(s):
    return min(t[i:] + t[:i] for t in (s, s[::-1]) for i in range(len(s)))


def _residual(s):
    deficit = 360 - sum(DEGREES[k] for k in s)
    q, remainder = divmod(deficit - 12 * s.count("5"), 30)
    if remainder or deficit <= 0 or q < 2 * (s == "33333"):
        raise ValueError("invalid star charge")
    return q - 2 * (s == "33333")


def scopes(rings, priority):
    """Yield (name, permitted collars, first, end, minimum d, symmetry mode).

    The collar order is a choice. Every unlisted index enters the complement.
    The suffix uses the equality and isolated-rectangle lemmas, so verify
    their combinatorial hypotheses before making any cuts.
    """
    def check(ok):
        if not ok:
            raise ValueError("the collar partition hypotheses failed")

    def word(i):
        return "".join(s[0] for s in rings[i])

    def heads(ids, w):
        n = sum(word(i) == w for i in ids)
        check(n > 0 and all(word(i) == w for i in ids[:n]))
        return n

    def omit(ids, c):
        return [i for i in ids if all(c not in s for s in rings[i])]

    priority = list(priority)
    rest = sorted(set(range(len(rings))) - set(priority))
    check(sorted(priority + rest) == list(range(len(rings))))
    yield "prefix", priority + rest, 0, len(priority), 0, "ordinary"
    order = ("4444", "3366", "3636", "55555", "333")
    ids = sorted(rest, key=lambda i: (order.index(word(i)), sum(len(s) == 5 for s in rings[i]),
                                      -sum(len(s) == 3 for s in rings[i]), i))
    n = heads(ids, "4444")
    check(n > 8)
    # The first split is solely for scheduling, with precisely the same alphabet.
    yield "R-first", ids, 0, 7, 0, "ordinary"
    yield "R-middle", ids, 7, n-1, 0, "ordinary"
    check(list(rings[ids[n-1]]) == ["43333"] * 4)
    isolated = [i for i in ids[n-1:] if all("4" not in s or _cyclic(s) == "33334" for s in rings[i])]
    check(isolated[0] == ids[n-1])
    check(all(_residual(s) == s.count("4") for i in isolated for s in rings[i]))
    # Here d = 2r. With Z, the strip lemma excludes r = 1.
    # The two scopes can overlap without Z. Unmark the union before counting.
    yield "R-noZ", [i for i in isolated if word(i) != "3366"], 0, 1, 0, "ordinary"
    yield "R-high", isolated, 0, 1, 4, "isolated"

    plain = omit(ids, "4")
    check(all(_residual(s) == 0 for i in plain for s in rings[i]))
    # At equality the mixed-fold lemma applies only to maps containing Z.
    z = [i for i in plain if all(_cyclic(s) != "3356" for s in rings[i])]
    yield "Z", z, 0, heads(z, "3366"), 0, "ordinary"
    other = [i for i in plain if word(i) != "3366"]
    yield "A", other, 0, heads(other, "3636"), 0, "ordinary"
    pt = omit(other, "6")
    check(all(word(i) in ("333", "55555") for i in pt))
    yield "PT", pt, 0, len(pt), 0, "ordinary"


def scope_tables(table, rings, priority):
    """Restrict the trie to an ordered list, retaining all its marked readings."""
    lines = table.splitlines()
    nw, count = map(int, lines[0].split())
    start = nw + 3
    blocks = [[] for _ in rings]
    for row in lines[start:start + count]:
        index, data = row.split(b" ", 1)
        blocks[int(index)].append(data)
    if not all(blocks):
        raise ValueError("missing directed collar")
    for scope in scopes(rings, priority):
        name, ids, first, end, low, mode = scope
        entries = [str(j).encode() + b" " + row for j, i in enumerate(ids) for row in blocks[i]]
        header = f"{nw} {len(entries)}".encode()
        data = b"\n".join([header, *lines[1:start], *entries, *lines[start + count:]]) + b"\n"
        yield scope, data


def _unmark(item):
    """Check all corner stars against the emitted incidence map before unmarking."""
    from maps import canonical

    line, links, *max_size = item
    job, *fields = line.split()
    stars, faces, degree, marked = {}, [], Counter(), []
    pentagons = 0
    for field in fields:
        corners = [tuple(map(int, t.split(b"/"))) for t in field.split(b",")]
        if not 3 <= len(corners) <= (max_size[0] if max_size else 5):
            raise ValueError("bad face size")
        marked.append(tuple(i for v, i in corners))
        face = []
        for j, (v, i) in enumerate(corners):
            if not 0 <= i < len(links):
                raise ValueError("unrecognized star index")
            prev = corners[j-1][0]
            dest = corners[(j+1) % len(corners)][0]
            if (v, dest) in stars:
                raise ValueError("repeated directed edge")
            stars[v, dest] = links[i], prev
            face.append((v, int(links[i][0])))
            degree[v] += 1
        pentagons += len(face) == 5 and face[0][1] == 5
        faces.append(face)
    if set(degree) != set(range(len(degree))) or not faces:
        raise ValueError("incomplete vertex range")
    apex = 0
    for (v, dest), (s, prev) in stars.items():
        if degree[v] != len(s) or stars[v, prev][0] != s[-1] + s[:-1]:
            raise ValueError("corner-star mismatch")
        apex += s == "33333"
    if apex % 5 or int(job) != 12 - pentagons - apex // 5:
        raise ValueError("incorrect charge on emitted map")
    return canonical(faces), marked, int(job)


def decode(lines, links, table, scope, root_counts, pool):
    """Check the minimum-root convention and the per-root multiplicities."""
    name, ids, first, end, low, mode = scope
    rows = table.splitlines()
    nw, count = map(int, rows[0].split())
    if len(links) != nw:
        raise ValueError("star count differs from table")
    links = tuple(links)
    owners, preferred = {}, {}
    for line in rows[nw+3:nw+3+count]:
        index, z, size, *tail = map(int, line.split())
        if len(tail) != size*2+2 or tail[-2:] != [1, 1]:
            raise ValueError("invalid directed collar")
        signature = tuple(tail[:2*size:2])
        if owners.setdefault(signature, index) != index:
            raise ValueError("ambiguous owner")
        preferred.setdefault(index, signature)
    actual = Counter()
    codes = set()
    for code, marked, d in pool.imap(_unmark, ((line, links) for line in lines), chunksize=64):
        owner = min(owners[w] for w in marked)
        if not first <= owner < end or not low <= d <= 12 or marked[0] != preferred[owner]:
            raise ValueError(f"wrong owner or charge in {name}")
        actual[owner] += 1
        codes.add(code)
    if actual != Counter(root_counts):
        raise ValueError(f"missing or extra marked maps in {name}")
    return codes


def _validated(scope, ledger, lines):
    """Each root owes one whole traversal across its allowed defect budgets."""
    name, ids, first, end, low, mode = scope
    counts = {}
    for i, row in zip(range(first, end), ledger, strict=True):
        index, n, emitted, done, live, missed, weighted, rejects = row
        if (any(type(x) is not int for x in row) or index != i or
                (done, live, missed) != (1, (1 << 13) - (1 << low), 0)
                or not n > 0 or not 0 <= emitted <= n or not n <= weighted <= 13*n
                or not 0 <= rejects <= n):
            raise ValueError(f"incomplete job {name}/{i}")
        counts[i] = emitted
    if sum(counts.values()) != len(lines):
        raise ValueError(f"map count mismatch in {name}")
    return counts


def _traverse(binary, workers, directory, scope, table, pins, marks=None):
    """Run the compiled search without a time or node cap."""
    import subprocess

    name, ids, first, end, low, mode = scope
    directory.mkdir()
    if marks is not None:
        (directory / "marks").write_bytes(marks)
    (directory / "table").write_bytes(table)
    (directory / "pins").write_bytes(pins)
    with (directory / "run.log").open("wb") as log, (directory / "run.stats").open("wb") as stats:
        command = [str(binary), "table", str(first), str(end-1), str(low),
                   "closed.maps", str(workers), mode]
        result = subprocess.run(command, cwd=directory, stdout=log, stderr=stats)
    if result.returncode:
        message = (directory / "run.stats").read_text(errors="replace")[-1600:]
        raise RuntimeError(f"worker failed in {name} ({result.returncode}) {message}")


def _collect(directory, scope, table, pins):
    import json

    name, ids, first, end, low, mode = scope
    if (directory / "table").read_bytes() != table or (directory / "pins").read_bytes() != pins:
        raise ValueError(f"inputs differ for {name}")
    stats = json.loads((directory / "run.stats").read_bytes())
    ledger = []
    for line in (directory / "run.log").read_bytes().splitlines():
        row = line.split()
        # Omit the execution time, which depends on scheduling.
        ledger.append(list(map(int, row[:4] + row[5:])))
    lines = sorted((directory / "closed.maps").read_bytes().splitlines())
    _validated(scope, ledger, lines)
    if (stats["timed_out"] is not False or stats["open_roots"] != 0
            or stats["roots"] != end-first or stats["started_roots"] != end-first
            or sum(row[1] for row in ledger) != stats["nodes"] or len(lines) != stats["closed"]):
        raise ValueError(f"incomplete worker statistics in {name}")
    print(f"{name} finished {end-first} jobs on {stats['workers']} workers in "
          f"{stats['wall_seconds']} s, {stats['nodes']:,} nodes and {len(lines):,} marked maps", flush=True)
    return ledger, lines


def worker_group(scope, data, pins, folder, jobs, binary, workers, *, collect, verify, replay, marks=None):
    """Run, import or replay one range. Every path checks the same ledger."""
    import gzip
    import json
    from hashlib import sha256
    from pathlib import Path

    name, ids, first, end, low, mode = scope
    dest = folder / name
    if not verify or replay:
        path = jobs / name
        if not collect:
            print(f"Starting {name} ({end-first} jobs)", flush=True)
            _traverse(binary, workers, path, scope, data, pins, marks)
        else:
            # Independently recompute input bytes and check the submitted
            # source digests. A full local replay remains available.
            hashes = {key: value for value, key in
                      (line.split() for line in (path / "hashes").read_text(encoding="ascii").splitlines())}
            sources = Path(__file__).resolve().parent / "worker"
            expected = {name+"/table": data, name+"/pins": pins}
            if marks is not None:
                expected[name+"/marks"] = marks
                if (path / "marks").read_bytes() != marks:
                    raise ValueError("incorrect cut table")
            for src in sources.iterdir():
                if src.suffix in (".cpp", ".hpp"):
                    expected["src/"+src.name] = src.read_bytes()
            if any(hashes.get(k) != sha256(v).hexdigest() for k, v in expected.items()):
                raise ValueError(f"worker or input fingerprint mismatch in {name}")
        ledger, lines = _collect(path, scope, data, pins)
    if verify:
        record = json.loads((dest / "ledger.json").read_bytes())
        with gzip.open(dest / "closed.maps.gz", "rb") as stream:
            marked = stream.read().splitlines()
        if replay and (ledger != record or lines != marked):
            raise ValueError(f"traversal differs for {name}")
        ledger, lines = record, marked
    else:
        dest.mkdir()
        (dest / "ledger.json").write_text(json.dumps(ledger, separators=(",", ":")), encoding="ascii")
        with (dest / "closed.maps.gz").open("wb") as f:
            with gzip.GzipFile(filename="", mode="wb", fileobj=f, mtime=0) as stream:
                stream.writelines(line + b"\n" for line in lines)
    counts = _validated(scope, ledger, lines)
    return ledger, lines, counts


def search(menu, folder, jobs, binary, workers, priority, *, collect=False, verify=False, replay=False):
    """Regenerate inputs, check all scopes, and take the unmarked union.

    During verification, replay=True repeats even the negative DFS branches.
    Otherwise the coverage claim for those branches rests on the saved ledger.
    """
    import gzip
    import json
    from hashlib import sha256
    from multiprocessing import get_context
    from tempfile import TemporaryDirectory
    from pathlib import Path
    from domains import write_inputs
    from reduction import dump_maps

    links, rings, cells = menu["stars"], menu["collars"], menu["cells"]
    if not verify:
        folder.mkdir(parents=True)
    if not collect:
        jobs.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory() as temp:
        work = Path(temp)
        print("Deriving exact pin transports and vertex domains", flush=True)
        write_inputs(work, links, rings, cells)
        table = (work / "table").read_bytes()
        pins = (work / "pins").read_bytes()
    raw, groups = set(), {}
    with get_context("spawn").Pool(min(workers, 8)) as pool:
        for scope, data in scope_tables(table, rings, priority):
            name, ids, first, end, low, mode = scope
            ledger, lines, counts = worker_group(
                scope, data, pins, folder, jobs, binary, workers,
                collect=collect, verify=verify, replay=replay)
            codes = decode(lines, links, data, scope, counts, pool)
            raw.update(codes)
            groups[name] = dict(first=first, end=end, menu=ids, minimum_d=low, mode=mode,
                                table_sha256=sha256(data).hexdigest(), nodes=sum(r[1] for r in ledger),
                                rooted=len(lines), unrooted=len(codes))
    coverage = dict(pins_sha256=sha256(pins).hexdigest(), groups=groups)
    if verify:
        if json.loads((folder / "coverage.json").read_bytes()) != coverage:
            raise ValueError("scope or domain table mismatch")
        with gzip.open(folder / "raw.json.gz", "rt", encoding="ascii") as f:
            if [tuple(map(tuple, code)) for code in json.load(f)] != sorted(raw):
                raise ValueError("unmarked map stream mismatch")
    else:
        (folder / "coverage.json").write_bytes((json.dumps(coverage, sort_keys=True) + "\n").encode("ascii"))
        dump_maps(folder / "raw.json.gz", raw)
    return dict(collars=len(rings), groups=len(groups), jobs=sum(g["end"]-g["first"] for g in groups.values()),
                nodes=sum(g["nodes"] for g in groups.values()), rooted=sum(g["rooted"] for g in groups.values()),
                unrooted=len(raw), open_jobs=0)
