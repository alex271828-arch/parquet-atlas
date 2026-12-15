"""The final alphabet. Its triangular subcase is also a standalone test."""

from collections import Counter, defaultdict
from itertools import combinations

from geometry import SCALE, unit_witness
from maps import canonical, standard


def _normalize(faces):
    """Move a face to vertices 0, 1, 2 to fix a frame for the witness search."""
    first = min(faces)
    order = list(first) + sorted(set().union(*faces) - set(first))
    index = {v: i for i, v in enumerate(order)}
    return tuple(sorted(tuple(sorted(index[v] for v in f)) for f in faces))


def _expand(faces, n):
    # Fill a face, or erase an edge and cone the resulting quadrangle.
    sides = defaultdict(list)
    for f in faces:
        for e in combinations(f, 2):
            sides[e].append(f)
    for patch in [[f] for f in faces] + list(sides.values()):
        boundary = Counter(e for f in patch for e in combinations(f, 2))
        child = set(faces).difference(patch)
        child.update((a, b, n) for (a, b), count in boundary.items() if count == 1)
        if max(Counter(v for f in child for v in f).values()) <= 5:
            yield _normalize(child)


def _five_regular():
    # The two rings about a vertex and its antipode are forced (see README).
    a, b = range(1, 6), range(6, 11)
    faces = []
    for i in range(5):
        j = (i + 1) % 5
        faces.extend([(0, a[i], a[j]), (a[i], a[j], b[i]),
                      (a[i], b[i - 1], b[i]), (11, b[i], b[j])])
    return _normalize([tuple(sorted(f)) for f in faces])


def _spheres():
    def encode(faces):
        return canonical([[(v, 3) for v in f] for f in faces])

    tetra = tuple(combinations(range(4), 3))
    layer = {encode(tetra): tetra}
    for n in range(4, 12):
        yield from sorted(layer.items())
        if n == 11:
            break
        # Expand even the maps whose unit-edge geometry will be rejected.
        children = {}
        for parent in layer.values():
            for child in _expand(parent, n):
                code = encode(child)
                children[code] = min(child, children.get(code, child))
        layer = children
    last = _five_regular()
    yield encode(last), last


def _obstruction(faces):
    faces = set(faces)
    tips = []
    while True:
        degrees = Counter(v for f in faces for v in f)
        if len(degrees) == 4 and len(tips) >= 2:
            return {"reason": "overfold", "tips": tips}
        if tips and len(degrees) == 6 and set(degrees.values()) == {4}:
            return {"reason": "flat", "tips": tips}
        if len(degrees) <= 4 or min(degrees.values()) > 3:
            return None
        v = min(v for v, d in degrees.items() if d == 3)
        star = {f for f in faces if v in f}
        base = tuple(sorted(set().union(*star) - {v}))
        faces = (faces - star) | {base}
        tips.append(v)


def triangular_pass():
    """Produce the whole candidate ledger and the surviving finite codes."""
    octahedron = standard("antiprism", 3)
    ledger, finite = [], []
    for code, faces in _spheres():
        row = {"faces": faces}
        obstruction = _obstruction(faces)
        if obstruction:
            row.update(obstruction)
        else:
            # A numerical failure aborts the run. Only the exact checker
            # decides whether a proposed center establishes existence.
            row.update(center=unit_witness(faces), scale=SCALE)
            if code == octahedron:
                row["standard"] = ["antiprism", 3]
            else:
                finite.append(code)
        ledger.append(row)
    return ledger, sorted(finite)


def configure():
    """Keep exact checks enabled and limit numerical libraries to one thread per worker."""
    import os

    if not __debug__:
        raise RuntimeError("proof checks require Python assertions")
    for name in ("OMP_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
        os.environ[name] = "1"


def build_worker(work):
    """Compile the single search and link executable in a disposable directory."""
    import os
    from pathlib import Path
    import shlex
    import subprocess

    configure()
    source = Path(__file__).resolve().parent / "worker"
    compiler = shlex.split(os.getenv("CXX", "c++"))
    binary = (work / "worker").resolve()
    subprocess.run([*compiler, "-std=c++20", "-O3", str(source / "worker.cpp"), "-o", str(binary)], check=True)
    return binary


def _finite(results):
    """Select after development. Some bases have both standard and finite children."""
    import csv
    import gzip
    import json

    # Neither an end piece nor a middle section can occur here. Its 2n-gon
    # would have at least six sides. The other two series have n = 3,4,5.
    standards = {standard(kind, n) for kind in ("prism", "antiprism") for n in range(3, 6)}
    seen = set()
    bases, cores, by_word = set(), set(), Counter()
    with gzip.open(results / "types.json.gz", "rt", encoding="ascii") as f:
        types = json.load(f)
    with (results / "ancestry.tsv").open(encoding="ascii", newline="") as stream:
        for i, (code, parent) in enumerate(zip(types, csv.DictReader(stream, delimiter="\t"), strict=True)):
            if int(parent["type"]) != i:
                raise ValueError("nonsequential ancestry")
            code = tuple(map(tuple, code))
            if code in standards:
                seen.add(code)
                continue
            bases.add(parent["base"])
            cores.add(parent["core"])
            by_word[parent["first_word"]] += 1
    if seen != standards:
        raise ValueError("missing standard type")
    return dict(bases=len(bases), cores=len(cores), types=sum(by_word.values()), by_word=by_word)


def enumerate_bases(folder, workers, *, collect=None, verify=False, replay=False):
    """Search, certify and develop the five-word bases. The menu was derived first."""
    import gzip
    import json
    from pathlib import Path
    from tempfile import TemporaryDirectory

    from angular import search

    evidence = folder / "evidence/five"
    results = folder / "results/five"
    order = Path(__file__).resolve().parent / "input/five-order.txt"
    priority = list(map(int, order.read_text(encoding="ascii").split()))
    with gzip.open(evidence / "menu.json.gz", "rt", encoding="ascii") as source:
        menu = json.load(source)
    with TemporaryDirectory() as tmp:
        work = Path(tmp)
        binary = build_worker(work)
        import reduction
        import screening

        tasks = work / "jobs" if collect is None else collect
        coverage = search(menu, evidence / "search", tasks, binary, workers, priority,
                          collect=collect is not None, verify=verify, replay=replay)
        print(f"Unmarked union of {coverage['unrooted']:,} angular maps", flush=True)
        choose = screening.verify if verify else screening.select
        selection = choose(evidence / "search", evidence / "recognition", workers, binary)
        if selection["raw"] != coverage["unrooted"]:
            raise ValueError("screening coverage")
        print(f"Screened {selection['raw']:,} maps and retained {selection['selected']:,} for development",
              flush=True)
        develop = reduction.verify if verify else reduction.develop
        development = develop(evidence / "recognition", results, workers, binary)
        if development["unresolved"] or development["candidates"] != selection["selected"]:
            raise ValueError("unresolved inverse images")
    finite = _finite(results)
    print(f"Verified {development['bases']:,} contributing bases, {development['cores']:,} cores, "
          f"{development['types']:,} types including standards, {finite['types']:,} finite.", flush=True)
    return dict(coverage=coverage, screening=selection, development=development, finite=finite)
