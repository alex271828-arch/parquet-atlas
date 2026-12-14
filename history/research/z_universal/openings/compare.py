"""Post-hoc audit of the equality branch. The generator never imports this file.

Compare JSON Lines containing p, faces, source and sites with the saved pass Z
catalogue. Derive membership from each map, including rectangles. A disagreement
or duplicate causes nonzero exit status, and both set differences are reported.
"""

import argparse
import gzip
import json
from collections import Counter, defaultdict
from pathlib import Path

if __package__:
    from .canon import key
else:
    from canon import key

ARCHIVE = Path(__file__).resolve().parents[3] / (
    "output/parquet-small-z-4455-search/pass-z-final/pass-z-catalogue.json.gz"
)
ANGLE = {3: 60, 4: 90, 5: 108, 6: 120}


def require(condition, message):
    if not condition:
        raise ValueError(message)


def audit(faces):
    """Check the labelled sphere combinatorics and return p, u, has_rectangle."""
    p, r, z = 0, 0, 0
    turns = defaultdict(dict)
    labels = defaultdict(list)
    directed = {}
    at = defaultdict(list)
    for i, (vs, w) in enumerate(faces):
        n = len(vs)
        require(n == len(w) == len(set(vs)), "invalid face cycle")
        if n == 5 and all(a == 5 for a in w):
            p += 1
        elif n == 4 and all(a == 4 for a in w):
            r += 1
        elif n == 4 and sorted(w) == [3, 3, 6, 6]:
            z += int(w[0] != w[2])
        else:
            require(n == 3 and all(a == 3 for a in w), "unknown face word")
        for j, x in enumerate(vs):
            a, b = vs[j - 1], vs[(j + 1) % n]
            require((a, x) not in directed, "repeated oriented edge")
            directed[a, x] = i
            turns[x][a] = b
            labels[x].append(w[j])
            at[x].append(i)

    require(z > 0, "missing trapezoid")
    require(len(turns) - len(directed) / 2 + len(faces) == 2, "Euler characteristic")
    require(all((b, a) in directed for a, b in directed), "unpaired edge")
    u = 0
    # Two faces with multiple shared vertices must share exactly their common edge.
    intersections = {}
    for x, adj in turns.items():
        word = labels[x]
        require(len(word) >= 3 and sum(ANGLE[a] for a in word) < 360, "vertex defect")
        u += int(word == [3] * 5)
        y = next(iter(adj))
        for j in range(len(adj)):
            y = adj[y]
            if y == next(iter(adj)):
                require(j + 1 == len(adj), "disconnected vertex link")
        for j, f in enumerate(at[x]):
            for g in at[x][:j]:
                if (g, f) in intersections:
                    y = intersections[g, f]
                    require(
                        directed.get((x, y)) in (g, f) and directed.get((y, x)) in (g, f),
                        "improper face intersection",
                    )
                    intersections[g, f] = None
                else:
                    intersections[g, f] = x
    require(p + u <= 12, "curvature budget")
    # Connectivity is checked in canon.key on every compared sphere.
    return p, u, bool(r)


def rows(path):
    with gzip.open(path, "rt") if path.suffix == ".gz" else path.open() as stream:
        for number, line in enumerate(stream, start=1):
            if line.strip():
                yield number, json.loads(line)


def index(records, selected_p, saved):
    table, duplicates = {}, []
    subtotal = Counter()
    for ref, obj in records:
        try:
            faces = obj["faces"]
            # Filtering on the recomputed count also catches incorrect p metadata.
            p = sum(len(v) == 5 for v, w in faces)
            require(p == obj["pentagons" if saved else "p"], "incorrect pentagon count")
            if selected_p is not None and p != selected_p:
                continue
            p, u, rectangle = audit(faces)
            if p + u != 12:
                require(saved, "generated type is outside the equality branch")
                continue
            if saved:
                desc = dict(id=ref, p=p, rectangle=rectangle)
            else:
                desc = dict(
                    line=ref,
                    p=p,
                    rectangle=rectangle,
                    source=obj.get("source"),
                    sites=obj.get("sites"),
                )
            k = key(faces)
            if k in table:
                duplicates.append([table[k], desc])
            else:
                table[k] = desc
                subtotal[p, rectangle] += 1
        except Exception as exc:
            label = "saved ID" if saved else "generated line"
            raise ValueError(f"{label} {ref} failed validation: {exc}") from exc
    return table, duplicates, subtotal


def compare(path, catalogue=ARCHIVE, p=None):
    generated, repeats, gen = index(rows(path), p, False)
    with gzip.open(catalogue, "rt") as stream:
        original = json.load(stream)["types"]
    saved, saved_repeats, old = index(original.items(), p, True)
    missing = sorted(
        (saved[k] for k in saved.keys() - generated.keys()), key=lambda t: t["id"]
    )
    extra = sorted(
        (generated[k] for k in generated.keys() - saved.keys()), key=lambda t: t["line"]
    )
    keys = sorted(set(gen) | set(old), reverse=True)
    return dict(
        equal=not (missing or extra or repeats or saved_repeats),
        p=p,
        generated=len(generated),
        saved=len(saved),
        shared=len(generated.keys() & saved.keys()),
        by_stratum=[
            dict(p=q, rectangle=r, generated=gen[q, r], saved=old[q, r]) for q, r in keys
        ],
        missing=missing,
        extra=extra,
        duplicate_generated=repeats,
        duplicate_saved=saved_repeats,
    )


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("input", type=Path)
    ap.add_argument("--p", type=int, choices=range(13), help="compare one pentagon count")
    ap.add_argument("--catalogue", type=Path, default=ARCHIVE)
    ap.add_argument("--output", type=Path, help="write report to a file instead of stdout")
    options = ap.parse_args()
    result = compare(options.input, options.catalogue, options.p)
    report = json.dumps(result, indent=2) + "\n"
    if options.output:
        options.output.write_text(report)
    else:
        print(report, end="")
    if not result["equal"]:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
