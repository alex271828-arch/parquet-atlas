"""Find unavoidable site adjacencies and eliminate avoidable triangulated cores.

A changed owner at a corner touches at most three external branches.  The
planar triangle replacing that tripod simultaneously contains both choices.
Consequently a single owner move out of a maximal planar graph either leaves
all edges unchanged or gives a proper subgraph of that same triangulation.
"""

from collections import Counter, defaultdict
from gzip import GzipFile
import json
from pathlib import Path
import runpy
from tempfile import TemporaryDirectory
from zipfile import ZipFile


ROOT = Path(__file__).resolve().parents[1]


def forced_core(faces, selected):
    perimeter = set()
    original = set()
    sites = defaultdict(list)
    selected = {face: index for index, face in enumerate(selected)}
    count = len(selected)
    for face, (cycle, _) in enumerate(faces):
        boundary = {tuple(sorted((cycle[i - 1], v))) for i, v in enumerate(cycle)}
        original.update(boundary)
        if face in selected:
            perimeter.update(boundary)
            for vertex in cycle:
                sites[vertex].append(selected[face])
    for vertex in sorted({v for edge in original for v in edge}):
        if not sites[vertex]:
            sites[vertex] = [count]
            count += 1
        sites[vertex].sort()
    surviving = sorted(original - perimeter)
    forced = {tuple(s) for s in sites.values() if len(s) == 2}
    forced.update(tuple(sorted((sites[v][0], sites[w][0]))) for v, w in surviving
                  if len(sites[v]) == len(sites[w]) == 1)

    def connections(owners):
        edges = {tuple(sorted((owners[v], owners[w]))) for v, w in surviving}
        edges.update(tuple(sorted((owner, other)))
                     for v, owner in owners.items() for other in sites[v] if other != owner)
        assert all(v < w for v, w in edges) and forced <= edges
        return edges

    owners = {v: group[0] for v, group in sites.items()}
    initial = connections(owners)
    result = dict(sites=count, initial_edges=len(initial), forced_edges=len(forced))
    if count != 12 or len(initial) != 30 or len(forced) == 30:
        return result

    pair = frozenset(min(initial - forced))
    # With no exact two-site corner for this pair, every ambiguous corner
    # containing one or both endpoints admits an owner outside the pair.
    changes = []
    for vertex, group in sorted(sites.items()):
        if owners[vertex] not in pair or len(group) == 1:
            continue
        new_owner = next(s for s in group if s not in pair)
        owners[vertex] = new_owner
        changes.append((vertex, new_owner))
        updated = connections(owners)
        assert updated <= initial
        if len(updated) < 30:
            return dict(result, changed_owners=changes, resulting_edges=len(updated))
    raise AssertionError("Optional target edge was not removed")


def main():
    path = ROOT / "output/pdf/parquet-five-face-seeds/seed-checks.zip"
    summary = {}
    reassign = {}
    with ZipFile(path) as archive, TemporaryDirectory() as folder:
        module = Path(folder) / "reference.py"
        module.write_bytes(archive.read("ports/check_cores.py"))
        reference = runpy.run_path(str(module))
        for name, maps in (("results", "pentagons"), ("pfree-core", "pfree")):
            with GzipFile(fileobj=archive.open("ports/" + name + ".json.gz")) as stream:
                records = {row[0]: row for row in json.load(stream)["records"]}
            outcomes = Counter()
            with GzipFile(fileobj=archive.open("ports/" + maps + ".jsonl.gz")) as stream:
                for row in map(json.loads, stream):
                    record = records[row["id"]]
                    if record[5:7] != [12, 30]:
                        continue
                    selected, _ = reference["pick"](row["faces"])
                    test = forced_core(row["faces"], selected)
                    assert (test["sites"], test["initial_edges"]) == (12, 30)
                    outcomes[record[-1], test["forced_edges"]] += 1
                    if "changed_owners" in test:
                        reassign[row["id"]] = dict(test, selected_faces=selected)
            summary[maps] = [dict(bare_graph=g, forced_edges=k, maps=value)
                             for (g, k), value in sorted(outcomes.items())]
    output = ROOT / "output/parquet-universal-hosts"
    output.mkdir(exist_ok=True)
    (output / "fixed-site-forced-edges.json").write_text(
        json.dumps(dict(summary=summary, alternatives=reassign), indent=2) + "\n")
    print(json.dumps(summary), len(reassign), "explicit alternatives")


if __name__ == "__main__":
    main()
