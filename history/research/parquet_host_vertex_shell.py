"""Exhaust one physical vertex count for a five-face PP host.

Generate simple 3-connected sphere graphs using the vendored plantri, enumerate
all positive angular markings, and reject impossible trivalent edge folds before
host placement. All decisions use exact arithmetic. Output records one witness
per realized or pending type, with counts for every input graph. Replay by
rerunning the same shell and comparing the per-graph counts and type IDs.
"""
import argparse
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache
import json
from pathlib import Path
import subprocess
from tempfile import NamedTemporaryFile

import networkx as nx

from parquet_decode_host import (check_decoration, emit, fingerprint, geometry_replay,
                                parse_host, polygon_kind, project_code, resolve)
from parquet_host_decorations import angle_markings, find_encoding, plantri_binary, sphere_faces
from parquet_host_folds import _trig


@lru_cache(maxsize=None)
def trivalent_fold(side1, side2, opposite):
    """Cosine of the interior dihedral by the spherical law of cosines."""
    a, s = _trig(side1)
    b, t = _trig(side2)
    return (_trig(opposite)[0] - a*b)/(s*t)


def trivalent_pairs(graph, faces):
    corners = defaultdict(list)
    for i, face in enumerate(faces):
        for j, v in enumerate(face):
            corners[v].append((i, j, (face[j-1], face[(j+1) % len(face)])))
    def endpoint(v, w):
        shared = [(i, j) for i, j, nbr in corners[v] if w in nbr]
        other, = [(i, j) for i, j, nbr in corners[v] if w not in nbr]
        return [*shared, other]
    return [(endpoint(v, w), endpoint(w, v)) for v, w in graph.edges()
            if graph.degree(v) == graph.degree(w) == 3]


def compatible_folds(pairs, facets):
    def evaluate(corners):
        a, b, c = (facets[i][1][j] for i, j in corners)
        return trivalent_fold(min(a,b), max(a,b), c)
    return all(evaluate(first) == evaluate(second) for first, second in pairs)


def process_graph(arg):
    host_name, code, ordinal, timeout = arg
    host = parse_host(host_name)
    graph = nx.from_graph6_bytes(code.encode('ascii'))
    counts = Counter()
    records = []
    report = dict(row="graph", ordinal=ordinal, graph6=code, counts=counts)
    if max(dict(graph.degree()).values()) > 5:
        counts["degree_excluded"] = 1
        return report, records
    faces = sphere_faces(graph)
    if faces is None:
        raise ValueError("plantri emitted an unexpected graph")
    counts["eligible_graph"] = 1
    pairs = trivalent_pairs(graph, faces)
    host_by_rectangles = {}
    seen = set()
    for facets in angle_markings(faces, {}, len(graph), allow_new_pentagons=True):
        counts["raw_angular"] += 1
        if not compatible_folds(pairs, facets):
            counts["incompatible_edge_folds"] += 1
            continue
        rectangles = tuple(i for i, (face, word) in enumerate(facets)
                           if len(face) == 4 and word == (90,)*4)
        if rectangles not in host_by_rectangles:
            encoding = find_encoding(host, facets)
            host_by_rectangles[rectangles] = (None if encoding is None else
                {k:v for k,v in encoding.items() if k != "facets"})
        encoding = host_by_rectangles[rectangles]
        if encoding is None:
            counts["no_host_after_fold_test"] += 1
            continue
        counts["host_after_fold_test"] += 1
        key = project_code(facets)
        if key in seen:
            continue
        seen.add(key)
        witness = dict(encoding, facets=facets)
        check_decoration(host, witness)
        geometry = resolve(facets, timeout)
        counts[geometry["status"]] += 1
        if geometry["status"] != "excluded":
            records.append(dict(row="map", id=fingerprint(key), vertices=len(graph),
                                graph6=code, face_counts=dict(Counter(
                                    polygon_kind(word) for _, word in facets)),
                                **witness, geometry=geometry))
    return report, records


def read_results(path):
    """Replay the positive geometry and check totals before comparing two runs."""
    with path.open() as file:
        header = json.loads(next(file))
        host = parse_host(header["host_graph6"])
        summaries, maps, end = [], {}, None
        for line in file:
            row = json.loads(line)
            if end:
                raise ValueError("data after final summary")
            if row["row"] == "graph":
                summaries.append(row)
            elif row["row"] == "map":
                check_decoration(host, row)
                if fingerprint(project_code(row["facets"])) != row["id"] or row["id"] in maps:
                    raise ValueError("duplicate or incorrect map ID")
                geometry_replay(row, header["geometry_timeout_ms"])
                maps[row["id"]] = row["geometry"]["status"]
            elif row["row"] == "summary":
                end = row
            else:
                raise ValueError("unexpected row")
        totals = Counter()
        for row in summaries:
            totals.update(row["counts"])
        if (end is None or len(summaries) != end["graphs"]
                or totals != end["counts"] or not end["enumeration_exhausted"]
                or Counter(maps.values()) != {k:v for k,v in totals.items()
                                              if k in ("realized","pending")}):
            raise ValueError("incorrect or unfinished report")
    return header, summaries, maps, end


def run(host, n, output, workers, timeout, plantri):
    with plantri_binary(plantri) as program:
        lines = subprocess.check_output([program, "-p", "-c3", "-m3", "-f5", "-g", str(n)]).splitlines()
    host_code = nx.to_graph6_bytes(parse_host(host), header=False).strip().decode()
    with NamedTemporaryFile(mode="w", dir=output.parent, prefix=output.name+".",
                            suffix=".partial", delete=False) as stream:
        partial = Path(stream.name)
        emit(stream, dict(row="scope", format="vertex-shell-1", vertices=n,
                          host_graph6=host_code, geometry_timeout_ms=timeout))
        tasks = ((host_code, code.decode("ascii"), i, timeout) for i,code in enumerate(lines))
        totals = Counter()
        seen = set()
        with ProcessPoolExecutor(max_workers=workers) as pool:
            for summary, records in pool.map(process_graph, tasks):
                emit(stream, summary)
                totals.update(summary["counts"])
                for record in records:
                    if record["id"] in seen:
                        raise ValueError("duplicated map ID")
                    seen.add(record["id"])
                    emit(stream, record)
        end = dict(row="summary", graphs=len(lines), counts=totals, enumeration_exhausted=True,
                   classification_complete=totals["pending"] == 0)
        emit(stream, end)
    partial.replace(output)
    return end


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("host")
    p.add_argument("vertices", type=int)
    p.add_argument("-o", "--output", type=Path, required=True)
    p.add_argument("--workers", type=int, default=1)
    p.add_argument("--geometry-timeout-ms", type=int)
    p.add_argument("--plantri")
    p.add_argument("--compare", type=Path, help="replay geometry and compare with an earlier run")
    args = p.parse_args()
    if not 4 <= args.vertices <= 5*len(parse_host(args.host)) or args.workers < 1:
        p.error("require 4 to 5 times the host order vertices and at least one worker")
    print(json.dumps(run(args.host, args.vertices, args.output, args.workers,
                         args.geometry_timeout_ms, args.plantri)))
    if args.compare and read_results(args.compare) != read_results(args.output):
        raise ValueError("rerun differs from the comparison report")
