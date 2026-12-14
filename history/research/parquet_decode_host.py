"""Resolve a simple sphere triangulation into convex five-face PP map types.

Examples (from the project root, with its Python 3.10 scientific environment):
  python3.10 research/parquet_decode_host.py icosahedron --max-vertices 6 -o six.jsonl
  python3.10 research/parquet_decode_host.py icosahedron --site-types RR---------- --strategy slots -o two.jsonl
  python3.10 research/parquet_decode_host.py icosahedron --mode parallel-cuts -o cuts.jsonl
  python3.10 research/parquet_decode_host.py --verify six.jsonl

The input may instead be a graph6 word, quoted for the shell. The default
general mode allows all site patterns, contacts and noninduced subgraphs.
With no original-vertex bound this is a finite, potentially enormous search.
A JSONL report ends with its enumeration and geometry completion flags. Type
IDs use the project's angle-marked, unrooted canonical map up to reflection.
"""
import argparse
from collections import Counter
import hashlib
import json
from pathlib import Path
import sys
from tempfile import NamedTemporaryFile

import networkx as nx

from parquet_host_decorations import angular_decorations, boundary
from parquet_rim10_search_topology import map_code
from parquet_side_lengths import closure_matrix, positive_lengths


ICOSAHEDRON = "K}iWBDRIol@r"   # The label order used in the 7,372-host library.
LABEL = {60: 3, 90: 4, 108: 5, 120: 6}
ARITY = {"-": 0, "V": 1, "R": 4, "P": 5}


def parse_host(name):
    code = ICOSAHEDRON if name == "icosahedron" else name
    graph = nx.from_graph6_bytes(code.encode("ascii"))
    if not (4 <= len(graph) <= 12 and graph.number_of_edges() == 3 * len(graph) - 6
            and nx.check_planarity(graph)[0]):
        raise ValueError("expected a simple sphere triangulation on four to twelve sites")
    return graph


def polygon_kind(angles):
    if all(a == 60 for a in angles) and len(angles) == 3:
        return "T"
    if all(a == 108 for a in angles) and len(angles) == 5:
        return "P"
    if len(angles) == 4:
        if all(a == 90 for a in angles):
            return "R"
        if sorted(angles) == [60, 60, 120, 120]:
            return "A" if angles[0] == angles[2] else "Z"
    raise ValueError("invalid five-face corner word")


def project_code(facets):
    faces = [(tuple(ring), tuple(LABEL[a] for a in angles)) for ring, angles in facets]
    return map_code(faces, seed=None)


def fingerprint(code):
    return hashlib.sha256(repr(code).encode("ascii")).hexdigest()


def check_decoration(host, record):
    """Contract the claimed decoration and check it against the supplied host."""
    kinds, blocks, owners = record["site_types"], record["blocks"], record["owners"]
    if (len(kinds) != len(host) or set(kinds) - ARITY.keys()
            or len(blocks) != len(owners)):
        raise ValueError("wrong number of sites or owners")
    by_slot = {}
    for v, (block, owner) in enumerate(zip(blocks, owners)):
        sites = [s for s, _ in block]
        if (owner not in sites or len(sites) != len(set(sites)) or len(sites) > 3
                or any(not 0 <= s < len(kinds) for s in sites)):
            raise ValueError("invalid corner ownership")
        if len(sites) > 1 and any(kinds[s] == "V" for s in sites):
            raise ValueError("a singleton shares its vertex")
        if any(s != owner and not host.has_edge(s, owner) for s in sites):
            raise ValueError("missing contact in host")
        for s, i in block:
            if (s, i) in by_slot:
                raise ValueError("repeated slot")
            by_slot[s, i] = v
    if set(by_slot) != {(s, j) for s, k in enumerate(kinds) for j in range(ARITY[k])}:
        raise ValueError("incorrect site slots")
    rims = {}
    for s, k in enumerate(kinds):
        if k in ("P", "R"):
            cycle = [by_slot[s, j] for j in range(ARITY[k])]
            key = frozenset(boundary(cycle))
            if key in rims:
                raise ValueError("coincident selected faces")
            rims[key] = k
    facets = record["facets"]
    perimeter = set().union(*rims)
    original = Counter()
    found = set()
    angle_sum = [0] * len(blocks)
    for ring, angles in facets:
        if len(ring) != len(angles) or len(set(ring)) != len(ring):
            raise ValueError("invalid facet cycle")
        face_kind = polygon_kind(angles)
        key = frozenset(boundary(ring))
        if key in rims:
            if rims[key] != face_kind or key in found:
                raise ValueError("incorrect selected face")
            found.add(key)
        elif face_kind == "P":
            raise ValueError("unselected pentagon")
        for v, angle in zip(ring, angles):
            if not 0 <= v < len(blocks):
                raise ValueError("facet vertex out of range")
            angle_sum[v] += angle
        original.update(key)
    if found != rims.keys() or set(original.values()) != {2} or not all(0 < a < 360 for a in angle_sum):
        raise ValueError("inconsistent facets or vertex angles")
    primal = nx.Graph(list(original))
    if (set(primal) != set(range(len(blocks))) or nx.node_connectivity(primal) < 3
            or len(blocks) - len(original) + len(facets) != 2):
        raise ValueError("facets do not describe a polyhedral sphere")
    for v, w in set(original) - perimeter:
        if not host.has_edge(owners[v], owners[w]):
            raise ValueError("surviving original edge has no host edge")


def length_system(facets):
    faces = []
    for ring, angles in facets:
        edges = [tuple(sorted((u, ring[(i + 1) % len(ring)]))) for i, u in enumerate(ring)]
        faces.append(list(zip(edges, (LABEL[a] for a in angles))))
    return closure_matrix(faces)


def intrinsic_lengths(facets):
    """Positive edge lengths satisfying the two planar closure equations per face."""
    names, rows = length_system(facets)
    lengths, dual = positive_lengths(rows)
    if lengths is not None:
        return dict(zip(names, lengths)), None
    from parquet_rim10_realization import exact_expression
    return None, {"status": "excluded", "method": "face length separation",
                  "dual": [exact_expression(x) for x in dual]}


def check_length_exclusion(facets, dual):
    from parquet_mixed_chains import REAL
    from parquet_sixty_q27_exact_read import read_exact
    _, rows = length_system(facets)
    y = [read_exact(value) for value in dual]
    if len(rows) != len(y):
        return False
    projection = [sum((w*x for w, x in zip(y, column)), REAL(0)) for column in zip(*rows)]
    return all(not REAL.lt(z, 0) for z in projection) and any(REAL.gt(z, 0) for z in projection)


def resolve(facets, timeout):
    lengths, rejection = intrinsic_lengths(facets)
    if rejection is not None:
        return rejection
    from parquet_host_folds import resolve_folds
    answer = resolve_folds(facets, lengths)
    if answer is not None:
        return answer
    from parquet_host_distances import resolve_distances
    answer = resolve_distances(facets, lengths)
    if answer is not None:
        return answer
    if all(polygon_kind(word) != "Z" for _, word in facets):
        from parquet_host_no_z import classify
        try:
            return classify(facets)
        except FileNotFoundError:
            # A standalone installation can use the general algebraic solver.
            pass
    elif len(lengths) <= 45:
        from parquet_host_regular_cap_geometry import (check_rail_exclusion,
            realize_regular_caps, reject_tetrahedral_rail_cap)
        rail = reject_tetrahedral_rail_cap(facets)
        if rail and check_rail_exclusion(facets, rail):
            return rail
        caps = realize_regular_caps(facets, lengths)
        if caps is not None:
            return caps
    from parquet_host_intrinsic_bends import registered_bend
    try:
        certified = registered_bend(facets)
    except FileNotFoundError:
        certified = None
    if certified is not None:
        return certified
    from parquet_host_geometry import realize
    return realize(facets, timeout_ms=timeout)


def candidates(graph, scope):
    if scope["mode"] == "general":
        yield from angular_decorations(graph, scope["site_types"], scope["max_vertices"],
                                       strategy=scope["strategy"])
    else:
        from parquet_host_icosahedral import icosahedral_lifts
        yield from icosahedral_lifts(graph, midpoint_only=scope["mode"] == "midpoint-cuts")


def emit(stream, obj):
    stream.write(json.dumps(obj, separators=(",", ":")) + "\n")
    stream.flush()


def decode(graph, scope, timeout, out):
    host_code = nx.to_graph6_bytes(graph, header=False).strip().decode()
    emit(out, dict(row="scope", format=1, host_graph6=host_code, **scope, geometry_timeout_ms=timeout))
    seen = {}
    counts = Counter()
    generated = 0
    for witness in candidates(graph, scope):
        generated += 1
        code = project_code(witness["facets"])
        uid = fingerprint(code)
        if uid in seen:
            if seen[uid] != code:
                raise ValueError("canonical map fingerprint collision")
            continue
        seen[uid] = code
        check_decoration(graph, witness)
        geometry = witness.get("geometry")
        if geometry is None:
            geometry = resolve(witness["facets"], timeout)
        counts[geometry["status"]] += 1
        profile = Counter(polygon_kind(angles) for _, angles in witness["facets"])
        emit(out, dict(row="map", id=uid, vertices=len(witness["blocks"]),
                       face_counts=dict(sorted(profile.items())), **{**witness, "geometry": geometry}))
    summary = dict(row="summary", enumerated_witnesses=generated, angular_types=len(seen),
                   realized=counts["realized"], excluded=counts["excluded"], pending=counts["pending"],
                   enumeration_exhausted=True, classification_complete=counts["pending"] == 0)
    emit(out, summary)
    return summary


def geometry_replay(record, timeout):
    geometry = record["geometry"]
    method = geometry["method"]
    if method == "certified nonflat intrinsic metric":
        from parquet_host_intrinsic_bends import registered_bend
        if registered_bend(record["facets"]) != geometry:
            raise ValueError("intrinsic bend certificate did not replay")
    elif method == "parallel rectangular planes and tetrahedral cap":
        from parquet_host_regular_cap_geometry import check_rail_exclusion
        if not check_rail_exclusion(record["facets"], geometry):
            raise ValueError("tetrahedral-cap exclusion did not replay")
    elif method == "regular-faced classifications":
        from parquet_host_no_z import classify
        if classify(record["facets"]) != geometry:
            raise ValueError("regular-faced catalogue verdict did not replay")
    elif method == "icosahedral vertex cuts":
        from parquet_host_icosahedral import verify_certificate
        if geometry["status"] != "realized" or verify_certificate(record) != geometry["checks"]:
            raise ValueError("wrong icosahedral certificate totals")
    elif geometry["status"] == "realized":
        from parquet_host_distances import METHOD, verify_distance_geometry
        from parquet_host_folds import verify_fold_geometry
        from parquet_host_geometry import verify_geometry
        if method == "convex spherical folds":
            valid = verify_fold_geometry(record["facets"], geometry) == geometry["checks"]
        elif method == METHOD:
            valid = verify_distance_geometry(record["facets"], geometry)
        else:
            valid = verify_geometry(record["facets"], geometry)
        if not valid:
            raise ValueError("invalid geometric witness")
    elif geometry["status"] == "excluded":
        if method == "face length separation":
            if not check_length_exclusion(record["facets"], geometry["dual"]):
                raise ValueError("invalid separation certificate")
            return
        replayed = resolve(record["facets"], timeout)
        if replayed["status"] != "excluded":
            raise ValueError("exclusion did not replay")
    elif geometry["status"] != "pending":
        raise ValueError("invalid geometry status")


def verify(filename):
    with open(filename) as stream:
        scope = json.loads(next(stream))
        if scope.get("row") != "scope" or scope.get("format") != 1:
            raise ValueError("missing decoder scope")
        graph = parse_host(scope["host_graph6"])
        count = Counter()
        ids = set()
        cut_choices = {}
        summary = None
        for line in stream:
            record = json.loads(line)
            if summary is not None:
                raise ValueError("records after final summary")
            if record["row"] == "summary":
                summary = record
                continue
            if record["row"] != "map":
                raise ValueError("unexpected record")
            check_decoration(graph, record)
            if scope["site_types"] is not None and record["site_types"] != scope["site_types"]:
                raise ValueError("decoration violates the requested site pattern")
            if scope["max_vertices"] is not None and len(record["blocks"]) > scope["max_vertices"]:
                raise ValueError("decoration exceeds the requested vertex bound")
            profile = Counter(polygon_kind(angles) for _, angles in record["facets"])
            if record["vertices"] != len(record["blocks"]) or record["face_counts"] != profile:
                raise ValueError("incorrect facet or vertex count")
            uid = fingerprint(project_code(record["facets"]))
            if uid != record["id"] or uid in ids:
                raise ValueError("invalid or duplicated map ID")
            ids.add(uid)
            geometry_replay(record, scope["geometry_timeout_ms"])
            if scope["mode"] != "general":
                cut_choices[uid] = (record["setbacks_in_sixths"], record["midpoint_type"])
            count[record["geometry"]["status"]] += 1
    if summary is None or not summary["enumeration_exhausted"]:
        raise ValueError("unfinished enumeration")
    if (any(summary[k] != count[k] for k in ("realized", "excluded", "pending"))
            or len(ids) != summary["angular_types"] or summary["classification_complete"] != (count["pending"] == 0)):
        raise ValueError("incorrect completion totals")
    regenerated = set()
    raw = 0
    for sample in candidates(graph, scope):
        uid = fingerprint(project_code(sample["facets"]))
        regenerated.add(uid)
        if scope["mode"] != "general" and cut_choices.get(uid) != (sample["setbacks_in_sixths"], sample["midpoint_type"]):
            raise ValueError("incorrect vertex cuts")
        raw += 1
    if ids != regenerated or raw != summary["enumerated_witnesses"]:
        raise ValueError("reported candidate set differs from regenerated set")
    return summary


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("host", nargs="?", help="graph6 string or icosahedron")
    parser.add_argument("--mode", choices=("general", "midpoint-cuts", "parallel-cuts"), default="general")
    parser.add_argument("--strategy", choices=("auto", "slots", "atlas", "plantri", "ribbons"), default="auto",
                        help="use host ribbon maps, direct slot expansion, the graph atlas, or plantri")
    parser.add_argument("--site-types", help="optional exact pattern over P,R,V,- in graph6 vertex order")
    parser.add_argument("--max-vertices", type=int, help="maximum number of original polyhedron vertices")
    parser.add_argument("--geometry-timeout-ms", type=int, help="optional per-map SMT budget; unresolved maps stay pending")
    parser.add_argument("-o", "--output", type=Path, help="JSONL report (default stdout)")
    parser.add_argument("--verify", metavar="REPORT", type=Path, help="check certificates and re-enumerate the stated scope")
    args = parser.parse_args()
    if args.verify is not None:
        if args.host or args.output:
            parser.error("--verify takes a report without host or output")
        print(json.dumps(verify(args.verify)))
        return
    if not args.host:
        parser.error("supply a graph6 host or icosahedron")
    if args.geometry_timeout_ms is not None and args.geometry_timeout_ms <= 0:
        parser.error("the optional SMT timeout must be positive")
    if args.mode != "general" and (args.site_types is not None or args.max_vertices is not None or args.strategy != "auto"):
        parser.error("site/vertex/strategy restrictions apply to general mode")
    graph = parse_host(args.host)
    scope = dict(mode=args.mode, strategy=args.strategy, site_types=args.site_types, max_vertices=args.max_vertices)
    if args.output:
        args.output.parent.mkdir(exist_ok=True, parents=True)
        with NamedTemporaryFile(mode="w", dir=args.output.parent, prefix=args.output.name + ".",
                                suffix=".partial", delete=False) as stream:
            partial = Path(stream.name)
            try:
                summary = decode(graph, scope, args.geometry_timeout_ms, stream)
            except BaseException:
                print(f"Incomplete report at {partial}", file=sys.stderr)
                raise
        partial.replace(args.output)
        print(json.dumps(summary))
    else:
        decode(graph, scope, args.geometry_timeout_ms, sys.stdout)


if __name__ == "__main__":
    main()
