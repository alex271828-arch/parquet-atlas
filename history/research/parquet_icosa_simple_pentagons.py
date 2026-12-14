"""Exhaust the P/V sector whose contraction has one true edge per icosahedral edge.

All 12 sites are active. The selected pentagons are disjoint and no rectangle
is selected. Each pentagon corner needs an external edge, so the five distinct
host edges arrive at its five separate corners in the host rotation. A host
triangle expands to 3+k corners if k of its sites are pentagons. Every
remaining facet has size <=4, hence the selected sites form an independent
set. Each quadrilateral flanking a pentagon has two singleton corners of
degree five: neither can be obtuse. A nonrectangle must therefore put both
120-degree angles on the selected pentagon side. The corner there is
trivalent. Along a common side of a pentagon and its flanking face the two
endpoints have the same two incident angles. The spherical cosine rule
forces the opposite face angles at the two ends to agree. The five face
types bordering a pentagon are consequently 2-periodic, hence constant.
Five rectangles would give a degree-five singleton at least 360 degrees.
All five faces are trapezoids. Small parallel vertex cuts realize every
independent set; midpoint cuts give exact certificates with private corners.
"""
import argparse
from collections import Counter
from itertools import combinations
import json
from pathlib import Path

import networkx as nx

from parquet_core_triangulation_icosahedron import GRAPH
from parquet_decode_host import check_decoration, fingerprint, parse_host, project_code
from parquet_host_icosahedral import _record, _reference_vertices, verify_certificate


def enumerate_types():
    host = parse_host("icosahedron")
    actions = list(nx.isomorphism.GraphMatcher(host,host).isomorphisms_iter())
    iso = next(nx.isomorphism.GraphMatcher(GRAPH,host).isomorphisms_iter())
    xyz = _reference_vertices()
    orbit_sizes = Counter()
    for size in range(13):
        for sites in combinations(host,size):
            if all(not host.has_edge(u,v) for u,v in combinations(sites,2)):
                rep = min(tuple(sorted(m[v] for v in sites)) for m in actions)
                orbit_sizes[rep] += 1
    records = []
    for sites, total in sorted(orbit_sizes.items(),key=lambda item:(len(item[0]),item[0])):
        record = _record(iso, xyz, [3 if iso[v] in sites else 0 for v in range(12)], True)
        check_decoration(host,record)
        assert verify_certificate(record) == record["geometry"]["checks"]
        uid = fingerprint(project_code(record["facets"]))
        records.append(dict(id=uid, pentagon_sites=sites, placements=total,
                            vertices=len(record["blocks"]), **record))
    assert len(set(r["id"] for r in records)) == len(records)
    return dict(host_graph6=nx.to_graph6_bytes(host,header=False).strip().decode(),
                labelled_independent_sets=sum(orbit_sizes.values()), types=records)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("-o","--output",type=Path)
    args = parser.parse_args()
    census = enumerate_types()
    if args.output:
        args.output.write_text(json.dumps(census,separators=(",",":"))+"\n")
    print([(r["pentagon_sites"],r["vertices"],r["placements"]) for r in census["types"]])
