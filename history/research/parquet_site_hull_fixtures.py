"""Exact six-pentagon control for a site-hull missing-type search.

Six midpoint truncations of the unit regular icosahedron leave six of its
vertices intact. All other vertices belong to the six new pentagons.
The construction verifies every maximal facet and every corner angle exactly.
"""
import argparse
import gzip
import json
from pathlib import Path

import networkx as nx
import z3

from parquet_decode_host import fingerprint, polygon_kind, project_code
from parquet_host_geometry import _cross, _dot, _sub, _true
from parquet_host_icosahedral import _record, _reference_vertices
from parquet_site_hull_catalogue import rooted_words


EXPECTED_ID = "39ac34082eb0a258e4a7e91bfe4b16e4bb622d5c68dc8f2df094388921fe1fe4"
ARCHIVE = (Path(__file__).resolve().parents[1] / "output" / "parquet-host-decoder"
           / "icosahedron-witnessed-types.jsonl.gz")


def six_pentagon_fixture():
    """Return points as exact Z3 coordinate triples and facets in degree measure."""
    cuts = [3]*6 + [0]*6
    record = _record(dict(enumerate(range(12))), _reference_vertices(), cuts, True)
    geometry = record["geometry"]
    denominator = geometry["denominator"]
    root_five = z3.Sqrt(5)
    points = {
        i: tuple(z3.simplify((a + b*root_five)/denominator) for a,b in point)
        for i,point in enumerate(geometry["coordinates"])
    }
    facets = record["facets"]
    pentagons = [ring for ring,angles in facets if polygon_kind(angles) == "P"]
    covered = {v for ring in pentagons for v in ring}
    singletons = sorted(set(points) - covered)
    uid = fingerprint(project_code(facets))
    if uid != EXPECTED_ID or (len(pentagons), len(singletons)) != (6, 6):
        raise ArithmeticError("The six-pentagon control does not match its archived type")
    return dict(points=points, facets=facets, pentagons=pentagons, rectangles=[],
                singletons=singletons, id=uid, vertices=len(points), checks=geometry["checks"],
                quadratic_coordinates=geometry["coordinates"], coordinate_denominator=denominator)


def _angle_incidence(facets):
    return {(frozenset(ring), v): angle for ring,angles in facets for v,angle in zip(ring,angles)}


def _edges(facets):
    graph = nx.Graph()
    for ring,_ in facets:
        graph.add_edges_from(zip(ring, ring[1:]+ring[:1]))
    return graph


def rooted_control():
    """Place the minimum catalogue word in a centred, outward-oriented exact frame.

    points, normals and lengths contain Z3 real constants. Calling .sexpr()
    gives exact SMT-LIB for Z3, including root-obj for quadratic irrationalities.
    Length index j uses the outgoing edge ring[j] -> ring[(j+1) % len(ring)].
    """
    original = six_pentagon_fixture()
    word = min(rooted_words(original["facets"], p=6))
    target = [(ring, angles) for _,ring,angles in word]
    wanted = _angle_incidence(target)
    matcher = nx.isomorphism.GraphMatcher(_edges(original["facets"]), _edges(target))
    for labels in matcher.isomorphisms_iter():
        renamed = [(tuple(labels[v] for v in ring), angles) for ring,angles in original["facets"]]
        if _angle_incidence(renamed) == wanted:
            break
    else:
        raise ValueError("The rooted word has no angle-preserving coordinate assignment")

    points = original["points"]
    center = [z3.simplify(sum(p[k] for p in points.values())/len(points)) for k in range(3)]
    points = {labels[v]: tuple(z3.simplify(x-m) for x,m in zip(p,center)) for v,p in points.items()}
    def face_normal(ring):
        a,b,c = (points[v] for v in ring[:3])
        return _cross(_sub(b,a), _sub(c,a))
    first = target[0][0]
    if _true(_dot(face_normal(first),points[first[0]]) < 0):
        points = {v: (z3.simplify(-x),y,z) for v,(x,y,z) in points.items()}
    starts = {(v,w): i for i,(ring,_) in enumerate(target) for v,w in zip(ring,ring[1:]+ring[:1])}
    normals, lengths, neighbors = [], [], []
    for ring,_ in target:
        n = face_normal(ring)
        offset = z3.simplify(_dot(n,points[ring[0]]))
        if not _true(offset > 0):
            raise ValueError("Rooted face orientation is inconsistent")
        n = tuple(z3.simplify(q/offset) for q in n)
        for v,p in points.items():
            height = _dot(n,p)
            if not _true(height == 1 if v in ring else height < 1):
                raise ValueError("Rooted plane fails maximal support")
        normals.append(n)
        face_lengths, face_neighbors = [], []
        for v,w in zip(ring, ring[1:]+ring[:1]):
            edge = _sub(points[w],points[v])
            face_lengths.append(z3.simplify(z3.Sqrt(_dot(edge,edge))))
            face_neighbors.append(starts[w,v])
        lengths.append(face_lengths)
        neighbors.append(face_neighbors)
    return dict(word=word, points=points, neighbors=neighbors, normals=normals, lengths=lengths,
                id=original["id"], pentagons=[list(ring) for kind,ring,_ in word if kind=="P"],
                singletons=sorted(labels[v] for v in original["singletons"]))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--compare-archive", action="store_true")
    args = parser.parse_args()
    fixture = six_pentagon_fixture()
    print(fixture["id"], fixture["vertices"], "vertices,", len(fixture["facets"]),
          "facets,", fixture["checks"])
    if args.compare_archive:
        with gzip.open(ARCHIVE, "rt") as source:
            for index,line in enumerate(source,1):
                row = json.loads(line)
                if row["id"] == fixture["id"]:
                    if fingerprint(project_code(row["facets"])) != fixture["id"]:
                        raise ValueError("Archive contents and ID disagree")
                    print("Matched archived angular map at line", index)
                    break
            else:
                raise ValueError("Control not found in archive")
