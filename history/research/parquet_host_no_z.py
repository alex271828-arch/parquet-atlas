"""Enumerate the entire trapezoid-free sector for any host (icosahedron by default).

The Johnson–Zalgaller classification supplies ordinary regular-faced solids.
The corrected Timofeenko catalogue supplies solids with conditional edges.
Compare exact *incidence* of unit tilings, together with published maximal face
counts. OFF coordinates never enter the calculation. A known realized map for
every eligible catalogue row identifies its unique coarsening by Alexandrov
uniqueness. The program stops if a catalogue row lacks such a witness.
"""
import argparse
from collections import Counter, defaultdict
from functools import lru_cache
import json
from pathlib import Path
import re
from zipfile import ZipFile

from bs4 import BeautifulSoup
import networkx as nx

from parquet_decode_host import check_decoration, fingerprint, parse_host, polygon_kind, project_code
from parquet_host_decorations import sphere_faces
from parquet_icosa_archive import ARCHIVE, PlacementFinder, source_maps
from parquet_sixty_q27_three_triangle_regular_cores import references

ROOT = Path(__file__).resolve().parents[1]
ANGLE = {3:60, 4:90, 5:108}
METHOD = "regular-faced classifications"


def regular(rings):
    return [(list(r), [ANGLE[len(r)]]*len(r)) for r in rings]


def split(facets):
    tiles = []
    for ring, word in facets:
        if polygon_kind(word) == "A":
            j = word.index(120)
            a,b,c,d = (ring[(j+i)%4] for i in range(4))
            tiles.extend(([a,b,c], [a,c,d]))
        else:
            tiles.append(ring)
    return tiles


def tiling_key(rings, counts):
    return (tuple(sorted((k,v) for k,v in counts.items() if v)),
            project_code(regular(rings)))


@lru_cache(maxsize=1)
def catalogue():
    rows = defaultdict(list)

    def ordinary(name, rings):
        if all(len(f) in ANGLE for f in rings):
            counts = Counter({3:"T", 4:"R", 5:"P"}[len(ring)] for ring in rings)
            rows[tiling_key(rings, counts)].append(name)

    controls = list(references())
    assert sum(bool(re.fullmatch(r'J\d+', k)) for k, *_ in controls) == 92
    assert len(controls) == 107  # Full Archimedean list, including both snub enantiomers.
    for _, name, rings, _ in controls:
        ordinary(name, rings)

    for name in ("tetrahedral", "cubical", "octahedral", "dodecahedral", "icosahedral"):
        ordinary(name, sphere_faces(getattr(nx, name + "_graph")()))

    for n in (3,4,5):
        bases = [list(range(n)), list(range(n,2*n))]
        walls, triangles = [], []
        for i in range(n):
            j = (i+1)%n
            walls.append([i,j,n+j,n+i])
            triangles.extend(([i,j,n+i],[n+i,n+j,j]))
        ordinary(f"{n}-prism", bases+walls)
        ordinary(f"{n}-antiprism", bases+triangles)
    assert len(rows) == 75

    table = ROOT/"tmp/parquet-c5-conditional-index.html"
    archive = ROOT/"tmp/parquet-c5-conditional-edges.zip"
    entries = BeautifulSoup(table.read_bytes(), "html.parser").select("table.sortable tbody tr")
    with ZipFile(archive) as z:
        names = {p for p in z.namelist() if p.endswith(".off")}
        assert len(entries) == len(names) == 78
        for tr in entries:
            td = tr.select("td")
            n = int(td[5].get_text(strip=True))
            t,r,p,h,o,d,a,other = [int(c.get_text(strip=True) or 0) for c in td[8:16]]
            ident = re.search(r"writeImageViewer\('([^']+)'", str(td[4]))[1]
            path = "polyhedra-data/"+ident+".off"
            names.remove(path)
            if h or o or d or other:
                continue
            assert a > 0
            lines = (s for line in z.read(path).decode("ascii").splitlines()
                     if (s := line.partition("#")[0].strip()))
            assert next(lines) == "OFF"
            order, faces, _ = map(int,next(lines).split())
            assert order == n
            for _ in range(n):
                next(lines)
            rings = []
            for _ in range(faces):
                fields = next(lines).split()
                size = int(fields[0])
                ring = list(map(int, fields[1:size+1]))
                assert len(set(ring)) == len(ring) == size and all(0<=v<n for v in ring)
                rings.append(ring)
            assert Counter(map(len,rings)) == Counter({3:t+2*a,4:r,5:p})
            rows[tiling_key(rings,dict(T=t,R=r,P=p,A=a))].append(ident)
        assert not names
    return dict(rows)


def class_key(facets):
    counts = Counter(polygon_kind(word) for _,word in facets)
    if counts["Z"]:
        raise ValueError("a trapezoid is outside this catalogue")
    # Face counts alone already separate many candidates.
    return tiling_key(split(facets), counts)


@lru_cache(maxsize=1)
def maximal_maps():
    rows = catalogue()
    by_key = {}
    with ZipFile(ARCHIVE) as z:
        for _, uid, facets in source_maps(z):
            if any(polygon_kind(word)=="Z" for _,word in facets):
                continue
            assert fingerprint(project_code(facets)) == uid
            key = class_key(facets)
            if key in by_key or key not in rows:
                raise ValueError("inconsistent catalogue or repeated intrinsic tiling " + uid)
            by_key[key] = (uid, facets)
    if set(by_key) != set(rows):
        raise ValueError(f"{len(rows.keys()-by_key.keys())} eligible catalogue rows lack an identified maximal map")
    return by_key


def classify(facets):
    """Compare the complete marked map, including which edges are flat."""
    key = class_key(facets)
    names = catalogue().get(key, [])
    if not names:
        return dict(status="excluded", method=METHOD, reason="No catalogue row has this unit tiling and maximal face inventory.")
    _, model = maximal_maps()[key]
    same = project_code(facets) == project_code(model)
    return dict(status="realized" if same else "excluded", method=METHOD,
                catalogue=names, maximal_faces_agree=same)


def run(host_name):
    rows = catalogue()
    by_key = maximal_maps()
    host = parse_host(host_name)
    types = {}
    with PlacementFinder(host) as solver:
        for key, names in rows.items():
            uid, facets = by_key[key]
            decoration = solver.decoration(facets)
            if decoration:
                check_decoration(host, decoration)
            types[uid] = dict(catalogue=names, vertices=len({v for r,_ in facets for v in r}),
                              fits=decoration is not None, faces=dict(key[0]))
    return dict(host_graph6=nx.to_graph6_bytes(host,header=False).strip().decode(),
                ordinary=sum("A" not in row["faces"] for row in types.values()),
                conditional=sum("A" in row["faces"] for row in types.values()),
                fits=sum(row["fits"] for row in types.values()), types=types)


if __name__=="__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("host", nargs="?", default="icosahedron")
    ap.add_argument("-o","--output", type=Path)
    args=ap.parse_args()
    report=run(args.host)
    if args.output:
        args.output.write_text(json.dumps(report,indent=2,sort_keys=True)+"\n")
    print(json.dumps({k:v for k,v in report.items() if k!="types"}))
