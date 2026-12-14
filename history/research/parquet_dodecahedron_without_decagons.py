"""Recover the five decagon-free maps of the decorated truncated dodecahedron.

A cupola on an uncollapsed panel prevents its five neighbors both from
collapsing and from receiving cupolas, leaving original decagons. Without
such a seat every uncollapsed panel itself remains a decagon. Thus all
twelve original panels must collapse and all thirty original edges must
be beveled. At a modified center only the whole, gyrated cupola has no
decagonal facet. Its removable disk is disjoint from the disks at exactly
the nonadjacent centers in the dodecahedral face adjacency graph.
"""

from collections import defaultdict
from itertools import combinations
import json
from pathlib import Path

from parquet_c20_collar import code
from parquet_pass_b_tri_dodecahedral import replace_center
from parquet_rim10_known_maps import edge, rebuilt_core, sides
from parquet_sixty_ncap_witnesses import platonic


def decagon_free_dodecahedra():
    """Return canonical map identifier -> number of gyrated cupolas."""
    _, _, rings = platonic(10)
    incident = defaultdict(list)
    for i, ring in enumerate(rings):
        for a, b in sides(ring):
            incident[edge(a, b)].append(i)
    around = {i: [next(j for j in incident[edge(a,b)] if j != i) for a,b in sides(ring)]
              for i, ring in enumerate(rings)}
    all_bevels = {edge(i, j) for i, j in incident.values()}
    assert len(around) == 12 and len(all_bevels) == 30
    base = rebuilt_core(around, set(around), all_bevels)

    result = {}
    for n in range(len(around) + 1):
        for centers in combinations(around, n):
            if any(j in around[i] for i, j in combinations(centers, 2)):
                continue
            faces = base
            for i in centers:
                # The original central pentagon survives all preceding disjoint moves.
                faces = replace_center(faces, faces.index(base[i]))[1]
            assert all(len(set(w)) == 1 and len(w) in (3, 4, 5) for _, w in faces)
            assert result.setdefault(code(faces), n) == n

    reference = Path(__file__).resolve().parents[1] / "output/parquet-host-decoder/icosahedron-without-trapezoids.json"
    catalogue = json.loads(reference.read_text())["types"]
    names = {0: {"Rhombicosidodecahedron"}, 1: {"Gyrate Rhombicosidodecahedron"},
             2: {"Metabigyrate Rhombicosidodecahedron", "Parabigyrate Rhombicosidodecahedron"},
             3: {"Trigyrate Rhombicosidodecahedron"}}
    expected = {key: n for n, controls in names.items() for key, row in catalogue.items()
                if controls.intersection(row["catalogue"])}
    assert result == expected and len(result) == sum(map(len, names.values()))
    return result


if __name__ == "__main__":
    print(json.dumps(decagon_free_dodecahedra(), indent=2, sort_keys=True))
