"""Exact witnesses for 25 capped-prism types of the parquet heptagon Hp."""

import json
from hashlib import sha256
from itertools import product

from flint import ctx

from parquet_f_cap_witnesses import (
    add, canonical_map, capped_prism, scale, trig_tables, verify_geometry,
)


HP = (6, 6, 30, 5, 5, 5, 30)
HEIGHT = 10
# (width of the chosen prism wall, total cap-end decrease in each dimension)
CAPS = {
    "none": (10, 0),
    "rectangular_end": (10, 2),
    "apex": (10, 10),
    "vertical_ridge": (9, 9),
    "horizontal_ridge": (11, 10),
}


def pentagon(width_66, width_55, trig):
    """Clockwise equiangular pentagon with lengths L,B,S,S,B.

    Here L=width_66+1 and S=width_55. Reflection about the perpendicular
    bisector of the L-side cancels the y-components. The x-equation
    L+2 B cos(72 degrees)-2 S cos(36 degrees)=0 fixes B.
    """
    _, zero = trig[0]
    inner = width_66 + 1
    side = (2*width_55*trig[12][0] - inner)/(2*trig[24][0])
    vertices = []
    p = (zero, zero)
    for i, length in enumerate((inner, side, width_55, width_55, side)):
        vertices.append(p)
        p = add(p, scale(trig[(-24*i) % 120], length))
    return vertices, p, side


def model(kinds, trig, *, exact):
    width_66, width_55 = (CAPS[k][0] for k in kinds)
    pent, end, side = pentagon(width_66, width_55, trig)
    if exact:
        assert all(x == 0 for x in end)
    else:
        assert side > 0
    one, _ = trig[0]
    # Replace the horizontal L-edge by a one-row triangular-lattice strip.
    # The outer base has length L-1. Its two endpoints are v0 and v1.
    base = [(one/2, trig[20][1]), (one/2 + width_66, trig[20][1]),
            *pent[1:], pent[0]]
    caps = {i: CAPS[k] for i,k in zip((0,3), kinds) if k != "none"}
    return capped_prism(base, HP, HEIGHT, caps, trig)


def verify():
    ctx.prec = 192
    exact_trig, ball_trig = trig_tables()
    rows, unmarked = [], set()
    for kinds in product(CAPS, repeat=2):
        mesh = model(kinds, exact_trig, exact=True)
        balls = model(kinds, ball_trig, exact=False)
        verify_geometry(mesh, balls, exact_trig)
        vertices, faces = mesh
        code = canonical_map(faces)
        assert code not in unmarked
        unmarked.add(code)
        neighbors = [i for i,(cycle,_) in enumerate(faces) if i and min(cycle) < len(HP)]
        used = sum(k != "none" for k in kinds)
        assert len(neighbors) == len(HP) + 2*used
        edges = sum(len(cycle) for cycle,_ in faces)//2
        assert len(vertices) - edges + len(faces) == 2
        rows.append({
            "cap_kinds":kinds, "cap_wall_widths":[CAPS[k][0] for k in kinds],
            "cap_end_decreases":[CAPS[k][1] for k in kinds],
            "tilted_edges":[i for i,k in zip((0,3), kinds) if k != "none"],
            "V":len(vertices), "E":edges, "F":len(faces),
            "unmarked_canonical_map_sha256":sha256(repr(code).encode()).hexdigest(),
            "one_layer_neighbor_facet_indices":neighbors,
            "facets":[{"vertices":cycle,"corner_labels":labels} for cycle,labels in faces],
        })
    return {
        "marked_face":HP, "marked_facet_index":0, "opposite_facet_index":1,
        "prism_height":HEIGHT, "cap_sites_in_order":[0,3],
        "construction":"The edge-0 width plus one is L, and the edge-3 width is S. "
                       "The equiangular pentagon has side lengths L,B,S,S,B, with "
                       "B=(2 S cos(36 degrees)-L)/(2 cos(72 degrees)). A single row "
                       "of unit equilateral triangles added to the L-side supplies "
                       "the outer 6-6 edge of width L-1. Each cap's far rectangle "
                       "is reduced equally in both dimensions and may collapse to a ridge or point.",
        "one_layer_convention":"Other maximal facets sharing any vertex with the marked face.",
        "number_of_verified_unmarked_types":len(unmarked), "witnesses":rows,
    }


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
