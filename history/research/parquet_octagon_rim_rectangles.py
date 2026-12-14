"""Closed parquet witnesses for the rectangle cases in octagon belts 2 and 41.

Cap one or two opposite walls of an octagonal prism of height 2. The octagon
is an integer rectangle between two triangular-grid trapezoids. Modify each
chosen rectangular wall by placing a smaller parallel rectangle beyond it
and filling the sides with isosceles trapezoids. Either dimension of the
smaller rectangle may vanish, giving triangular faces. All side lengths
within the rectangles or on each 60/120 triangular grid are integers, so the
maximal faces admit unit-square and equilateral-triangle dissections.
"""

import json
from pathlib import Path

from flint import ctx

from parquet_f_cap_witnesses import capped_prism, oriented_faces, trig_tables, verify_geometry
from parquet_octagon_anchored import FACE


SOURCE = Path(__file__).resolve().parents[1] / 'output' / 'parquet-octagon-anchored-layers.json'
TRIANGLE = (3, 3, 3)
EDGE_TRAPEZOID = (3, 3, 6, 6)


def model(widths, caps, trig_table):
    # The octagon's two grid trapezoids have integer base widths w and b
    # or c. Their positive heights equal the leg (w-b or w-c) times sin(pi/3).
    # Their long bases meet the two long sides of the w-by-1 rectangle.
    one, zero = trig_table[0]
    b, c = widths
    w = max(b,c)+2
    y = -(w-b)*trig_table[20][1]
    top = y-one-(w-c)*trig_table[20][1]
    base = [(x*one/2,h) for x,h in
            ((-b,zero),(b,zero),(w,y),(w,y-one),(c,top),(-c,top),(-w,y-one),(-w,y))]
    return capped_prism(base, FACE, 2, caps, trig_table)


def marked_words(faces):
    """Recover every rooted word from the realized faces, including orientations."""
    n = len(FACE)
    sides, corners = [], []
    for i in range(n):
        j = (i+1)%n
        (cycle,word), = [(r,w) for r,w in faces[1:] if i in r and j in r]
        k = cycle.index(i)
        d = 1 if cycle[(k+1)%len(cycle)] == j else -1
        assert cycle[(k+d)%len(cycle)] == j
        sides.append((set(cycle), tuple(word[(k+d*t)%len(cycle)] for t in range(len(cycle)))))
    for i in range(n):
        alone = [(r,w) for r,w in faces[1:] if set(r)&set(range(n)) == {i}]
        if not alone:
            corners.append(())
            continue
        (r,w), = alone
        k = r.index(i)
        d = 1 if r[(k+1)%len(r)] in sides[i-1][0] else -1
        assert r[(k+d)%len(r)] in sides[i-1][0]
        corners.append(tuple(w[(k+d*j)%len(r)] for j in range(len(r))))
    return tuple(w for _,w in sides), tuple(corners)


def verified_models(row, tables):
    """Yield the layer index, cap kinds in wall order, and verified face cycles."""
    belt = tuple(map(tuple, row['corner_states']))
    modules = [j for j in (0,4) if len(belt[j]) == 3]
    for number, entry in enumerate(row['survivors'],1):
        edges = tuple(map(tuple, entry['edge_words']))
        corners = tuple(map(tuple, entry['corner_words']))
        if any(len(corners[i]) != len(corners[i+1]) for i in modules):
            continue
        widths, caps = [2,2], {}
        for i in modules:
            assert edges[i] in (TRIANGLE, EDGE_TRAPEZOID)
            assert (corners[i],corners[i+1]) in (
                (TRIANGLE, TRIANGLE), (EDGE_TRAPEZOID, (3,6,6,3)))
            # An inset of 2 collapses vertically to a triangular flank.
            # An inset of 1 retains a unit vertical side. The front edge
            # collapses horizontally exactly for triangular edge panels.
            inset = 2 if corners[i] == TRIANGLE else 1
            width = inset + int(edges[i] == EDGE_TRAPEZOID)
            widths[i//4], caps[i] = width, (width, inset)
        exact, balls = (model(widths,caps,t) for t in tables)
        verify_geometry(exact, balls, tables[0])
        vertices, faces = exact
        oriented_faces(faces)
        assert len(vertices)-sum(len(r) for r,_ in faces)//2+len(faces) == 2
        assert marked_words(faces) == (edges,corners)
        # The end section has width (width-inset) and height (2-inset).
        ends = {(False,False): 'apex', (False,True): 'vertical_ridge',
                (True,False): 'horizontal_ridge', (True,True): 'frustum'}
        kinds = tuple(ends[(width > inset, 2 > inset)] for width, inset in caps.values())
        yield number, kinds, faces


def check_row(row, tables):
    accepted = [number for number, _, _ in verified_models(row, tables)]
    return {'belt_index': row['belt_index'], 'closed_witness_indices': accepted}


def census(rows=None):
    if rows is None:
        rows = json.loads(SOURCE.read_text())['belts']
    with ctx.workprec(192):
        tables = trig_tables()
        return [check_row(r,tables) for r in rows if r['belt_index'] in (2,41)]


if __name__ == '__main__':
    print(json.dumps(census(), indent=2))
