"""Generate the octagon-containing empty-contact cores of the residual pass B.

The input parameters are faces and edges of an ordinary cube. A square cupola
may replace the top panel, and it may be cut parallel to its base. The census
is read only for the final comparison, after all parameters have been generated.
"""
from collections import Counter
from functools import cmp_to_key
from itertools import combinations, permutations, product
import gzip
import json

import numpy as np

from parquet_pass_b_vertex_parents import CoreTopology, OUT
from parquet_rim10_search_topology import map_code


CORNERS = tuple(product((-1, 1), repeat=3))
PANELS = tuple(tuple(sign if k == axis else 0 for k in range(3))
               for axis in range(3) for sign in (-1, 1))
EDGES = tuple(n for n in product((-1, 0, 1), repeat=3) if n.count(0) == 1)
TOP, BOTTOM = (0, 0, 1), (0, 0, -1)


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def incidence_mask(items, direction, value):
    return sum(1 << j for j, n in enumerate(items) if dot(n, direction) == value)


BORDER = tuple(incidence_mask(EDGES, n, 1) for n in PANELS)
STARS = [(v, incidence_mask(EDGES, v, 2), incidence_mask(PANELS, v, 1)) for v in CORNERS]


def symmetries(cupola):
    for axes in permutations(range(3)):
        for signs in CORNERS:
            def image(n):
                return tuple(signs[i]*n[j] for i, j in enumerate(axes))
            if not cupola or image(TOP) == TOP:
                yield ([PANELS.index(image(n)) for n in PANELS],
                       [EDGES.index(image(n)) for n in EDGES])


def move_mask(mask, permutation):
    return sum(1 << j for i, j in enumerate(permutation) if mask >> i & 1)


def parameters(cupola):
    """One representative of each admissible parameter orbit, including mirrors."""
    group = list(symmetries(cupola))
    seen = set()
    top_edges = BORDER[PANELS.index(TOP)]
    for panels in ((0, 1 << PANELS.index(BOTTOM)) if cupola else range(1 << 6)):
        mandatory = 0
        for i, border in enumerate(BORDER):
            if panels >> i & 1:
                mandatory |= border
        for edges in range(1 << 12):
            if edges & mandatory != mandatory or (panels, edges) in seen:
                continue
            if cupola and edges & top_edges:
                continue
            # Each bevel adds a side to the vertex triangle. Each incident
            # rectangular panel consumes a side where two 120-degree corners meet.
            if not any((edges & star).bit_count() - (panels & fan).bit_count() == 2
                       for v, star, fan in STARS if not cupola or v[2] < 0):
                continue
            seen.update((move_mask(panels, g), move_mask(edges, h)) for g, h in group)
            yield panels, edges


NORMALS = np.array((*PANELS, *CORNERS, *EDGES), dtype=np.int64)
TRIPLES = np.array(list(combinations(range(len(NORMALS)), 3)))
a, b, c = NORMALS[TRIPLES].transpose(1, 0, 2)
COFACTORS = np.stack((np.cross(b, c), np.cross(c, a), np.cross(a, b)), axis=1)
DETERMINANTS = (a * COFACTORS[:, 0, :]).sum(axis=1)


def facet_ring(points, indices, normal):
    """Order the vertices of a strictly convex planar facet by exact comparisons."""
    relative = points[indices]*len(indices) - points[indices].sum(axis=0)
    axis = relative[0]
    xy = np.column_stack((relative @ axis, relative @ np.cross(normal, axis))).tolist()
    def compare(i, j):
        x, y = xy[i]
        u, v = xy[j]
        half = y < 0 or (y == 0 and x < 0)
        other = v < 0 or (v == 0 and u < 0)
        if half != other:
            return 1 if half else -1
        turn = x*v - y*u
        return (turn < 0) - (turn > 0)
    return tuple(int(indices[j]) for j in sorted(range(len(indices)), key=cmp_to_key(compare)))


def angle_word(points, ring):
    corners = points[list(ring)]
    word = []
    for u, v in zip(np.roll(corners, 1, axis=0)-corners, np.roll(corners, -1, axis=0)-corners):
        scalar = int(u @ v)
        square = int(u @ u)*int(v @ v)
        assert square > 0
        if scalar == 0:
            word.append(4)
        elif 4*scalar**2 == square:
            word.append(3 if scalar > 0 else 6)
        else:
            assert scalar < 0 and 2*scalar**2 == square
            word.append(8)
    return tuple(word)


def cube_shell(panels, edges):
    """Intersect the chosen supporting half-spaces, in doubled integer coordinates."""
    deep = [n for j, n in enumerate(PANELS) if panels >> j & 1]
    active = [*range(14), *(14+j for j in range(12) if edges >> j & 1)]
    corner_counts = [sum(dot(n, d) == 1 for d in deep) for n in CORNERS]
    edge_counts = [sum(dot(n, d) == 1 for d in deep) for n in EDGES]
    heights = np.array([100]*6 + [300 - (4*(k+1) if k else 8) for k in corner_counts]
                       + [200 - (4*k if k else 1) for k in edge_counts])
    use = np.isin(TRIPLES, active).all(axis=1) & (DETERMINANTS != 0)
    det = DETERMINANTS[use]
    numerators = (COFACTORS[use] * heights[TRIPLES[use]][:, :, None]).sum(axis=1)
    numerators *= np.sign(det)[:, None]
    det = np.abs(det)
    inside = (numerators @ NORMALS[active].T <= det[:, None]*heights[active]).all(axis=1)
    nums, den = 2*numerators[inside], det[inside, None]
    assert np.all(nums % den == 0)
    points = np.unique(nums // den, axis=0)
    faces = []
    for j in active:
        n = NORMALS[j]
        indices = np.flatnonzero(points @ n == 2*heights[j])
        assert len(indices) >= 3
        ring = facet_ring(points, indices, n)
        faces.append((ring, angle_word(points, ring)))
    return faces, points


def attach_cupola(shell, points, cut):
    faces = list(shell)
    top = PANELS.index(TOP)
    ring, word = faces.pop(top)
    assert word == (8,)*8
    if np.count_nonzero(points[ring[0]] != points[ring[1]]) != 1:
        ring = ring[1:] + ring[:1]
    # Straight sides bear the triangles. Each consecutive pair of rim
    # vertices on such a side reaches one top vertex in the whole cupola.
    start = len(points)
    upper = [start+(j if cut else j//2) for j in range(8)]
    for j in range(8):
        k = (j+1) % 8
        face = tuple(dict.fromkeys((ring[j], ring[k], upper[k], upper[j])))
        word = (4,)*4 if j % 2 else ((3,3,6,6) if cut else (3,)*3)
        faces.append((face, word))
    size = 8 if cut else 4
    faces.append((tuple(range(start, start+size)), (size,)*size))
    return faces


def generate():
    maps, cubes, cupolas = set(), Counter(), Counter()
    for cupola in (False, True):
        for panels, edges in parameters(cupola):
            shell, points = cube_shell(panels, edges)
            for cut in ((False, True) if cupola else (False,)):
                faces = attach_cupola(shell, points, cut) if cupola else shell
                assert any(sorted(w) == [3,6,6,6,6] for _, w in faces)
                code = map_code(faces, None)
                assert code not in maps
                maps.add(code)
                if cupola:
                    cupolas[panels.bit_count(), cut] += 1
                else:
                    cubes[panels.bit_count()] += 1
    return maps, cubes, cupolas


def audit():
    maps, cubes, cupolas = generate()
    ledger = json.loads((OUT/'contact-atlas.json').read_bytes())
    empty, = (r['cores'] for r in ledger['classes'] if not r['sites'])
    with gzip.open(OUT/'residual-core-codes.json.gz', 'rt') as source:
        stored = json.load(source)
    expected = set()
    for uid in empty:
        code = tuple(map(tuple, stored[uid]))
        t = CoreTopology(code)
        if any(all(t.label[d] == 8 for d in f) for f in t.faces):
            expected.add(code)
    assert maps == expected
    return dict(cube_by_rectangular_panels=dict(sorted(cubes.items())),
                cupola_by_bottom_and_cut={str(k):v for k,v in sorted(cupolas.items())},
                exact_distinct_maps=len(maps))


if __name__ == '__main__':
    print(json.dumps(audit(), indent=2))
