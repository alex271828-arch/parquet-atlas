"""First layers on the (3,3,3) belt of the symmetric decagon (6,12^4)^2.

Index twelve directed edges counterclockwise in steps of 30 degrees.
The seed has zero widths in directions 1 and 7. Each even direction
shrinks by one common spoke length, and each odd direction grows by it.
The two growing panels born at the 120-degree corners are triangles.
The four other growing panels are expanding (6,6,3,3) trapezoids.

The spoke-cosine and outer-tip tests from parquet_eleven_333_outer apply
at each shrinking panel. No such panel joins two exceptional corners.
The parallel bases of the trapezoids and the equal legs of each triangle
give one common leg length around the band. The seed links fix its
inclination up to reflection at each end. Hence the rim is horizontal.
At every rim vertex the lower sectors total 180 degrees. Continuing above
a mixed rim would give an upper transition on a 6--12 edge, excluded by
the finite two-sector test in parquet_eleven_333_upper_links.

For the necessary seed shortening test, apply the argument in
parquet_eleven_333_layer.tex to the present angle word. The two sides
adjacent to each 120-degree corner have even directions. There, the
incident sectors are 120 or 60+60 and are triangular-grid sectors. On a
straight side the only nontrivial partitions of 180 are 90+90, 60+120
and 60+60+60, so the grid or rectangle class propagates along that side.
A 150-degree corner splits into 60+90: an unsplit dodecagonal cell would
have to continue along both boundary edges and at successive corners until
it encounters a 120-degree corner. The split switches the two classes;
there are four such switches from one exceptional corner to the next.
Thus even sides carry grid cells and the four odd sides carry rectangles.

Shortening the even edges by t translates their supporting lines inward
by t*sin(60 degrees) and the odd lines by t. Each 150-degree vertex
follows the divider of its rectangle and grid cell; each exceptional
vertex follows the triangular-grid bisector. At small increments of t
all cuts therefore follow grid directions or rectangle axes in the
incident cells. The nested-cell continuation and first-side-loss limit in
the shortening lemma apply at both exceptional corners. Any nonempty
two-dimensional grid cell is parquet by trimming its 60-degree corners
to an equiangular hexagon. In the normalized layers t=1 is at or before
the first side loss; the four positive odd edges already span the plane.
The directions left in that core must give a permitted face word. The core
is a planar test polygon, so the full face dictionary applies to its word.
"""
from itertools import product

from parquet_eleven_333_layer import canonical_face, is_parquet_word
from parquet_eleven_333_outer import certify as outer_links
from parquet_eleven_333_upper_links import certify as upper_links
from parquet_trivalent_survey import FACES


FACE = ((6,) + (12,) * 4) * 2
EVEN = frozenset(range(0, 12, 2))
ODD = frozenset(range(1, 12, 2))
MISSING = frozenset((1, 7))
GROWING = ODD - MISSING
MIXED_WORDS = {canonical_face(word) for word in FACES}
RETIRED = {canonical_face(word) for word in FACES if 30 in word}
RETIRED.update((canonical_face((6, 6, 12, 12) * 2), canonical_face((6,) + (12,) * 10)))

# Index maps on directed sides include the reversal of polygon traversal.
# Preserve the two missing directions and the six even shrinking positions.
SYMMETRIES = tuple((shift, sign) for shift in range(0, 12, 2) for sign in (1, -1)
                   if {(shift + sign * j) % 12 for j in MISSING} == MISSING)


def canonical_pattern(pattern):
    return min(''.join(pattern[(shift // 2 + sign * i) % 6] for i in range(6))
               for shift, sign in SYMMETRIES)


def direction_word(directions):
    ordered = sorted(directions)
    gaps = [(j - ordered[i-1]) % 12 for i, j in enumerate(ordered)]
    assert len(gaps) >= 3 and all(0 < gap < 6 and 12 % gap == 0 for gap in gaps)
    return canonical_face(tuple(12 // gap for gap in gaps))


def layer_census():
    assert direction_word(EVEN | GROWING) == canonical_face(FACE)
    assert len(SYMMETRIES) == 4
    # The two missing odd directions are corner-only panels. A missing
    # neighbour has seed label 3; an existing growing panel has label 6.
    flanks = {tuple(3 if (j+d) % 12 in MISSING else 6 for d in (-1, 1))
              for j in EVEN}
    assert flanks == {(3, 6), (6, 3), (6, 6)}
    links = outer_links()
    assert links['forced_corner_only_face'] == (3, 3, 3)
    assert links['forced_face_across_every_6_6_edge'] == (6, 6, 3, 3)
    assert set(links['possible_faces_across_each_3_3_edge']) == {(3, 3, 3), (3, 3, 6, 6)}
    assert upper_links()['mixed_rim_forces_a_single_facet']

    all_patterns = [''.join(p) for p in product('TZ', repeat=6)]
    rim_pass, core_pass, layers = [], [], []
    for pattern in all_patterns:
        residual = {2*i for i, c in enumerate(pattern) if c == 'Z'}
        rim = direction_word(ODD | residual)
        if not is_parquet_word(rim, MIXED_WORDS):
            continue
        rim_pass.append(pattern)
        core = direction_word(GROWING | residual)
        if not is_parquet_word(core, MIXED_WORDS):
            continue
        core_pass.append(pattern)
        if pattern == canonical_pattern(pattern):
            layers.append({'pattern': pattern, 'rim_word': rim, 'core_word': core,
                           'retired_rim': rim in RETIRED})

    def counts(patterns):
        return {'indexed': len(patterns), 'up_to_symmetry': len({canonical_pattern(p) for p in patterns})}

    assert {canonical_pattern(p) for p in core_pass} == {r['pattern'] for r in layers}
    return {'seed': FACE, 'shrinking_directions': sorted(EVEN),
            'zero_seed_directions': sorted(MISSING),
            'after_panel_tests': counts(all_patterns), 'after_rim_word': counts(rim_pass),
            'after_core_word': counts(core_pass), 'indexed_after_core_word': core_pass,
            'layers': layers}


if __name__ == '__main__':
    import json
    print(json.dumps(layer_census(), indent=2))
