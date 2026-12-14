"""Higher bands for the (3,3,3) belt of (6,12^2,6,12^6).

The mixed rims and the equiangular dodecagon close immediately by the
existing upper-link test. Only TTTTTT exposes a hexagon. Take the
first-layer spokes as units and index the six growing directions by j.
The hexagon widths are 1+b_j, with b_0=b_2=0 and other b_j positive.
Since the six even seed edges are all unit and sum to zero, the six
b_j also close. In the basis of the first two hexagon directions the
other four directions are (-1,1), (-1,0), (0,-1), (1,-1). Thus
b_3=b_5 and b_1=b_4+b_5.

The hexagon supports an alternating band of three shrinking panels and
three rectangles. In each parity at least one shrinking panel lies over
a growing trapezoid, excluding the (3,5) alternative by strict convexity.
For (3,4) the three shrinking widths all decrease by the same spoke length.
The minimum is reached twice in each parity. The even parity collapses
edges 0 and 2 at length 1, the odd parity edges 3 and 5 at length 1+b_3.
Shorter positive lengths give a hexagonal top in each parity.

At ordinary terminal vertices lower sectors use 210 degrees. A further
cap would require two sectors with sum strictly between 120 and 150
degrees. At each collapsed pair of spoke endpoints, two rectangles
and a triangle already use 240 degrees. Thus both terminal rims must
cap immediately. With rational witness widths the sloping panels and
tops in triangular-grid directions can be dissected into equilateral
triangles, and the rectangular faces are parquet. Only the identity
and j -> 2-j preserve the pair of missing directions; each preserves
parity. The extended models have a unique decagonal facet.
"""
from parquet_decagon_333_ends import hex_band_at_length
from parquet_eleven_333_layer import canonical_face
from parquet_eleven_333_upper_links import certify as upper_links
from parquet_mixed_chains import REAL
from parquet_trivalent_ring import ANGLE, DEN


COLLAPSING = ((0, 2), (3, 5))


def certify():
    links = upper_links()
    assert links['mixed_rim_forces_a_single_facet']
    assert links['dodecagonal_rim_forces_a_single_facet']
    assert links['hexagon_strict_convexity_on_3_edge_and_alternate_edge'] == {
        4: [True, True], 5: [False, True]}
    assert not any(ANGLE[6] < ANGLE[a]+ANGLE[b] < 2*DEN-ANGLE[6]-ANGLE[4]
                   for a in (3, 4, 5) for b in (3, 4, 5))
    assert 2*ANGLE[4]+3*ANGLE[3] == 2*DEN
    missing = set(COLLAPSING[0])
    symmetries = [(k, sign) for k in range(6) for sign in (-1, 1)
                  if {(k+sign*i) % 6 for i in missing} == missing]
    assert symmetries == [(0, 1), (2, -1)]
    for parity, pair in enumerate(COLLAPSING):
        shrinking = set(range(parity, 6, 2))
        assert shrinking - missing and set(pair) < shrinking
        active = [i for i in range(6) if i not in pair]
        word = tuple(6//((i-active[j-1]) % 6) for j,i in enumerate(active))
        assert canonical_face(word) == (3, 3, 6, 6)
    return {'word_with_upper_band': 'TTTTTT', 'strictly_higher_types': 4,
            'collapsing_rim_edges_by_shrinking_parity': COLLAPSING,
            'terminal_words': ((6,)*6, (3,3,6,6))}


def add_hex_band(vertices, hexagon, b, parity, collapsed):
    """Realize one of the four upper bands; b gives the lower growing widths."""
    if len(b) != 6 or parity not in (0, 1):
        raise ValueError("Expected six growing widths and an alternating parity.")
    b = tuple(map(REAL, b))
    assert b[0] == b[2] == 0 and all(REAL.gt(b[i], 0) for i in (1,3,4,5))
    assert b[3] == b[5] and b[1] == b[3]+b[4]
    widths = tuple(x+1 for x in b)
    pair = COLLAPSING[parity]
    limit = widths[pair[0]]
    assert all(widths[i] == limit if i in pair else REAL.gt(widths[i], limit)
               for i in range(parity, 6, 2))
    s = limit if collapsed else limit/2
    points, faces = hex_band_at_length(vertices, hexagon, widths, parity, s)
    assert canonical_face(faces[-1][1]) == ((3,3,6,6) if collapsed else (6,)*6)
    return points, faces
