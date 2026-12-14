"""Completions above the first rim for the nonagon (6,12,12)^3.

The six odd directions of the first slab are the growing panels. Index them
by i=0,...,5. At even i the bottom width is zero, so the growing panel is a
triangle. At odd i it is a trapezoid. Mixed rims and the constant dodecagon
must close immediately by the existing upper-link test.

TTTTTT has hexagonal rim widths 1+b_i in units of the first spokes. The
six unit shrinking seed edges sum to zero. The three positive b_i therefore
form an equilateral triangle (their unit directions are 120 degrees apart).
Both parities of rim edges have constant width, 1 or 1+b_1.

At every growing panel, including one born at a seed corner, let d be the
horizontal projection of its starting spoke and u its edge direction. The
ending spoke projects to d+u. Equality of spoke lengths gives d.u=-1/2.
That ending spoke also starts the next, shrinking panel, so its projection
onto the next edge direction is 1/2. The next direction is 30 degrees from u.
Hence d.left(u)=(1-cos(30))/(2 sin(30))>0. Looking down from the rim edge
reverses this signed transverse component. All six lower fold cosines are
therefore 1-2/sqrt(3). This rules out the upper (3,5) pair even where all
three upper 3-edges lie on triangles.

The upper (3,4) band has three rectangles alternating with three shrinking
panels. All shrink by the same positive spoke length s. The three shrinking
edges either all remain or all collapse simultaneously. In the former case
the terminal hexagon corners have 210 degrees used below; two upper sectors
would have to sum strictly between 120 and 150 degrees. In the latter case
the terminal triangle corners already use 240 degrees and two upper sectors
would give at least 360 degrees. In either case a single terminal cap is
forced. The two phases are distinct, since the unique nonagonal face marks
the lower slab, whose alternating growing triangles and trapezoids distinguish
the parities. Rational widths give triangle-grid tops and sloping panels.
"""
from parquet_decagon_333_ends import hex_band_at_length
from parquet_eleven_333_upper_links import certify as upper_links
from parquet_mixed_chains import REAL, tri_cos, trig
from parquet_trivalent_ring import ANGLE, DEN


def certify():
    links = upper_links()
    assert links['mixed_rim_forces_a_single_facet']
    assert links['dodecagonal_rim_forces_a_single_facet']
    # Project the end spoke onto the next edge direction to determine the
    # signed component along the horizontal inward normal of a growing face.
    cos30, sin30 = -trig(12, True)[0], trig(12, True)[1]
    half = REAL(1)/2
    transverse = (half - half*cos30) / sin30
    lower_fold = -transverse / (1 - half*half).sqrt()
    assert lower_fold == 1 - 2/REAL(3).sqrt() and lower_fold == -tri_cos(12, 6, 3, True)
    allowed = {m: [bool(REAL.gt(tri_cos(6, a, b, True), -lower_fold))
                   for a, b in ((3,m), (m,3))] for m in (4,5)}
    assert allowed == {4: [True, True], 5: [False, True]}
    assert not any(ANGLE[6] < ANGLE[a]+ANGLE[b] < 2*DEN-ANGLE[4]-ANGLE[6]
                   for a in (3,4,5) for b in (3,4,5))
    assert 2*ANGLE[4]+3*ANGLE[3] == 2*DEN
    return {'word_with_upper_band': 'TTTTTT', 'strictly_higher_types': 4,
            'lower_fold_cosine_on_all_six_edges': '1-2/sqrt(3)',
            'collapsing_rim_edges_by_shrinking_parity': ((0,2,4), (1,3,5)),
            'terminal_words': ((6,)*6, (3,)*3)}


def add_hex_band(vertices, hexagon, b, parity, collapsed):
    """Build an upper band of the requested phase on the TTTTTT hexagon."""
    if len(b) != 6 or parity not in (0, 1):
        raise ValueError("Expected six growing widths and an alternating parity.")
    b = tuple(map(REAL, b))
    assert b[::2] == (0,0,0) and b[1] == b[3] == b[5] and REAL.gt(b[1], 0)
    widths = tuple(x+1 for x in b)
    limit = widths[parity]
    points, faces = hex_band_at_length(vertices, hexagon, widths, parity,
                                        limit if collapsed else limit/2)
    assert faces[-1][1] == ((3,)*3 if collapsed else (6,)*6)
    return points, faces
