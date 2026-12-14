"""Higher bands on the hexagonal rim of the symmetric decagon's (3,3,3) belt.

In the first rim a change from a 6 to a 12 excludes continuation. The
constant dodecagonal rim also closes immediately by its spoke-end links.
Only the all-triangle word, whose rim is a hexagon, can acquire a band.

Normalize the first-layer spokes to length 1. Rim edges i=0,...,5 lie
in directions (2i+1)*pi/6. Their lengths are 1+b_i, where b_0=b_3=0
and the other four are positive. In particular each parity contains two
ordinary growing trapezoids. On either of these, an upper 3-sector next
to an upper 5-sector would violate strict convexity of the common edge.
The alternating 3,4 band has three rectangles; the other three edges
lose a common length s. In each parity just one of them has length 1.
At s=1 that edge collapses; for 0<s<1 all three persist. The seed word's
half-turn exchanges parities and sends the collapsing edge 0 to 3.

At any ordinary vertex of the next rim the two existing sectors use 210
degrees. A higher cap would need two sectors with total strictly between
120 and 150 degrees, impossible. At a collapsed vertex two minimal
sectors together with the known 240 degrees already exhaust the budget.
The terminal face is thus forced. For rational witness lengths both this
face and the sloping triangles/trapezoids have rational sides in the
triangular grid and admit a triangular dissection after common scaling.
"""

from parquet_eleven_333_upper_links import certify as upper_links
from parquet_f_cap_witnesses import add, left, scale, sub
from parquet_mixed_chains import REAL
from parquet_trivalent_ring import ANGLE, DEN


def certify():
    """Return all possible higher bands, up to the seed half-turn."""
    links = upper_links()
    assert links['mixed_rim_forces_a_single_facet'] and links['dodecagonal_rim_forces_a_single_facet']
    assert links['hexagon_strict_convexity_on_3_edge_and_alternate_edge'] == {
        4: [True, True], 5: [False, True]}
    # At a 120-degree corner the additional pair must exceed the planar
    # angle, and its sum with the two lower sectors must be below 360.
    assert not any(ANGLE[6] < ANGLE[a]+ANGLE[b] < 2*DEN-ANGLE[6]-ANGLE[4]
                   for a in (3,4,5) for b in (3,4,5))
    assert 2*ANGLE[4]+3*ANGLE[3] == 2*DEN
    exceptional = {0,3}
    for phase in (0,1):
        shrinking = set(range(phase,6,2))
        assert len(shrinking & exceptional) == 1
        assert len(shrinking - exceptional) == 2
        assert {(i+3) % 6 for i in shrinking} == set(range(1-phase,6,2))
    return {'word_with_upper_band':'TTTTTT', 'strictly_higher_types':2,
            'terminal_words': ((6,)*6, (3,6,6,6,6))}


def add_hex_band(vertices, hexagon, b, parity, collapsed):
    """Return a copy of vertices extended by the second rim, and its new faces.

    The six hexagon indices are the counterclockwise starts of its six
    growing edges. The caller includes the lower panels and omits the
    horizontal hexagonal section from the final face list.
    """
    if len(hexagon) != 6 or len(b) != 6 or parity not in (0, 1):
        raise ValueError("Expected a six-edge hexagonal rim and an alternating parity.")
    assert b[0] == b[3] == 0 and all(REAL.gt(REAL(b[i]),0) for i in (1,2,4,5))
    width = [REAL(w+1) for w in b]
    s = REAL(1) if collapsed else REAL(1)/2
    assert {i for i in range(parity, 6, 2) if width[i] == s} == ({3*parity} if collapsed else set())
    return hex_band_at_length(vertices, hexagon, width, parity, s)


def hex_band_at_length(vertices, hexagon, width, parity, s):
    """Build the alternating rectangle and 60-degree panel band on a horizontal hexagon."""
    if len(hexagon) != 6 or len(width) != 6 or parity not in (0, 1):
        raise ValueError("Expected a six-edge hexagonal rim and an alternating parity.")
    if not REAL.gt(s, 0) or any(not REAL.gt(w, 0) for w in width):
        raise ValueError("Rim widths and upper spokes must be positive.")
    height = vertices[hexagon[0]][2]
    assert all(vertices[v][2] == height for v in hexagon)
    direction = []
    for i,v in enumerate(hexagon):
        delta = sub(vertices[hexagon[(i+1)%6]][:2], vertices[v][:2])
        u = scale(delta, REAL(1)/width[i])
        assert u[0]*u[0]+u[1]*u[1] == 1
        direction.append(u)

    shrinking = set(range(parity, 6, 2))
    upper_lengths = [w-s if i in shrinking else w for i,w in enumerate(width)]
    if any(REAL.lt(w, 0) for w in upper_lengths):
        raise ValueError("An upper spoke exceeds a shrinking rim width.")
    active = [i for i in range(6) if upper_lengths[i] != 0]

    points = list(vertices)
    top = []
    for i,v in enumerate(hexagon):
        rect = (i-1)%6 if i in shrinking else i
        xy = add(vertices[v][:2], scale(left(direction[rect]), s/REAL(3).sqrt()))
        point = (*xy, height+s*(REAL(2)/3).sqrt())
        if point not in points:
            points.append(point)
        top.append(points.index(point))

    faces = []
    for i in range(6):
        j = (i+1)%6
        assert points[top[j]][:2] == add(points[top[i]][:2], scale(direction[i],upper_lengths[i]))
        ring = list(dict.fromkeys((hexagon[i],hexagon[j],top[j],top[i])))
        if i not in shrinking:
            word = (4,)*4
        elif len(ring) == 3:
            word = (3,)*3
        else:
            word = (3,3,6,6)
        faces.append((ring, word))
    terminal = tuple(6//((j-active[i-1])%6) for i,j in enumerate(active))
    faces.append(([top[i] for i in active], terminal))
    return points, faces
