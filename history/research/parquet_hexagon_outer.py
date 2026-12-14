"""Outer-link obstruction for the double-tilted belt of (3,30,5,5,5,30).

Run with Python 3.10 and python-flint. Once the top face is the translated
hexagon, the upper and lower tilted triangles on either side must meet at
their common tip. The two central corner faces there require incompatible
directions for their last shared edge.
"""

from itertools import combinations_with_replacement, product

from flint import arb, ctx, fmpq

from parquet_f6_outer_stars import three_sector_cosine
from parquet_trivalent_ring import ANGLE, DEN, trig_ball
from parquet_trivalent_survey import FACES


def possible_missing_pairs(known, gap_cos):
    """Allow every integer label for a single sector, then bound longer arcs."""
    remaining = 2*DEN - sum(ANGLE[n] for n in known)
    if remaining <= 0:
        return []
    assert remaining <= DEN  # at most two sectors, by positive defect
    gap = gap_cos.acos()
    assert gap > 0
    # A single sector would be pi - 2*pi/n for an integer n. In particular
    # this checks unbounded n when the known sectors consume exactly pi.
    n_single = 2*arb.pi() / (arb.pi() - gap)
    assert not n_single.contains_integer()
    # With two sectors each must be strictly below 120 degrees.
    pairs = []
    for a, b in combinations_with_replacement((3, 4, 5), 2):
        length = ANGLE[a] + ANGLE[b]
        if length < remaining:
            bound = arb.cos_pi_fmpq(fmpq(length, DEN))
            if not gap_cos < bound:
                assert gap_cos > bound
                pairs.append((a, b))
    return pairs


def certify():
    ctx.prec = 192
    # The upper horizontal face contains the consecutive corners 30,3,30
    # of the rectangular run. At either end the two walls on the vertical
    # edge meet at 108 + atan(sqrt(2)) degrees. A top corner of label 30
    # already has a 90-degree sector and must be trivalent (30,4,4), hence
    # would instead give a horizontal angle of 168 degrees between them.
    top_candidates = set()
    for word in FACES:
        for i,n in enumerate(word):
            if n == 3 and word[i-1] == word[(i+1) % len(word)] == 30:
                if 30 not in (word[i-2], word[(i+2) % len(word)]):
                    top_candidates.add(word)
    assert top_candidates == {(3, 30, 5, 5, 5, 30)}
    assert 3*arb.pi()/5 + arb(2).sqrt().atan() < 14*arb.pi()/15
    # The two base rays at the middle 5 are (c,+/-s,0). The upper-sign
    # tilted panel has outgoing ray w=(a,b,1/2), making 60 degrees with
    # its base ray at the prescribed fold. The middle spoke k lies in y=0.
    # Intersect the unit circle with a*k_x + k_z/2 = 1/2: the second
    # solution besides the nonconvex vertical branch gives the ray below.
    c = arb.cos_pi_fmpq(fmpq(3, 10))
    s = arb.sin_pi_fmpq(fmpq(3, 10))
    a = c/2 - s/arb(2).sqrt()
    half = arb(1)/2
    k_x = a/(a*a + half*half)
    k_z = 1 - 2*a*k_x
    assert k_z > half
    # The central face plane span(w,k) is neither vertical nor horizontal,
    # so the upper and lower central faces at a common P are distinct.
    assert k_x < 0 and s/2 + c/arb(2).sqrt() > 0
    # At the off-base edge w, the adjacent angles are both 60 degrees
    # and the dot product of their other boundary rays is c*k_x. At the
    # outer endpoint the corresponding bounding rays are perpendicular.
    central_cos = (4*c*k_x - 1)/3
    outer_cos = -arb(1)/3
    assert central_cos > -1 and central_cos < 0

    neighbors = {3}
    rooted_double_threes = set()
    for face in FACES:
        for i, n in enumerate(face):
            if n == 3:
                neighbors.update((face[i-1], face[(i+1) % len(face)]))
                if face[(i+1) % len(face)] == 3:
                    rooted_double_threes.add(face)
    assert neighbors == {3, 6, 12, 30}
    assert rooted_double_threes == {(3, 3, 6, 6)}
    # Across a tilted edge the two endpoint angles are 60 degrees: its
    # word is (3,3,6,6) or the equiangular triangle. Look at its outer
    # vertex P on ray w from the central corner. At P the adjoining
    # corner-only face can contribute any angle neighboring 3 in its word.
    surviving = []
    c6, s6 = trig_ball(6)
    for left in sorted(neighbors):
        ca, sa = trig_ball(left)
        gap = ca*c6 + sa*s6*central_cos
        assert not possible_missing_pairs((left, 6), gap)

    for left, right in product(sorted(neighbors), repeat=2):
        gap = three_sector_cosine(left, right, central_cos, outer_cos)
        missing = possible_missing_pairs((left, 3, right), gap)
        if missing:
            surviving.append((left, right, missing))
    assert surviving == [(3, 3, [(3, 3), (3, 4), (3, 5)])]

    # The face on the outer vertical edge has angle 3 at both its ends.
    # A trapezoid would give angle 6 at P, excluded above. A triangle
    # identifies the upper and lower P. Every one of its five sectors
    # is then 60 degrees, so the two central corner faces share the one
    # remaining ray from P. At the bottom face its unit direction is k-w
    # (the two angles on vP are both 60 degrees). The upper direction is
    # its reflection in the horizontal plane through P.
    ray_vertical = k_z - half
    assert ray_vertical > 0 and -ray_vertical < 0
    return {
        "spoke_dihedrals_degrees": [float(x.acos()*180/arb.pi())
                                   for x in (central_cos, outer_cos)],
        "surviving_outer_triangle_sectors": surviving,
        "vertical_components_at_shared_tip": [float(ray_vertical), -float(ray_vertical)],
        "double_tilted_belts_in_closed_polyhedra": 0,
    }


if __name__ == "__main__":
    print(certify())
