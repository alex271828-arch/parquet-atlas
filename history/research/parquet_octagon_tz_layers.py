"""Closability of the T/Z layers on the fifth anchored octagon belt.

The four corner-only panels are triangles. On the octagon use twelve
directions, multiples of pi/6, with seed side directions 11,1,2,3,5,7,8,9.
The two sides in directions 2,8 grow towards the opposite rim. Each of
the six odd sides shrinks; T means it disappears and Z means it persists.
All lateral legs have one common length. Both trivalent seed sectors have
the same spoke inclination up to reflection; the parallel bases of each
trapezoid, or common tip of each triangle, give the same upper height
along the cycle. Thus the opposite rim lies in a parallel plane.

If the convex polyhedron continues beyond this plane, it continues above
every rim vertex: join any higher point to each vertex. The sectors below
the plane sum to pi at each vertex. The two remaining faces required above
it cannot cross a 6--12 transition (parquet_eleven_333_upper_links).
Otherwise the section is one exposed face. In either case the cyclic rim
word has to be allowed: the two constant possibilities are already allowed.

The shortening argument of parquet_eleven_333_layer.tex applies to the seed
with the parities interchanged. Every odd-direction side touches a 120-degree
corner, at which all incident tile sectors are triangular-grid sectors.
Along each straight boundary side the only splits are 90+90, 60+120, and
60+60+60. The grid therefore propagates along every odd side, and the two
even sides have rectangular cells after the switch at their 150-degree ends.
A 150-degree corner must split as 60+90: the sides of any unsplit
equiangular dodecagon would have to propagate to a 120-degree corner.

Normalize the common leg to 1. Move odd supporting lines inward by
t*sin(pi/3) and even lines by t, for 0 <= t <= 1. Vertices at 120 degrees
move on the grid bisectors; those at 150 degrees follow the divider between
rectangle and grid cell. Each odd edge loses t/2 at both ends, while even
lengths stay constant. As in the cited proof, local cuts in the incident
cells follow grid directions or rectangle axes. The surviving cells are
unchanged original tiles, rectangles, or convex triangular-grid polygons.
Each of the latter admits a parquet dissection by trimming its 60-degree
corners. Finiteness and nestedness give the same conclusion at the first
edge loss, including t=1. The shortened core is therefore parquet when
two-dimensional. Only the all-T case can produce a segment (the two
retained even directions are opposite). The directions of its boundary
are precisely 2,8 and the odd directions of the Z panels.
"""

from itertools import product

from parquet_eleven_333_layer import canonical_face, is_parquet_word, verify_slab
from parquet_eleven_333_upper_links import certify as certify_upper_links
from parquet_eleven_333_witnesses import interleave, verify_tiling
from parquet_trivalent_survey import FACES


ODD = (11, 1, 3, 5, 7, 9)
# Closing widths in the odd directions 1,3,5,7,9,11 on the opposite
# rim, followed by two boundary-cancellation certificates (rim, seed).
CERTIFICATES = {
    "TTTTTT": ((0,0,0,0,0,0), "TTTTTTTTTT", "TTTSTTTS"),
    "TZTZTZ": ((1,0,1,0,1,0), "TTSTTTTSTTSTTTS", "TTTTTSTTTTTSTTTS"),
    "TZZTZZ": ((1,1,0,1,1,0), "TTSTSTTTTSTTSTTTS", "TTTTTSTTTTSSTTTTTTT"),
    "TZZZZZ": ((2,1,1,1,2,0), "TTSSTSTSTTTSTSTSTTTTTSTTTS",
                "TTTTTTTSTTTTTTSTTTTTTTSSTTTTTTT"),
    "ZTTZTT": ((0,0,1,0,0,1), "TTSTTTTTSTTTS", "TTSTTTTTSTTTS"),
    "ZTZZZT": ((0,1,1,1,0,2), "TTSSTTTTSTSTSTTSTTTS", "TTSTTTSTTTTTTTSSTTTTTTT"),
    "ZZZZZZ": ((1,1,1,1,1,1), "TSTSTSTTTSTSTSTTTTTSTTTS", "TTTTSTTTTTTSTTTTTTTSSTTTTTTT"),
}


def canonical_pattern(pattern):
    return min("".join(pattern[(k+s*i) % 6] for i in range(6))
               for k in (0, 3) for s in (-1, 1))


def allowed(directions, mixed):
    ordered = sorted(directions)
    if len(ordered) == 2:
        return ordered[1] - ordered[0] == 6
    gaps = [(d - ordered[i-1]) % 12 for i, d in enumerate(ordered)]
    return (all(0 < gap < 6 and 12 % gap == 0 for gap in gaps)
            and is_parquet_word(tuple(12//gap for gap in gaps), mixed))


def census():
    assert certify_upper_links()["mixed_rim_forces_a_single_facet"]
    mixed = {canonical_face(f) for f in FACES}
    words = ["".join(p) for p in product("TZ", repeat=6)]
    rim, core = [], []
    for word in words:
        z = [d for d, c in zip(ODD, word) if c == "Z"]
        if allowed([*range(0, 12, 2), *z], mixed):
            rim.append(word)
            if allowed([2, 8, *z], mixed):
                core.append(word)
    representatives = {canonical_pattern(p) for p in core}
    assert representatives == set(CERTIFICATES)
    a = (0, 1, 0, 0, 1, 0)
    for word, (b, rim_proof, seed_proof) in CERTIFICATES.items():
        assert "".join("Z" if j else "T" for j in b[-1:]+b[:-1]) == word
        rim_sides = interleave(tuple(x+1 for x in a), b)
        seed_sides = interleave(a, tuple(x+1 for x in b))
        verify_tiling(rim_sides, rim_proof)
        verify_tiling(seed_sides, seed_proof)
        # Every remaining face is a unit triangle or a unit-legged
        # trapezoid on integer bases differing by one, tiled by unit triangles.
        verify_slab(rim_sides, seed_sides)
    def count(items):
        return {"indexed": len(items), "up_to_symmetry": len({canonical_pattern(p) for p in items})}
    return {"all_TZ": count(words), "rim_word": count(rim), "rim_and_seed_core": count(core),
            "closed_witnesses": sorted(representatives)}


if __name__ == "__main__":
    import json
    print(json.dumps(census(), indent=2))
