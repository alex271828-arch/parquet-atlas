"""Exact realizations of the prism and the four crown caps over W."""
from hashlib import sha256
from itertools import product

from flint import ctx

from parquet_eleven_333_witnesses import verify_tiling
from parquet_f_cap_witnesses import (
    add, canonical_map, capped_prism, scale, trig_tables, verify_geometry,
)
from parquet_layer_links import angle
from parquet_mixed_chains import tri_cos


SEED = (3, 12, 12, 6, 6, 12, 12)
CROWN = 3
BASE_LENGTHS = (2, 2, 1, 0, 1, 0, 1, 2, 2, 0, 0, 0)
TILING = "TTTTSSTTTSS"
# (end form, prism height, decrease of each transverse dimension).
# Doubling the sample heptagon gives a crown of width two.
ENDINGS = (
    ("right prism", 2, 0),
    ("rectangular frustum", 2, 1),
    ("point", 2, 2),
    ("vertical ridge", 3, 2),
    ("horizontal ridge", 1, 1),
)


def horizontal_support():
    """Rule out a split upper link at both ends of a 3--12 chain edge."""
    pairs = {
        f: [(a, b) for a, b in product((3, 4, 5), repeat=2)
            if angle(f) < angle(a) + angle(b) < 1]
        for f in (3, 12)
    }
    assert set(pairs[3]) == {(3, 3), (3, 4), (3, 5), (4, 3), (5, 3)}
    assert set(pairs[12]) == {(3, 5), (5, 3)}
    cosines = {f: [tri_cos(f, a, b, True) for a, b in options]
               for f, options in pairs.items()}
    assert all(x != y for x, y in product(cosines[3], cosines[12]))
    return pairs


def heptagon(trig):
    one, zero = trig[0]
    point = (zero, zero)
    base = []
    for k, length in enumerate(BASE_LENGTHS):
        if length:
            base.append(point)
            point = add(point, scale(trig[-10*k], 2*length))
    # Arb uses enclosure arithmetic. Its closure follows from the exact
    # cyclotomic computation; containment verifies this second embedding.
    if hasattr(one, "contains"):
        assert all(t.contains(0) for t in point)
    else:
        assert point == (zero, zero)
    return base


def geometry():
    """Verify the five unmarked maps, the split-link test and the base tiling."""
    horizontal_support()
    dirs = [k for k, length in enumerate(BASE_LENGTHS) if length]
    assert tuple(12 // ((k-dirs[i-1]) % 12) for i, k in enumerate(dirs)) == SEED
    tiles = verify_tiling(BASE_LENGTHS, TILING)
    assert sorted(n for _, _, n in tiles) == [3]*7 + [4]*4

    with ctx.workprec(192):
        exact_trig, ball_trig = trig_tables()
        exact_base, ball_base = heptagon(exact_trig), heptagon(ball_trig)
        codes = set()
        rows = []
        for name, height, decrease in ENDINGS:
            caps = {CROWN: (2, decrease)} if decrease else {}
            exact = capped_prism(exact_base, SEED, height, caps, exact_trig)
            balls = capped_prism(ball_base, SEED, height, caps, ball_trig)
            verify_geometry(exact, balls, exact_trig)
            vertices, faces = exact
            code = canonical_map(faces)
            assert code not in codes
            codes.add(code)
            edges = sum(len(ring) for ring, _ in faces) // 2
            assert len(vertices) - edges + len(faces) == 2
            rows.append({
                "name": name, "prism_height": height, "crown_width": 2,
                "cap_dimension_decrease": decrease,
                "V": len(vertices), "E": edges, "F": len(faces),
                "base_facets": [0, 1], "base_vertices": list(range(len(SEED))),
                "unmarked_map_sha256": sha256(repr(code).encode()).hexdigest(),
                "faces": [{"vertices": ring, "angle_labels": word} for ring, word in faces],
            })
    return {
        "seed": SEED, "crown_edge_index": CROWN,
        "base_direction_lengths_before_doubling": BASE_LENGTHS,
        "unit_tiling_before_doubling": TILING, "types": rows,
    }


if __name__ == "__main__":
    import json
    print(json.dumps(geometry(), indent=2))
