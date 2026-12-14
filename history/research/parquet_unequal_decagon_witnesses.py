"""Exact planar witnesses for the (3,3,3) belt on (6,12^2,6,12^6).

The six letters read shrinking panels in directions 0, 2, ..., 10.
In the unit-spoke examples every Z has upper width one and every T
has upper width zero. In the intervening odd directions the lower
widths are GROWING_BASE; directions 1 and 5 are missing at the seed.
Each T/S string replays a dissection by unit triangles and squares.
"""
from parquet_eleven_333_layer import canonical_face, verify_slab
from parquet_eleven_333_witnesses import interleave, verify_tiling


GROWING_BASE = (0, 2, 0, 1, 1, 1)
CERTIFICATES = {
    'TTTTTT': ('TTSTSTSTTSTTTS', 'TTTTTTTTTTTTTTTTTTT'),
    'TZZTZZ': ('TTSTTTSTTTSTTTTSTSTSTTSTTTS', 'TTSTTTSTSTTTSTSTTTTSSTTTTTTT'),
    'ZTTZTT': ('TTSSTTTTSTSTSTTSTTTS', 'TTTTTTTSTTTTSTTTTTSTTTS'),
    'ZZZZZZ': ('TTTTSTTTSTTTSTTTTTTSSTTTTSTSTSTTSTTTS', 'TSSTSSTSSTSTSTSSSTTTTTTTTTTTTTTTTTTT'),
}


def verify(patterns=CERTIFICATES):
    rows = []
    for pattern in patterns:
        lower_tiles, upper_tiles = CERTIFICATES[pattern]
        shrinking_rim = tuple(int(letter == 'Z') for letter in pattern)
        lower = interleave(tuple(w + 1 for w in shrinking_rim), GROWING_BASE)
        upper = interleave(shrinking_rim, tuple(w + 1 for w in GROWING_BASE))
        directions = [i for i, width in enumerate(lower) if width]
        seed_word = tuple(12 // ((d - directions[i-1]) % 12) for i, d in enumerate(directions))
        assert canonical_face(seed_word) == (6, 12, 12, 6) + (12,) * 6
        verify_tiling(lower, lower_tiles)
        verify_tiling(upper, upper_tiles)
        verify_slab(lower, upper)
        rows.append({
            'pattern': pattern, 'lower_direction_lengths': lower, 'upper_direction_lengths': upper,
            'lower_tiles': {'triangles': lower_tiles.count('T'), 'squares': lower_tiles.count('S')},
            'upper_tiles': {'triangles': upper_tiles.count('T'), 'squares': upper_tiles.count('S')},
        })
    return rows


if __name__ == '__main__':
    import json
    print(json.dumps(verify(), indent=2))
