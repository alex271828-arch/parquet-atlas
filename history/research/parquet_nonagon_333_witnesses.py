"""Exact square-and-triangle dissections for the four (3,3,3) layers on (6,12,12)^3.

The six shrinking directions 0,2,...,10 have lower and upper widths 1,0
for T and 2,1 for Z. The other six directions gain unit width. In each
certificate pair the first string tiles the nonagon and the second tiles
its opposite rim as a cap. The spoke length is one throughout.
"""
from parquet_eleven_333_layer import canonical_face, verify_slab
from parquet_eleven_333_witnesses import interleave, verify_tiling


GROWING_BASE = (0, 1, 0, 1, 0, 1)
CERTIFICATES = {
    'TTTTTT': ('TTSTTSTTTS', 'TTTTTTTTTTTTT'),
    'TTZTTZ': ('TTSTTTTSTTSTTTS', 'TTSTTTTSSTTTTTTT'),
    'TZZTZZ': ('TTTTSTTTTSTTTTSTTSTTTS', 'TTSTTTSTSTSTTTTTSTTTS'),
    'ZZZZZZ': ('TTTTSTTTSTTTSSTTTTTTTTTTTTSTTTS', 'TSTSSTSSTSTSTSSTTTTTTTTTTTTT'),
}


def verify(patterns=CERTIFICATES):
    rows = []
    for pattern in patterns:
        lower_tiles, upper_tiles = CERTIFICATES[pattern]
        rim_widths = tuple(int(c == 'Z') for c in pattern)
        lower = interleave(tuple(w + 1 for w in rim_widths), GROWING_BASE)
        upper = interleave(rim_widths, tuple(w + 1 for w in GROWING_BASE))
        directions = tuple(i for i, w in enumerate(lower) if w)
        labels = tuple(12 // ((d - directions[i-1]) % 12) for i, d in enumerate(directions))
        assert canonical_face(labels) == (6, 12, 12) * 3
        verify_tiling(lower, lower_tiles)
        verify_tiling(upper, upper_tiles)
        verify_slab(lower, upper)
        rows.append({
            'pattern': pattern, 'lower_direction_lengths': lower,
            'upper_direction_lengths': upper,
            'lower_tiles': {'triangles': lower_tiles.count('T'), 'squares': lower_tiles.count('S')},
            'upper_tiles': {'triangles': upper_tiles.count('T'), 'squares': upper_tiles.count('S')},
        })
    return rows


if __name__ == '__main__':
    import json
    print(json.dumps(verify(), indent=2))
