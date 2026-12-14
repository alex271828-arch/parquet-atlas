"""Exact parquet witnesses for the symmetric decagon's (3,3,3) first layers.

The six letters read the shrinking directions 0,2,...,10. The lower
width of each such panel exceeds its upper width by the unit spoke
length. The six odd directions grow by one, with two zero lower widths
at the opposite 120-degree seed corners. Each certificate is a sequence
of unit equilateral triangles (T) and unit squares (S), replayed by
exact oriented-boundary cancellation.
"""

from parquet_eleven_333_layer import canonical_face, verify_slab
from parquet_eleven_333_witnesses import interleave, verify_tiling


GROWING_BASE = (0, 1, 1, 0, 1, 1)
CERTIFICATES = {
    "TTTTTT": ((0, 0, 0, 0, 0, 0),
               "TTSTSTTSTTTS", "TTTTTTTTTTTTTTTT"),
    "TTZTTZ": ((0, 0, 1, 0, 0, 1),
               "TTSTSTTTTSTTSTTTS", "TTTTTSTTTTSSTTTTTTT"),
    "TZTZTZ": ((0, 1, 0, 1, 0, 1),
               "TTSTTTSTTTTSTSTTSTTTS", "TTSTTTSTSTTTTSSTTTTTTT"),
    "TZZZTZ": ((0, 1, 1, 1, 0, 2),
               "TTSTTTTTSTSTTTTSTTTTSTTSTTTS", "TTSTTTSSTSTTTTTTSSTTTTSTTTS"),
    "ZZZZZZ": ((1, 1, 1, 1, 1, 1),
               "TTTTSTTTSTTTSTTTSTSSTTTTTTTTTSTTTS", "TSSTSTSSTSSTSTSSTTTTTTTTTTTTTTTT"),
}


def verify():
    rows = []
    for pattern, (shrinking_rim, lower_proof, upper_proof) in CERTIFICATES.items():
        assert ''.join('Z' if w else 'T' for w in shrinking_rim) == pattern
        lower = interleave(tuple(w+1 for w in shrinking_rim), GROWING_BASE)
        upper = interleave(shrinking_rim, tuple(w+1 for w in GROWING_BASE))
        sides = [i for i, w in enumerate(lower) if w]
        seed = tuple(12 // ((d - sides[i-1]) % 12) for i, d in enumerate(sides))
        assert canonical_face(seed) == ((6,) + (12,)*4)*2
        verify_tiling(lower, lower_proof)
        verify_tiling(upper, upper_proof)
        verify_slab(lower, upper)
        rows.append({
            'pattern': pattern, 'lower_direction_lengths': lower, 'upper_direction_lengths': upper,
            'lower_tiles': {'triangles': lower_proof.count('T'), 'squares': lower_proof.count('S')},
            'upper_tiles': {'triangles': upper_proof.count('T'), 'squares': upper_proof.count('S')},
        })
    return rows


if __name__ == '__main__':
    import json
    print(json.dumps(verify(), indent=2))
