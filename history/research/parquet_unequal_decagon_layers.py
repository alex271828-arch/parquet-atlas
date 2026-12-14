"""Rim and base-shortening census on (6,12^2,6,12^6) for the (3,3,3) belt.

Directions j are measured in steps of 30 degrees. The seed omits j=1,5.
The six letters read j=0,2,...,10: a shrinking panel has upper width zero
for T and positive for Z. Each odd panel gains one common spoke length.
An absent odd direction at the base gives a corner-only triangle. Thus
the upper rim has all six odd directions, plus the surviving even ones.
The transferred mixed-rim link test forces a mixed rim to be one facet.

For the base shortening lemma (parquet_eleven_333_layer.tex), the inward
displacements of the even and odd lines are t*sin(60 degrees) and t.
At each of the two 120-degree vertices the even lines lie in the same
triangular grid; the mover is their bisector. In the two intervening
runs of 150-degree vertices, the boundary dissection alternates between
grid cells and rectangles, switching at every 60+90 split. An unsplit
dodecagon corner would propagate to an incompatible 120-degree corner.
There are respectively two and six switches, so both runs end in the
required grid class. At all the 150-degree vertices, the mover follows
the divider of the grid and rectangular sectors. The same nested-cell
argument therefore shortens every even side by t and preserves all odd
widths, through the first side loss. Use t=1 in common-spoke units.
The four fixed odd directions already span the plane, and their largest
gap is 120 degrees. The resulting positive-area polygon must have a
catalogued angle word; all face words are allowed for this planar core.
"""
import argparse
import json
from functools import cache
from itertools import product

from parquet_belt_analysis import analyze_document
from parquet_decagon_333_layers import (
    EVEN, FACE as SYMMETRIC_DECAGON, MIXED_WORDS, ODD, RETIRED as EARLIER_WORDS,
    canonical_face, direction_word, is_parquet_word,
)
from parquet_eleven_333_upper_links import certify as upper_links


FACE = (6, 12, 12, 6) + (12,) * 6
MISSING = frozenset((1, 5))
GROWING = ODD - MISSING
RETIRED = EARLIER_WORDS | {canonical_face(SYMMETRIC_DECAGON)}
ARM = ((3, 6), (6, 3))
BELT = ((3, 3, 3),) + ARM + ((3, 3, 3),) + ARM * 3


@cache
def direction_symmetries(missing):
    return tuple((s, d) for s in range(0, 12, 2) for d in (1, -1)
                 if {(s+d*j) % 12 for j in missing} == missing)


def canonical_pattern(pattern, missing=MISSING):
    return min(''.join(pattern[(s//2+d*i) % 6] for i in range(6))
               for s, d in direction_symmetries(missing))


def first_panel_patterns(face=FACE, belt=BELT, missing=MISSING, retired=RETIRED):
    """Read T and Z from the general census, retaining the project's indexing."""
    row = analyze_document({'seed': face, 'corner_states': belt, 'excluded_face_words': retired})
    if row['status'] == 'excluded':
        return set()
    # Direction 2 starts just after omitted direction 1, at the seed's index 0.
    ordered = tuple(j % 12 for j in range(2, 14) if j % 12 not in missing)
    assert face == tuple(12 // ((j-ordered[i-1]) % 12) for i, j in enumerate(ordered))
    triangle, shrinking, growing = (3, 3, 3), (3, 3, 6, 6), (6, 6, 3, 3)
    patterns = set()
    for assignment in row['survivors']:
        panels = dict(zip(ordered, assignment['edge_words']))
        assert all(panels[j] == growing for j in ODD - missing)
        assert all(panels[j] in (triangle, shrinking) for j in EVEN)
        assert assignment['corner_words'] == tuple(triangle if x == 6 else () for x in face)
        pattern = ''.join('T' if panels[j] == triangle else 'Z' for j in sorted(EVEN))
        patterns.add(canonical_pattern(pattern, missing))
    assert len(patterns) == row['after_positive_lengths']['up_to_symmetry']
    return patterns


def counts(patterns, missing=MISSING):
    return {'indexed': len(patterns), 'up_to_symmetry': len({canonical_pattern(p, missing) for p in patterns})}


def layer_census(face=FACE, belt=BELT, missing=MISSING, retired=RETIRED, *, include_retired=False):
    """Search the residual class, or reproduce the inclusive comparison census."""
    growing = ODD - missing
    assert direction_word(EVEN | growing) == canonical_face(face)
    retired = {canonical_face(tuple(w)) for w in retired}
    excluded = set() if include_retired else retired
    representatives = first_panel_patterns(face, belt, missing, excluded)
    all_patterns = [''.join(chars) for chars in product('TZ', repeat=6)
                    if canonical_pattern(chars, missing) in representatives]
    links = upper_links()
    assert links['mixed_rim_forces_a_single_facet'] and links['dodecagonal_rim_forces_a_single_facet']

    rim_pass, eligible_rims, core_pass, eligible_layers = [], [], [], []
    rim_candidates, layers = [], []
    for pattern in all_patterns:
        residual = {2*i for i, letter in enumerate(pattern) if letter == 'Z'}
        rim = direction_word(ODD | residual)
        # Only the hexagonal cross-section can continue without becoming a facet.
        if rim in excluded and rim != (6,)*6:
            continue
        if not is_parquet_word(rim, MIXED_WORDS):
            continue
        # No gap exceeds four direction steps, even when every even side vanishes.
        core = direction_word(growing | residual)
        rim_pass.append(pattern)
        if rim not in retired or rim == (6,)*6:
            eligible_rims.append(pattern)
        record = {'pattern': pattern, 'rim_word': rim, 'core_word': core,
                  'retired_rim': rim in retired}
        representative = pattern == canonical_pattern(pattern, missing)
        if representative:
            rim_candidates.append(record)
        if not is_parquet_word(core, MIXED_WORDS):
            continue
        core_pass.append(pattern)
        if rim not in retired or rim == (6,)*6:
            eligible_layers.append(pattern)
        if representative:
            layers.append(record)
    result = {'seed': face, 'zero_seed_directions': sorted(missing),
            'shrinking_directions': sorted(EVEN),
            'after_panel_tests': counts(all_patterns, missing), 'after_rim_word': counts(rim_pass, missing),
            'after_rim_word_and_exclusions': counts(eligible_rims, missing),
            'after_core_word': counts(core_pass, missing),
            'after_core_word_and_exclusions': counts(eligible_layers, missing),
            'rim_candidates': rim_candidates, 'layers': layers}
    if not include_retired:
        result['excluded_face_words'] = sorted(excluded)
    return result


def parse_include_retired():
    parser = argparse.ArgumentParser(description="Enumerate the residual class of the marked seed.")
    parser.add_argument('--include-retired', action='store_true',
                        help='reproduce the historical inclusive census for comparison')
    return parser.parse_args().include_retired


if __name__ == '__main__':
    print(json.dumps(layer_census(include_retired=parse_include_retired()), indent=2))
