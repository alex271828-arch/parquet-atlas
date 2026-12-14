"""Complete first-layer census for the (3,3,3) eleven-gon belt.

Run with Python 3.10 and python-flint. The shortening lemma in the companion
note proves that a second, inner angle word is necessary for any parquet base.
"""

import json
from itertools import product

from parquet_eleven_333_outer import certify as outer_links
from parquet_eleven_333_witnesses import verify as planar_witnesses
from parquet_eleven_belts import FACE, certify as belt_census
from parquet_eleven_layers import assignment_counts
from parquet_hp_outer import neighbors, words
from parquet_mixed_chains import REAL, trig
from parquet_trivalent_ring import totals
from parquet_trivalent_survey import FACES, relabel


def canonical_face(word):
    return min(relabel(word, i, sign) for sign in (-1, 1) for i in range(len(word)))


def core_word(pattern):
    # Shorten each even edge by the common spoke length. The five odd
    # edges persist. Of the even edges precisely the trapezoid bases persist.
    directions = sorted({1, 3, 5, 7, 9} | {2*i for i, c in enumerate(pattern) if c == 'Z'})
    turns = [(b-a) % 12 for a, b in zip(directions, directions[1:] + directions[:1])]
    assert all(12 % turn == 0 for turn in turns)
    return tuple(12//turn for turn in turns)


def is_parquet_word(word, mixed):
    return (len(word) == word[0] and len(set(word)) == 1) or canonical_face(word) in mixed


def closed_shrinking_widths(pattern):
    """Small closed triangular-lattice polygon, allowing a segment or a point."""
    choices = [(0,) if c == 'T' else (1, 2) for c in pattern]
    for a in product(*choices):
        if a[0]-a[3] == a[2]-a[5] == a[4]-a[1]:
            return a
    raise ValueError(pattern)


def verified_slab_rings(lower, upper):
    """Return the two exact 3-D vertex walks, retaining repeated vertices on collapsed sides."""
    c12, sine = trig(12, True)
    cosine = -c12  # cosine and sine of the 30-degree turn
    lower_points, upper_points = [], []
    p, q = (REAL(0), REAL(0)), (REAL(1)/2, cosine-1)
    first_lower, first_upper = p, q
    height_squared = 2*cosine-1
    u, v = REAL(1), REAL(0)
    directions = []
    for i, (bottom, top) in enumerate(zip(lower, upper)):
        directions.append((u, v))
        lower_points.append(p)
        upper_points.append(q)
        x, y = q[0]-p[0], q[1]-p[1]
        sign = -1 if i % 2 == 0 else 1
        # Both horizontal sections have the same edge direction (u,v).
        # The change in side length is sign, so the next spoke is displaced
        # by sign*(u,v). The tangential component fixes the panel angles.
        assert x*x+y*y+height_squared == 1 and 2*(u*x+v*y) == -sign
        assert top - bottom == sign
        p = p[0]+bottom*u, p[1]+bottom*v
        q = q[0]+top*u, q[1]+top*v
        u, v = u*cosine-v*sine, u*sine+v*cosine
    assert p == first_lower and q == first_upper and REAL.gt(height_squared, 0)
    # A side plane meets the two cap planes in parallel supporting lines.
    # Its facet contains exactly the endpoints listed at those two levels.
    for ring in (lower_points, upper_points):
        for i, (u, v) in enumerate(directions):
            p, q = ring[i], ring[(i+1) % 12]
            for r in ring:
                side = u*(r[1]-p[1]) - v*(r[0]-p[0])
                if r in (p, q):
                    assert side == 0
                else:
                    assert REAL.gt(side, 0)
    height = height_squared.sqrt()
    return [(*p, REAL(0)) for p in lower_points], [(*q, height) for q in upper_points]


def verify_slab(lower, upper):
    """Verify coordinates of a convex flat-topped slab in the real algebraic numbers."""
    verified_slab_rings(lower, upper)


def census():
    states, = (r['corner_states'] for r in belt_census()['belts']
               if r['corner_states'][0] == (3, 3, 3))
    assert states == ((3, 3, 3),) + ((3, 6), (6, 3))*5
    edges = [words(s[-1], states[(i+1) % len(states)][0]) for i, s in enumerate(states)]
    corners = sorted({w for n in neighbors(3) for w in words(3, n)})
    raw = assignment_counts(edges, corners)
    remaining = assignment_counts([[w for w in domain if 30 not in w] for domain in edges],
                                  [w for w in corners if 30 not in w])
    links = outer_links()
    # At positive intermediate heights the section has twelve sides in
    # directions spaced by 30 degrees. The side born at v0 lies between
    # the last and first shrinking sides. Reflection therefore reverses
    # the six-letter pattern. A triangular side drops to zero at the rim.
    all_patterns = [''.join(chars) for chars in product('TZ', repeat=6)]
    mixed = {canonical_face(f) for f in FACES}
    examples = {row['panels']: row for row in planar_witnesses()}
    rows = []
    growing_bottom = (2, 1, 1, 1, 2, 0)
    for pattern in all_patterns:
        if pattern > pattern[::-1]:
            continue
        word = tuple(n for c in pattern for n in ((6,) if c == 'T' else (12, 12)))
        if not is_parquet_word(word, mixed):
            continue
        a = closed_shrinking_widths(pattern)
        lower = tuple(y for x, b in zip(a, growing_bottom) for y in (x + 1, b))
        upper = tuple(y for x, b in zip(a, growing_bottom) for y in (x, b + 1))
        assert lower[-1] == 0 and all(w > 0 for w in lower[:-1])
        verify_slab(lower, upper)
        # These lengths give a convex flat-topped angular model for every row.
        # Both twelve-step walks close since the even and odd subwalks do;
        # their interpolated lengths are strictly positive inside the slab.
        core = canonical_face(core_word(pattern))
        row = {'pattern': pattern, 'reflection_fixed': pattern == pattern[::-1],
               'rim_word': word, 'canonical_rim_word': canonical_face(word),
               'canonical_inner_word': core, 'passes_base_shortening': is_parquet_word(core, mixed),
               'flat_angular_model': {'lower_direction_lengths': lower,
                                      'upper_direction_lengths': upper,
                                      'height_squared': 'sqrt(3)-1'},
               'parquet_realization_verified': pattern in examples}
        if pattern in examples:
            witness = examples[pattern]
            verify_slab(witness['lower_direction_lengths'], witness['upper_direction_lengths'])
            row['parquet_witness'] = examples[pattern]
        rows.append(row)
    survivors = {r['pattern'] for r in rows if r['passes_base_shortening']}
    assert survivors == set(examples)
    # Cross-check the exclusions directly on all 64 indexed panel choices.
    indexed_core = [p for p in all_patterns if is_parquet_word(core_word(p), mixed)]
    assert {min(p, p[::-1]) for p in indexed_core} == survivors
    indexed = sum(1 if row['reflection_fixed'] else 2 for row in rows)
    fixed = sum(row['reflection_fixed'] for row in rows)
    return {
        'marked_face': FACE, 'corner_states': states,
        'shrinking_sites_in_order': [0, 2, 4, 6, 8, 10],
        'T': 'equilateral triangle', 'Z': 'trapezoid rooted at its two 60-degree corners',
        'raw_full_face_word_assignments': raw,
        'after_retiring_faces_containing_30': remaining,
        'outer_link_certificate': links,
        'after_panel_tests': totals(len(all_patterns), sum(p == p[::-1] for p in all_patterns)),
        'after_rim_word_test': totals(indexed, fixed),
        'candidates_by_number_of_triangles': {
            k: sum(row['pattern'].count('T') == k for row in rows) for k in range(7)},
        'after_base_shortening': totals(len(indexed_core), sum(p == p[::-1] for p in indexed_core)),
        'extendible_one_layer_types_up_to_reflection': len(survivors),
        'extendible_one_layer_types': sorted(survivors),
        'excluded_by_base_shortening_after_rim_test': [r['pattern'] for r in rows
                                                      if not r['passes_base_shortening']],
        'layers': rows,
    }


if __name__ == '__main__':
    print(json.dumps(census(), indent=2))
