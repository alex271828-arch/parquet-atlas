"""Analyze supplied belts of parquet face angles. Requires Python 3.10 and python-flint.

Examples from the project root:
  python3.10 research/parquet_belt_analysis.py --decagon 353
  python3.10 research/parquet_belt_analysis.py --input belt.json

JSON input: {"seed": [3,3,3], "corner_states": [[3,3],[3,3],[3,3]]}.
Each state lists the other sectors from the incoming to the outgoing seed edge.
New searches exclude the classified nonconstant words. Supply "excluded_face_words"
to override that set, or [] for an inclusive comparison. Set
"include_unrestricted_count" to true to also count unrestricted face assignments.
A census can supply "face" for "seed" and a "belts" list of corner-state records.
"""
import argparse
import json
import sys
from pathlib import Path

from flint import ctx

from parquet_belt_obstructions import blocking_edges
from parquet_belt_symmetry import assignment_counts, belt_symmetries
from parquet_belt_validation import InfeasibleBelt, validate_corners, validate_word
from parquet_decagon_333_layers import FACE as DECAGON, RETIRED
from parquet_face_domains import CLASSIFIED_NONCONSTANT, canonical_face, get_catalogue
from parquet_layer_belts import layer_spokes, layer_word_domains
from parquet_layer_lengths import layer_lengths
from parquet_layer_links import outer_link, outer_ring_ok
from parquet_octagon_layers import linked_assignments, orbit
from parquet_trivalent_survey import move_pattern, relabel


def decagon_belt(key):
    # The four consecutive 150-degree vertices alternate these two sectors.
    corners = {'44': ((4, 4), (4, 4)), '55': ((5, 5), (5, 4)),
               '333': ((3, 3, 3), (3, 6)), '343': ((3, 4, 3), (3, 8)),
               '353': ((3, 5, 3), (3, 10))}
    corner, pair = corners[key]
    return ((corner,) + (pair, pair[::-1]) * 2) * 2


def analyze(face, belt, excluded=CLASSIFIED_NONCONSTANT, *, include_unrestricted_count=False):
    """Analyze one supplied belt. A null closed_type_count denotes an open question."""
    if not isinstance(excluded, (tuple, list, set, frozenset)):
        raise ValueError("excluded_face_words must be a collection of face words")
    for word in excluded:
        validate_word(word)
    catalogue = get_catalogue(excluded)
    retired = catalogue.excluded
    result = {'seed': face, 'corner_states': belt, 'excluded_face_words': sorted(retired),
              'closed_type_count': None}
    try:
        validate_corners(face, belt)
    except InfeasibleBelt as error:
        return dict(result, status='excluded', reason=str(error), closed_type_count=0)

    face, belt = tuple(face), tuple(map(tuple, belt))
    if canonical_face(face) in retired:
        return dict(result, status='excluded', reason='The seed face is excluded.', closed_type_count=0)
    if any(len(s) > 3 for s in belt) or all(len(s) > 2 for s in belt):
        if (any(not catalogue.admits_edge(s[-1], belt[(i+1) % len(belt)][0])
                for i, s in enumerate(belt)) or
                any(not catalogue.neighbors(label) for s in belt for label in s[1:-1])):
            return dict(result, status='excluded', reason='No admissible whole-face assignment.',
                        closed_type_count=0)
        return dict(result, status='requires_fold_solver',
                    reason='This degree pattern requires a separate dihedral analysis.')

    group = belt_symmetries(face, belt)
    edges, corners = layer_word_domains(belt, catalogue)
    raw = assignment_counts(edges, corners, group)
    result['raw_after_exclusions'] = raw
    if include_unrestricted_count:
        before = raw
        if retired:
            full_edges, full_corners = layer_word_domains(belt, get_catalogue())
            before = assignment_counts(full_edges, full_corners, group)
        result['raw_before_exclusions'] = before
    if not raw['indexed']:
        return dict(result, status='excluded', reason='No admissible whole-face assignment.',
                    blocking_edges=[], after_outer_links=dict(raw), after_positive_lengths=dict(raw),
                    survivors=[], closed_type_count=0)
    try:
        spokes = layer_spokes(face, belt)
    except ValueError as error:
        return dict(result, status='excluded', reason=str(error), closed_type_count=0)
    blocked = blocking_edges(belt, edges, corners, spokes)
    result['blocking_edges'] = blocked

    representatives = {}
    if not blocked:
        for assignment in linked_assignments(belt, edges, corners, spokes, outer_link):
            images = orbit(assignment, group)
            if assignment == min(images) and outer_ring_ok(*assignment, spokes):
                representatives[assignment] = len(images)
    result['after_outer_links'] = {'indexed': sum(representatives.values()),
                                   'up_to_symmetry': len(representatives)}
    survivors = [a for a in sorted(representatives) if layer_lengths(face, *a)]
    result['after_positive_lengths'] = {'indexed': sum(representatives[a] for a in survivors),
                                        'up_to_symmetry': len(survivors)}
    result['survivors'] = [{'edge_words': p, 'corner_words': c} for p, c in survivors]
    if not survivors:
        reason = 'No assignment admits positive shared side lengths.'
        if not representatives:
            reason = 'No assignment passes the outer links.'
        return dict(result, status='excluded', reason=reason, closed_type_count=0)

    # An all-triangle fan has a single apex and uses the entire boundary.
    # Unit triangles on a regular n-gon meet at height sqrt(1-R^2), where
    # R = 1/(2 sin(pi/n)) < 1 for n=3,4,5. Every face is itself regular.
    n = len(face)
    pyramid = (((3, 3, 3),) * n, ((),) * n)
    if n in (3, 4, 5) and face == (n,) * n and pyramid in survivors:
        result['verified_pyramid'] = {'base_sides': n, 'triangular_side_faces': n}
        if survivors == [pyramid]:
            return dict(result, status='classified', closed_type_count=1,
                        reason='The equilateral-triangle pyramid is the sole surviving layer.')

    # Use the established count only for the marked belt and exact exclusion
    # set certified by the saved census.
    if retired == RETIRED and len(face) == len(DECAGON) and any(
            relabel(face, k, d) == DECAGON and move_pattern(belt, k, d) == decagon_belt('333')
            for d in (1, -1) for k in range(len(face))):
        source = Path(__file__).resolve().parents[1] / 'output/parquet-decagon-333-closures.json'
        closure = json.loads(source.read_text())
        if (tuple(closure['seed']) != DECAGON or closure['belt_at_both_120_degree_corners'] != [3, 3, 3]
                or set(map(tuple, closure['previously_classified_face_words_excluded'])) != retired):
            raise ValueError("The saved decagon census has a different seed, belt or exclusion set")
        return dict(result, status='classified', continuation_solver='parquet_decagon_333_closures',
                    closed_type_count=closure['distinct_unmarked_closed_types'],
                    closed_types_by_first_layer=closure['closed_types_by_first_layer'])
    return dict(result, status='needs_continuation',
                reason='The surviving first layers require a rim and global closure analysis.')


def analyze_document(data):
    if not isinstance(data, dict):
        raise ValueError("Expected a JSON object")
    face = data.get('seed', data.get('face'))
    retired = data.get('excluded_face_words', CLASSIFIED_NONCONSTANT)
    compare = data.get('include_unrestricted_count', False)
    if not isinstance(compare, bool):
        raise ValueError("include_unrestricted_count must be true or false")
    with ctx.workprec(192):
        if 'corner_states' in data:
            return analyze(face, data['corner_states'], retired, include_unrestricted_count=compare)
        if 'belts' not in data or not isinstance(data['belts'], list):
            raise ValueError("Supply corner_states or a list of belts")
        rows = []
        for i, row in enumerate(data['belts'], 1):
            if not isinstance(row, dict) or 'corner_states' not in row:
                raise ValueError(f"Missing corner_states for belt {i}")
            result = analyze(face, row['corner_states'], retired, include_unrestricted_count=compare)
            rows.append(dict(result, belt_index=i))
        return {'seed': face, 'belts': rows}


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument('--input', help="JSON file, or - for standard input")
    source.add_argument('--decagon', choices=('44', '55', '333', '343', '353'),
                        help="symmetric decagon with the seven earlier face words excluded")
    args = parser.parse_args()
    try:
        if args.decagon:
            data = {'seed': DECAGON, 'corner_states': decagon_belt(args.decagon),
                    'excluded_face_words': sorted(RETIRED), 'include_unrestricted_count': True}
        else:
            data = json.load(sys.stdin) if args.input == '-' else json.loads(Path(args.input).read_text())
        print(json.dumps(analyze_document(data), indent=2))
    except (OSError, ValueError) as error:
        parser.exit(2, f"{parser.prog}: {error}\n")
