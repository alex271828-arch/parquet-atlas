"""Necessary ring shapes for proper embeddings, before testing the star kernel."""
from pathlib import Path
import sys

V10 = Path(__file__).resolve().parents[2] / 'regular-face-algebraic-v10'
for directory in (V10, V10/'ring', V10/'frames', V10/'distances'):
    if str(directory) not in sys.path:
        sys.path.append(str(directory))


def recognize(faces):
    """Recognize the two-ring complex and check each complete four-sector junction."""
    if len(faces) != 60 or sum(len(face) == 5 for face in faces) != 10:
        return None
    from family import recognize as partition
    pattern = partition(faces)
    if pattern is None:
        return None
    for ring in pattern['rings']:
        rows = ring['vertices']
        for i, row in enumerate(rows):
            j = (i + 1) % len(rows)
            joint = row[2]
            expected = {ring['panels'][i], ring['panels'][j],
                        *ring['bridge_faces'][2*i:2*i+2]}
            if joint != rows[j][0] or expected != {f for f, cycle in enumerate(faces) if joint in cycle}:
                return None
    return pattern


def exhaust(faces, plan):
    """Compute the full projective joint support and both reflected realizations of each ring."""
    if plan is None or recognize(faces) != plan:
        raise ValueError('The face list does not match the complete ring incidence partition')
    from prove_ring import prove
    from uniform_ring import construction

    rank = prove()
    shapes = []
    for ring in plan['rings']:
        rows = ring['vertices']
        _, positive, _, outer, inner = construction(rows, 1)
        _, negative, _, _, _ = construction(rows, -1)
        if any(negative[v] != [x, y, -z] for v, (x, y, z) in positive.items()):
            raise ArithmeticError('The two projective supports yield different reflected coordinates')
        shapes.append(dict(vertices=len(positive), panels=ring['panels'], inner_order=inner,
                           outer_order=outer, checked_decagon_chords=45, checked_pentagon_chords=10,
                           checked_bridge_edges=10, both_labeled_uniform_rings_are_reflections=True))
    return dict(ring_search_complete=rank['ring_search_complete'], rank=rank, rings=shapes,
                local_sheet='The discarded contact reflection puts a ray in the relative interiors of two pentagons.',
                scope='All properly embedded rings, with no exposure condition or joint orientation cut.')
