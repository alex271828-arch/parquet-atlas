"""Recognize a labelled two-rung hinge patch and bind its exclusion proof."""
from collections import defaultdict
from hashlib import sha256
import json
from pathlib import Path

POLYGONS = ((4, 7, 14, 15), (15, 14, 18, 19, 16),
            (5, 2, 8, 9, 10), (3, 6, 11, 12, 13))
BARS = ((8, 4), (8, 15), (8, 16), (9, 16), (9, 19), (2, 4),
        (13, 7), (13, 14), (13, 18), (12, 18), (12, 19), (3, 7),
        (5, 6), (10, 11))
VERTICES = tuple(sorted({v for face in POLYGONS for v in face}))
ARTIFACT = 'two-rung-cover.json'
SCHEMA = 'pde-two-rung-absence-v1'


def orientations(face):
    cycle = tuple(face)
    for directed in (cycle, cycle[::-1]):
        for i in range(len(cycle)):
            yield directed[i:] + directed[:i]


def valid_embedding(faces, mapping):
    """Independently check injectivity, the four cyclic faces and all unit bars."""
    if set(mapping) != set(VERTICES) or len(set(mapping.values())) != len(VERTICES):
        return False
    oriented = {cycle for face in faces if len(face) in (4, 5) for cycle in orientations(face)}
    edges = {frozenset((u, face[i - 1])) for face in faces for i, u in enumerate(face)}
    return (all(tuple(mapping[v] for v in face) in oriented for face in POLYGONS) and
            all(frozenset((mapping[u], mapping[v])) in edges for u, v in BARS))


def find_embedding(faces):
    sizes = [len(face) for face in faces]
    if 4 not in sizes or sizes.count(5) < 3:
        return None
    near, along = defaultdict(set), defaultdict(list)
    for face in faces:
        for i, u in enumerate(face):
            v = face[i - 1]
            near[u].add(v)
            near[v].add(u)
        if len(face) in (4, 5):
            for cycle in orientations(face):
                along[len(face), cycle[0], cycle[1]].append(cycle)
    if len(near) < len(VERTICES):
        return None

    def arms(hinge, corner, side, middle, fixed):
        for tip in (near[hinge] & near[corner] & near[side]) - fixed:
            for distal in (near[tip] & near[side] & near[middle]) - fixed:
                for cycle in along[5, tip, distal]:
                    if cycle[4] in near[corner] and fixed.isdisjoint(cycle):
                        yield cycle

    for face in faces:
        if len(face) != 5:
            continue
        for e, a, b, middle, d in orientations(face):
            for _, _, right, left in along[4, e, a]:
                base = {15:e, 14:a, 18:b, 19:middle, 16:d, 7:right, 4:left}
                fixed = set(base.values())
                if len(fixed) != len(base):
                    continue
                for first in arms(e, left, d, middle, fixed):
                    for second in arms(a, right, b, middle, fixed | set(first)):
                        if second[3] not in near[first[3]] or second[2] not in near[first[2]]:
                            continue
                        mapping = {**base, **dict(zip((8, 9, 10, 5, 2), first)),
                                   **dict(zip((13, 12, 11, 6, 3), second))}
                        if valid_embedding(faces, mapping):
                            return mapping
    return None


def face_hash(faces):
    return sha256(json.dumps(faces, separators=(',', ':')).encode()).hexdigest()


def certificate(faces, mapping, binding, deadline):
    import two_rung_geometry as geometry
    if not valid_embedding(faces, mapping):
        raise ValueError('Invalid two-rung embedding')
    try:
        depths = geometry.excluded_cover(deadline)
    except ArithmeticError:
        # A failed interval bound confers no exclusion; allow ordinary solving.
        return None
    if depths is None:
        return None
    return dict(schema=SCHEMA, binding=binding, faces_sha256=face_hash(faces),
                embedding=[mapping[v] for v in VERTICES], template_vertices=list(VERTICES),
                precision_bits=geometry.PRECISION, covered_fraction='1', complete=True,
                excluded_intervals=len(depths), intervals_tested=2 * len(depths) - 1,
                terminal_depths_left_to_right=depths)


def complete(state, out, expected_binding):
    """Validate the producer artifact, its input occurrence and every angle leaf."""
    import runtime
    import two_rung_geometry as geometry
    try:
        raw = (Path(out) / ARTIFACT).read_bytes()
        if sha256(raw).hexdigest() != state.get('two_rung_state_sha256'):
            return False
        proof = json.loads(raw)
        request = json.loads((Path(out) / 'request.json').read_bytes())
        labels, faces = runtime.normalize(request['input'])
        if (request['input_sha256'] != expected_binding['input_sha256'] or
                faces != state['faces'] or labels != state['labels'] or
                proof['schema'] != SCHEMA or proof['binding'] != expected_binding or
                proof['faces_sha256'] != face_hash(faces) or
                proof['template_vertices'] != list(VERTICES) or
                proof['precision_bits'] != geometry.PRECISION or
                proof['complete'] is not True or proof['covered_fraction'] != '1'):
            return False
        values, depths = proof['embedding'], proof['terminal_depths_left_to_right']
        if (not isinstance(values, list) or len(values) != len(VERTICES) or
                any(type(v) is not int for v in values) or
                not valid_embedding(faces, dict(zip(VERTICES, values)))):
            return False
        return (isinstance(depths, list) and len(depths) == proof['excluded_intervals'] == state['excluded'] and
                state['nodes'] == proof['intervals_tested'] and
                2 * len(depths) - 1 == proof['intervals_tested'] and
                geometry.replay(tuple(depths)))
    except (ArithmeticError, OSError, KeyError, TypeError, ValueError):
        return False
