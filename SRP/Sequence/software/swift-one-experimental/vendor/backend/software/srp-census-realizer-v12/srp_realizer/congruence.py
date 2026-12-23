"""Exact closed-body validation, chirality, and proper-isometry deduplication.

No geometric decision is made by a distance tolerance. A full combinatorial
automorphism must preserve every squared distance, and a nonzero tetrahedral
determinant distinguishes the two orientations of its Euclidean isometry.
The caller supplies the independently established embedding/visibility result.
"""
from collections import defaultdict
from itertools import combinations
import sympy as S
import networkx as nx
from .arithmetic import ExactArithmetic
from .polygon import chord_squared


class CongruenceUndecided(RuntimeError):
    """An exact decision was not established; this is never a rejection."""


def _arithmetic(arithmetic=None):
    return arithmetic if arithmetic is not None else ExactArithmetic()


def _points(body):
    raw = body.get('points', body.get('coordinates_exact', body))
    return {int(v): tuple(S.sympify(x) for x in xyz) for v, xyz in raw.items()}


def _sub(a, b):
    return tuple(x-y for x, y in zip(a, b))


def _dot(a, b):
    return sum((x*y for x, y in zip(a, b)), S.Integer(0))


def _cross(a, b):
    return (a[1]*b[2]-a[2]*b[1], a[2]*b[0]-a[0]*b[2],
            a[0]*b[1]-a[1]*b[0])


def _det(p, frame):
    a, b, c, d = (p[v] for v in frame)
    return _dot(_sub(b, a), _cross(_sub(c, a), _sub(d, a)))


def _cycle(face):
    f = tuple(face)
    return min(w[k:] + w[:k] for w in (f, f[::-1]) for k in range(len(w)))


def topology_certificate(faces):
    """Verify a connected coherent closed polygonal two-sphere combinatorially."""
    faces = [tuple(map(int, f)) for f in faces]
    if not faces or any(len(f) < 3 or len(set(f)) != len(f) for f in faces):
        raise ValueError('Empty or degenerate target face list')
    if len({_cycle(f) for f in faces}) != len(faces):
        raise ValueError('Repeated target face')
    vertices = sorted({v for f in faces for v in f})
    edge_incidence = defaultdict(list)
    links = {v: nx.Graph() for v in vertices}
    graph = nx.Graph()
    graph.add_nodes_from(vertices)
    for fi, f in enumerate(faces):
        for j, v in enumerate(f):
            w = f[(j+1) % len(f)]
            edge_incidence[tuple(sorted((v, w)))].append((fi, v, w))
            graph.add_edge(v, w)
            prev, nxt = f[j-1], f[(j+1) % len(f)]
            if links[v].has_edge(prev, nxt):
                raise ValueError('Repeated vertex-link edge')
            links[v].add_edge(prev, nxt)
    for edge, incidents in edge_incidence.items():
        if len(incidents) != 2:
            raise ValueError('Target is not closed along edge ' + str(edge))
        _, a, b = incidents[0]
        _, c, d = incidents[1]
        if (a, b) != (d, c):
            raise ValueError('Target cycles are not coherently oriented')
    if not nx.is_connected(graph):
        raise ValueError('Disconnected target')
    for v, link in links.items():
        if not nx.is_connected(link) or any(d != 2 for _, d in link.degree()):
            raise ValueError('Target vertex link is not a simple cycle: ' + str(v))
    euler = len(vertices)-len(edge_incidence)+len(faces)
    if euler != 2:
        raise ValueError('Closed target is not a sphere: Euler characteristic ' + str(euler))
    # Coherent orientation + connected closed 2-manifold + chi=2 gives sphere.
    return dict(vertex_count=len(vertices), edge_count=len(edge_incidence),
                face_count=len(faces), euler_characteristic=2,
                connected=True, coherent_orientation=True, closed_two_manifold=True)


def _complex_graph(faces):
    faces = [tuple(map(int, f)) for f in faces]
    labels = sorted({v for f in faces for v in f})
    edges = sorted({tuple(sorted((a, b))) for f in faces
                    for a, b in zip(f, f[1:]+f[:1])})
    edge_ids = {e: i for i, e in enumerate(edges)}
    graph = nx.Graph()
    for v in labels:
        graph.add_node(('v', v), color=('vertex',))
    for i, (a, b) in enumerate(edges):
        graph.add_node(('e', i), color=('edge',))
        graph.add_edge(('e', i), ('v', a))
        graph.add_edge(('e', i), ('v', b))
    for fi, face in enumerate(faces):
        graph.add_node(('f', fi), color=('face', len(face)))
        for v in face:
            graph.add_edge(('f', fi), ('v', v))
        for a, b in zip(face, face[1:]+face[:1]):
            graph.add_edge(('f', fi), ('e', edge_ids[tuple(sorted((a, b)))]))
    return graph, labels


def complex_isomorphisms(source_faces, target_faces):
    """All complete cyclic-face isomorphisms, allowing different vertex labels."""
    source_faces = [tuple(map(int, f)) for f in source_faces]
    target_faces = [tuple(map(int, f)) for f in target_faces]
    if sorted(map(len, source_faces)) != sorted(map(len, target_faces)):
        return []
    graph, labels = _complex_graph(source_faces)
    other, other_labels = _complex_graph(target_faces)
    if len(labels) != len(other_labels) or len(graph) != len(other):
        return []
    matcher = nx.algorithms.isomorphism.GraphMatcher(
        graph, other, node_match=lambda a, b: a['color'] == b['color'])
    cycles = {_cycle(f) for f in target_faces}
    seen = set()
    result = []
    for mapping in matcher.isomorphisms_iter():
        m = {v: mapping[('v', v)][1] for v in labels}
        key = tuple(m[v] for v in labels)
        if key in seen:
            continue
        if {_cycle(tuple(m[v] for v in f)) for f in source_faces} != cycles:
            raise AssertionError('Incidence automorphism failed cyclic face preservation')
        seen.add(key)
        result.append(m)
    result.sort(key=lambda m: tuple(m[v] for v in labels))
    return result


def automorphisms(faces):
    """Enumerate full cyclic-face automorphisms, permitting global reflection."""
    return complex_isomorphisms(faces, faces)


def _frame(points, arithmetic):
    labels = sorted(points)
    a = labels[0]
    for b, c, d in combinations(labels[1:], 3):
        frame = (a, b, c, d)
        value = arithmetic.simplify(_det(points, frame))
        if arithmetic.sign(value):
            return frame, value
    raise ValueError('A completed body must span three dimensions')


def validate_body(faces, points, arithmetic=None, geometry=None):
    """Establish target topology and exact regular-face metrics for a closed body.

    A successful geometric certificate from the growth engine is also needed
    for status='certified'. Without it, this reports only the conditions it
    actually establishes. It never substitutes numerical residual checks.
    """
    arithmetic = _arithmetic(arithmetic)
    points = _points(points)
    if hasattr(arithmetic, 'prepare_field'):
        arithmetic.prepare_field(points)
    topology = topology_certificate(faces)
    expected = {v for f in faces for v in f}
    if set(points) != expected or any(len(p) != 3 for p in points.values()):
        raise ValueError('Completed coordinates do not match all target vertex labels')
    distinct = 0
    for a, b in combinations(sorted(points), 2):
        if arithmetic.sign(_dot(_sub(points[a], points[b]), _sub(points[a], points[b]))) <= 0:
            raise ValueError('Distinct target vertices coincide')
        distinct += 1
    frame, determinant = _frame(points, arithmetic)
    chord_count = 0
    for fi, face in enumerate(faces):
        n = len(face)
        for i, j in combinations(range(n), 2):
            expected_distance = chord_squared(n, j-i)
            d = _sub(points[face[i]], points[face[j]])
            if not arithmetic.equal(_dot(d, d), expected_distance):
                raise ValueError('Face is not unit regular: ' + str(fi))
            chord_count += 1
        normal = _cross(_sub(points[face[1]], points[face[0]]),
                        _sub(points[face[2]], points[face[0]]))
        if arithmetic.sign(_dot(normal, normal)) <= 0:
            raise ValueError('Degenerate face plane')
        for v in face:
            if not arithmetic.equal(_dot(normal, _sub(points[v], points[face[0]])), 0):
                raise ValueError('Nonplanar face')
    geometry_valid = bool(geometry and geometry.get('status') == 'certified'
                          and geometry.get('proper_embedding')
                          and geometry.get('all_patch_points_visible'))
    if geometry is not None and not geometry_valid:
        raise CongruenceUndecided('A final proper-embedding and visibility result is required')
    return dict(status='certified' if geometry_valid else 'metric_and_topology_verified',
                proper_srp_verified=geometry_valid, **topology,
                vertex_labels_preserved=True, all_faces_unit_regular=True,
                exact_chord_equalities=chord_count, distinct_vertex_pairs=distinct,
                affine_frame=list(frame), affine_determinant_exact=S.sstr(determinant,order='none'),
                geometry_source='caller supplied certified embedding and visibility' if geometry_valid else None)


class _MetricBody:
    def __init__(self, points, arithmetic, identifier, source, source_index):
        if hasattr(arithmetic, 'prepare_field'):
            arithmetic.prepare_field(points)
        self.points = points
        self.arithmetic = arithmetic
        self.identifier = identifier
        self.source = source
        self.source_index = source_index
        self.labels = sorted(points)
        self.frame, self.frame_det = _frame(points, arithmetic)
        self.frame_sign = arithmetic.sign(self.frame_det)
        self.distances = {(a, b): arithmetic.simplify(_dot(_sub(points[a], points[b]),
                                                        _sub(points[a], points[b])))
                          for a, b in combinations(self.labels, 2)}

    def distance(self, a, b):
        return self.distances[tuple(sorted((a, b)))]


def _isometry(source, target, mapping, wanted_orientation=None):
    arithmetic = source.arithmetic
    # The mapped determinant is a cheap exact orientation filter. The complete
    # distance test below, not the determinant alone, establishes an isometry.
    target_frame = tuple(mapping[v] for v in source.frame)
    target_det = arithmetic.simplify(_det(target.points, target_frame))
    target_sign = arithmetic.sign(target_det)
    if target_sign == 0:
        return None
    orientation = target_sign * source.frame_sign
    if wanted_orientation is not None and orientation != wanted_orientation:
        return None
    for (a, b), d in source.distances.items():
        if not arithmetic.equal(d, target.distance(mapping[a], mapping[b])):
            return None
    return dict(vertex_map={str(v): mapping[v] for v in source.labels},
                orientation=orientation, squared_distances_checked=len(source.distances),
                source_frame=list(source.frame), source_determinant_exact=S.sstr(source.frame_det,order='none'),
                target_frame=list(target_frame), target_determinant_exact=S.sstr(target_det,order='none'))


def classify(faces, bodies, arithmetic=None):
    """Return all bodies modulo orientation-preserving isometry, adding mirrors.

    Each body may be {'points': {v: (x,y,z)}, 'id': ...}, a dictionary with
    coordinates_exact, or a raw point dictionary. The result is JSON-safe.
    This function classifies supplied geometry; final SRP validation is the
    separate validate_body call, so chirality can also be tested in isolation.
    """
    arithmetic = _arithmetic(arithmetic)
    labels = sorted({v for f in faces for v in f})
    if not bodies:
        return dict(input_body_count=0, orientation_preserving_class_count=0,
                    classes_including_reflection=0, representatives=[], classes=[],
                    generated_mirror_count=0, complete=True,
                    equivalence='orientation-preserving Euclidean isometry')
    maps = automorphisms(faces)
    metrics = []
    for i, body in enumerate(bodies):
        p = _points(body)
        if sorted(p) != labels:
            raise ValueError('Body labels do not match the target combinatorial class')
        identifier = str(body.get('id', f'body_{i}'))
        metrics.append(_MetricBody(p, arithmetic, identifier, 'input', i))
    classes = []

    def find_proper(metric):
        for ci, group in enumerate(classes):
            representative = group['_metric']
            for m in maps:
                certificate = _isometry(representative, metric, m, 1)
                if certificate is not None:
                    return ci, certificate
        return None, None

    def add_class(metric):
        improper = next((cert for m in maps
                         if (cert := _isometry(metric, metric, m, -1)) is not None), None)
        classes.append(dict(_metric=metric, class_index=len(classes),
                            representative_id=metric.identifier,
                            chiral=improper is None, improper_self_isometry=improper,
                            members=[]))
        return len(classes)-1

    for i, metric in enumerate(metrics):
        ci, cert = find_proper(metric)
        if ci is None:
            ci = add_class(metric)
            identity = {v: v for v in labels}
            cert = _isometry(metric, metric, identity, 1)
            assert cert is not None
        classes[ci]['members'].append(dict(input_index=i, id=metric.identifier, isometry=cert))

    generated = 0
    original_class_count = len(classes)
    for ci in range(original_class_count):
        group = classes[ci]
        if not group['chiral']:
            group['mirror_class_index'] = ci
            continue
        source = group['_metric']
        reflected = {v: (xyz[0], xyz[1], -xyz[2]) for v, xyz in source.points.items()}
        mirror = _MetricBody(reflected, arithmetic, source.identifier + '.mirror', 'mirror', source.source_index)
        mi, cert = find_proper(mirror)
        if mi is None:
            mi = add_class(mirror)
            assert classes[mi]['chiral']
            generated += 1
        group['mirror_class_index'] = mi
        classes[mi]['mirror_class_index'] = ci
        classes[mi].setdefault('mirror_provenance', []).append(dict(
            reflected_from_class=ci, reflection='(x,y,z) -> (x,y,-z)',
            identifying_proper_isometry=cert))

    representatives = []
    for group in classes:
        metric = group.pop('_metric')
        representatives.append(dict(
            id=metric.identifier, class_index=group['class_index'],
            source=metric.source, source_input_index=metric.source_index,
            chiral=group['chiral'], mirror_class_index=group['mirror_class_index'],
            coordinates_exact={str(v): [S.sstr(x,order='none') for x in metric.points[v]] for v in labels}))
    reflection_orbits = {tuple(sorted((g['class_index'], g['mirror_class_index']))) for g in classes}
    return dict(input_body_count=len(bodies), supplied_orientation_preserving_class_count=original_class_count,
                orientation_preserving_class_count=len(classes),
                classes_including_reflection=len(reflection_orbits),
                generated_mirror_count=generated, full_combinatorial_automorphism_count=len(maps),
                equivalence='orientation-preserving Euclidean isometry',
                representatives=representatives, classes=classes, complete=True,
                exact_decision='Every isometry preserves all squared distances. Its orientation is determined by a nonzero affine-frame determinant. Chirality exhausts all full-target automorphisms.')


def deduplicate_collection(entries, arithmetic=None):
    """Deduplicate already mirror-complete outputs across census rows.

    Each entry contains faces and coordinates_exact (or points), plus optional
    candidate/class metadata. Only complete face-complex isomorphisms can merge
    entries. Nonisomorphic combinatorial types are therefore kept separately;
    duplicate census rows, including arbitrary relabellings, are merged.
    This function does not assert that the census or its input search finished.
    """
    arithmetic = _arithmetic(arithmetic)
    groups = []
    mapping_cache = {}
    for index, entry in enumerate(entries):
        faces = [tuple(map(int, f)) for f in entry['faces']]
        points = _points(entry)
        if sorted(points) != sorted({v for f in faces for v in f}):
            raise ValueError('Collection entry does not match its face labels')
        metric = _MetricBody(points, arithmetic, str(entry.get('id', f'entry_{index}')),
                             'input', index)
        found = None
        certificate = None
        for gi, group in enumerate(groups):
            key = (tuple(group['_faces']), tuple(faces))
            if key not in mapping_cache:
                mapping_cache[key] = complex_isomorphisms(group['_faces'], faces)
            for mapping in mapping_cache[key]:
                certificate = _isometry(group['_metric'], metric, mapping, 1)
                if certificate is not None:
                    found = gi
                    break
            if found is not None:
                break
        provenance = dict(input_index=index,
                          candidate_number=entry.get('candidate_number'),
                          candidate_id=entry.get('candidate_id'),
                          candidate_class_index=entry.get('class_index'),
                          isometry=certificate)
        if found is None:
            representative = {k: v for k, v in entry.items() if k not in ('points', 'coordinates_exact')}
            representative['faces'] = [list(f) for f in faces]
            representative['coordinates_exact'] = {str(v): [S.sstr(x,order='none') for x in points[v]] for v in sorted(points)}
            representative['collection_class_index'] = len(groups)
            groups.append(dict(_faces=faces, _metric=metric,
                               representative=representative, members=[provenance]))
        else:
            groups[found]['members'].append(provenance)
    return dict(complete=True, input_body_count=len(entries), orientation_preserving_class_count=len(groups),
                duplicates_removed=len(entries)-len(groups),
                representatives=[g['representative'] for g in groups],
                classes=[dict(class_index=i, members=g['members']) for i, g in enumerate(groups)],
                equivalence='Orientation-preserving Euclidean isometry preserving the complete polygonal face complex',
                exact_decision='All full-complex isomorphisms are considered; every merger preserves all squared distances and has positive affine-frame orientation.')
