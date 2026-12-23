"""Exclude transverse face-interior intersections using persistent pair bounds.

Caller premises: faces are original convex regular unit squares/pentagons;
the supplied boxes and persistent constraints cover every admissible body on
the current branch. Pair bounds are inequalities, never vertex identifications.
All earlier available face pairs must be revisited when constraints improve.
"""
from fractions import Fraction
from itertools import combinations
from time import monotonic

from flint import arb

SCHEMA = 'persistent-near-face-interiors-v1'
EPSILON = Fraction(1, 100)
EPSILON_SQUARED = EPSILON*EPSILON


def sub(a, b):
    return tuple(x-y for x, y in zip(a, b))


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def cross(a, b):
    return (a[1]*b[2]-a[2]*b[1], a[2]*b[0]-a[0]*b[2],
            a[0]*b[1]-a[1]*b[0])


def diagonals(face):
    n = len(face)
    return [(face[i], face[j]) for i, j in combinations(range(n), 2)
            if j-i not in (1, n-1)]


def prepare(faces, arrival):
    """Compact birth schedule; use available() rather than only one bucket."""
    schedule = {}
    for i, j in combinations(range(len(faces)), 2):
        f, g = faces[i], faces[j]
        labels = set(f) | set(g)
        if len(f) not in (4, 5) or len(g) not in (4, 5):
            continue
        if set(f) & set(g) or not labels <= arrival.keys():
            continue
        stage = max(arrival[v] for v in labels)
        schedule.setdefault(stage, []).append(dict(
            faces=[i, j], vertices=[list(f), list(g)],
            diagonals=[diagonals(f), diagonals(g)]))
    return schedule


def available(schedule, stage):
    """Every face pair whose vertices have arrived, including earlier stages."""
    for birth in sorted(schedule, key=int):
        if int(birth) <= stage:
            yield from schedule[birth]


def check(points, records, *, square, range_of, bounds, proximity=None,
          deadline=float('inf')):
    """Return a sufficient exclusion witness, or retain the entire branch.

    proximity.distance2_upper(a,b), when present, returns an exact rational
    squared-distance upper bound. Otherwise distance2(a,b) may supply an Arb
    enclosure. A JSON-safe bound_proof(a,b) is copied into accepted witnesses.
    These inherited facts are checked BEFORE current coordinate boxes, so
    reboxing cannot erase an already proved proximity constraint.
    """
    epsilon = arb(EPSILON.numerator)/EPSILON.denominator
    epsilon2 = epsilon*epsilon
    distances, normals = {}, {}

    def finite_upper(value):
        if value is None or not value.is_finite():
            return None
        # Most candidates are far apart. This outward fast test avoids
        # rational endpoint conversion unless the upper bound is small.
        if range_of(value).upper() > epsilon2.upper():
            return None
        upper = Fraction(bounds(value)[1])
        return upper if 0 <= upper <= EPSILON_SQUARED else None

    def close(a, b):
        pair = tuple(sorted((a, b)))
        if pair in distances:
            return distances[pair] is not None
        upper = None
        if proximity is not None:
            exact_upper = getattr(proximity, 'distance2_upper', None)
            if exact_upper is not None:
                candidate = exact_upper(*pair)
                if candidate is not None:
                    candidate = Fraction(candidate)
                    if 0 <= candidate <= EPSILON_SQUARED:
                        upper = candidate
            if upper is None:
                upper = finite_upper(proximity.distance2(*pair))
            if upper is not None:
                evidence = getattr(proximity, 'bound_proof', lambda a, b: None)(*pair)
                distances[pair] = dict(bounds=['0', str(upper)],
                                       source='persistent pair constraint',
                                       evidence=evidence)
                return True
        for x, y in zip(points[a], points[b]):
            difference = range_of(x)-range_of(y)
            if difference > epsilon or difference < -epsilon:
                distances[pair] = None
                return False
        value = sum((square(x) for x in sub(points[a], points[b])), arb(0))
        upper = finite_upper(value)
        distances[pair] = (None if upper is None else
                           dict(bounds=['0', str(upper)],
                                source='current coordinate enclosure', evidence=None))
        return upper is not None

    def face_normal(face):
        key = tuple(face)
        if key not in normals:
            normals[key] = cross(sub(points[face[1]], points[face[0]]),
                                 sub(points[face[2]], points[face[0]]))
        return normals[key]

    def constant_gram(size):
        return arb(1) if size == 4 else (5+arb(5).sqrt())/8

    for record in records:
        if monotonic() >= deadline:
            raise TimeoutError('Near-face propagation allowance')
        f, g = record['vertices']
        if not (set(f) | set(g)) <= points.keys():
            continue
        matched = None
        for a, b in record['diagonals'][0]:
            for c, d in record['diagonals'][1]:
                if close(a, c) and close(b, d):
                    matched = [(a, c), (b, d)]
                    break
                if close(a, d) and close(b, c):
                    matched = [(a, d), (b, c)]
                    break
            if matched:
                break
        if matched is None:
            continue
        na, nb = face_normal(f), face_normal(g)
        ga, gb = constant_gram(len(f)), constant_gram(len(g))
        margin = 3*ga*gb-4*square(dot(na, nb))
        if not margin.is_finite() or not margin > 0:
            continue
        # Midpoint interior disks have radius>=2/5. Center separation<=.01
        # and sin(angle)>1/2 put a common plane point within .02 and .03.
        entries = [distances[tuple(sorted(pair))] for pair in matched]
        return dict(schema=SCHEMA,
                    rule='near diagonal midpoints force transverse face intersection',
                    reason='strict original face interiors intersect',
                    faces=record['faces'], face_vertices=record['vertices'],
                    close_pairs=[list(pair) for pair in matched],
                    squared_distance_bounds=[entry['bounds'] for entry in entries],
                    pair_bound_sources=[entry['source'] for entry in entries],
                    pair_bound_proofs=[entry['evidence'] for entry in entries],
                    proximity_revision=getattr(proximity, 'revision', None),
                    distance_threshold=str(EPSILON), interior_disk_radius='2/5',
                    sin_angle_lower='1/2', transversality_margin=bounds(margin),
                    common_point_radius_bounds=['1/50', '3/100'],
                    collapsed_normal_evaluated=False)
    return None
