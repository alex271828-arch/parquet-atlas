"""General strict spherical-chain families, without star-pattern catalogues.

This is a sufficient metric-family test, not an embedding test or a complete
decision for singular/extra-anchored stars. Its negative answers never exclude
a realization. See docs/SPHERICAL-STARS.txt for the interval proof.
"""
from fractions import Fraction
import sympy as S

from .arithmetic import Undecided, encode_scalar


def _strict_interval(angles):
    """Endpoint-angle bounds, in units of pi, for strict fan triangulations."""
    lower = upper = angles[0]
    trace = []
    for angle in angles[1:]:
        lower, upper = (max(Fraction(0), lower-angle, angle-upper),
                        min(Fraction(1), upper+angle, 2-lower-angle))
        trace.append([str(lower), str(upper)])
    return lower, upper, trace


def analyze_gap(points, faces, pivot, gap, arithmetic):
    """Prove a continuous metric family for a pure anchored polygonal fan.

    Every face is an ordinary unit regular polygon. The pivot and two end
    vertices are fixed; every other vertex of these faces must be new. Only
    consecutive faces may share a nonpivot vertex, namely their common ray.
    A successful result proves a (k-2)-parameter metric family for this gap.
    It makes no assertion about another gap, proper embedding or visibility.

    Boundary, singular and unsupported cases are retained for other strategies;
    this function never returns empty, finite, or an exclusion.
    """
    def unsupported(reason, **details):
        return dict(status='not_applicable', reason=reason, **details)

    selected = list(gap.get('faces', []))
    if len(selected) < 3:
        return unsupported('A positive-dimensional strict chain needs at least three faces')
    if len(set(selected)) != len(selected):
        return unsupported('Repeated face in gap')
    if pivot not in points:
        return unsupported('Pivot is not fixed')
    start, end = gap.get('start'), gap.get('end')
    if start not in points or end not in points or len({pivot, start, end}) != 3:
        return unsupported('Two distinct fixed endpoint vertices are required')

    rays = [start]
    oriented = []
    angles = []
    for fi in selected:
        if not isinstance(fi, int) or fi < 0 or fi >= len(faces):
            return unsupported('Invalid face index')
        face = list(faces[fi])
        if len(face) < 3 or len(set(face)) != len(face) or face.count(pivot) != 1:
            return unsupported('Face is not a simple polygon cycle containing the pivot')
        j = face.index(pivot)
        face = face[j:]+face[:j]
        if face[-1] != rays[-1]:
            return unsupported('Faces do not form the prescribed ordered fan')
        rays.append(face[1])
        oriented.append(face)
        angles.append(Fraction(len(face)-2, len(face)))
    if rays[-1] != end or len(set(rays)) != len(rays) or pivot in rays:
        return unsupported('Endpoint mismatch or repeated ray identification')

    # Exactly the pivot and two endpoint labels may already have coordinates.
    # In particular a fixed noncorner vertex of a square/pentagon is an extra
    # anchor, even though it is absent from the spherical link itself.
    labels = {v for face in oriented for v in face}
    anchored = labels & set(points)
    if anchored != {pivot, start, end}:
        return unsupported('Additional fixed vertices constrain this fan',
                           extra_fixed_vertices=sorted(anchored-{pivot, start, end}))
    noncorner = set()
    ray_set = set(rays)
    for face in oriented:
        for vertex in face[2:-1]:
            if vertex in ray_set or vertex in noncorner or vertex == pivot:
                return unsupported('Nonadjacent or repeated polygon-vertex identification')
            noncorner.add(vertex)

    a = arithmetic
    try:
        first = a.sub(points[start], points[pivot])
        last = a.sub(points[end], points[pivot])
        if not a.equal(a.dot(first, first), 1) or not a.equal(a.dot(last, last), 1):
            return unsupported('Endpoint rays are not exact unit vectors')
        endpoint_dot = a.dot(first, last)
        below_one, above_minus_one = a.sign(1-endpoint_dot), a.sign(1+endpoint_dot)
        if below_one <= 0 or above_minus_one <= 0:
            return dict(status='singular', reason='Coincident or antipodal endpoint rays',
                        endpoint_dot_exact=encode_scalar(endpoint_dot))
        lower, upper, trace = _strict_interval(angles)
        cos_lower = S.cos(S.pi*S.Rational(lower.numerator, lower.denominator))
        cos_upper = S.cos(S.pi*S.Rational(upper.numerator, upper.denominator))
        lower_comparison = a.sign(endpoint_dot-cos_lower)
        upper_comparison = a.sign(endpoint_dot-cos_upper)
        proof = dict(method='strict spherical-triangle interval propagation',
                     face_indices=selected, pivot=pivot, endpoint_vertices=[start, end],
                     face_angles_over_pi=list(map(str, angles)),
                     endpoint_angle_interval_over_pi=[str(lower), str(upper)],
                     interval_is_open=True, propagation_intervals_over_pi=trace,
                     endpoint_dot_exact=encode_scalar(endpoint_dot),
                     reference='docs/SPHERICAL-STARS.txt')
        if lower_comparison == 0 or upper_comparison == 0:
            return dict(status='boundary', reason='Endpoint lies on a strict-chain interval boundary',
                        proof=proof)
        if lower_comparison > 0 or upper_comparison < 0:
            return unsupported('Endpoint is outside the strict-chain interval; no exclusion is claimed',
                               proof=proof)
        return dict(status='metric_family', dimension=len(selected)-2, metric_only=True,
                    admissible_geometry_proved=False,
                    reason='A nonempty open polytope of internal spherical diagonals gives a continuous metric family',
                    proof=proof)
    except Undecided as error:
        return dict(status='singular', reason='Exact spherical-chain comparison unresolved',
                    detail=str(error))
