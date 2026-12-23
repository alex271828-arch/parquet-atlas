"""Accept verified geometric inequalities without recomputing exact volumes.

Faces have the normal runtime precondition: one normalized oriented panel
sphere. Every success first checks all exact face chords and distinct vertices.
The supporting-facet and radial tests below prove sufficient strict-kernel
conditions on exact-containing coordinate balls. A failed test is inconclusive;
the unchanged general dispatcher retains closed-kernel boundary cases.

Neither theorem requires the algebraic value of a volume or face margin.
Certified outward face cycles supply the orientation needed by proper_orbits.
"""
from fractions import Fraction
from time import monotonic

from flint import ctx
import runtime
import classifier_dispatch as inherited_dispatch
from trivalent_geometry import coordinate_boxes
from trivalent_metric import cross, sub


def _support(faces, data):
    """Interval-positive facet inequalities; uncertainty never excludes a pose."""
    scale, bounds, boxes = data
    orientation, tests, lower = None, 0, None
    for face in faces:
        a, b, c = face[:3]
        normal = cross(sub(boxes[b], boxes[a]), sub(boxes[c], boxes[a]))
        outside = boxes.keys() - set(face)
        if not outside:
            return None
        for vertex in sorted(outside):
            value = sum(x*y for x, y in zip(normal, sub(boxes[a], boxes[vertex])))
            sign = 1 if value > 0 else -1 if value < 0 else 0
            if not sign or (orientation is not None and sign != orientation):
                return None
            orientation = sign
            positive = value*sign
            bound = positive.lower()
            lower = bound if lower is None or bound < lower else lower
            tests += 1
    if orientation is None:
        return None
    return dict(
        method='strict supporting facets verified on exact-containing coordinate balls',
        proper_embedding=True, kernel_kind='strict_feasible', all_vertices_exposed=True,
        oriented_faces=faces if orientation == 1 else [face[::-1] for face in faces],
        coordinate_scale=scale, coordinate_bounds=bounds, off_face_tests=tests,
        off_face_margin_lower=str(lower),
        kernel_witness=dict(kind='vertex_barycenter', vertex_order=sorted(boxes),
                            common_weight=[1, len(boxes)]),
        orientation_witness='certified outward face cycles',
        metric_precondition='complete exact regular-face chord and distinct-vertex checks',
        derived_quantities_omitted=['exact face margins', 'exact volume'])


def _radial(faces, data):
    """Reuse the complete interval strict-star/winding certificate directly."""
    from island_growth import radial_backend
    scale, bounds, boxes = data
    certificate = radial_backend().certify_geometry(faces, boxes, require_exposed=False)
    if not certificate['geometry_certified']:
        return None
    star = certificate['strict_star']
    oriented = certificate['oriented_faces']
    if star['orientation'] < 0:
        oriented = [face[::-1] for face in oriented]
    # Constructing three rational numerals is inexpensive. No exact normals,
    # determinant sums, face margins, or volume expressions are constructed.
    center = [runtime.A(Fraction(a, b)).text() for a, b in star['center_rational']]
    return dict(
        method='strict kernel and single-winding links verified on exact-containing coordinate balls',
        proper_embedding=True, kernel_kind='strict_feasible', all_vertices_exposed=None,
        oriented_faces=oriented, coordinate_scale=scale, coordinate_bounds=bounds,
        radial_certificate=certificate, visibility_center=center,
        orientation_witness='certified outward face cycles',
        metric_precondition='complete exact regular-face chord and distinct-vertex checks',
        derived_quantities_omitted=['exact face margins', 'exact volume'])


def classify_pose(faces, points, deadline=None, profile=None, *, distance_cache=None):
    """Return the normal verdict/body shape; keep inherited general fallback.

    Native arithmetic and LP operations still need the normal command's parent
    watchdog. A deadline does not authorize classifying an unfinished predicate.
    """
    began = monotonic()

    def finish(verdict, info, route):
        if profile is not None:
            profile.update(route=route, seconds=monotonic()-began)
        return verdict, info

    def expired():
        return deadline is not None and monotonic() >= deadline

    if set(points) != {v for face in faces for v in face}:
        return finish('open', dict(reason='Incomplete vertex placement'), 'incomplete')
    if expired():
        return finish('open', dict(reason='Geometry allowance exhausted'), 'allowance')
    checked = monotonic()
    try:
        runtime._check(faces, points)
    except runtime.Excluded as error:
        return finish('excluded', dict(reason='incorrect metric placement', detail=str(error)),
                      'exact metric exclusion')
    if profile is not None:
        profile['metric_check_seconds'] = monotonic()-checked
    checked = monotonic()
    with ctx.workprec(160):
        data = coordinate_boxes(points)
        if profile is not None:
            profile['coordinate_enclosure_seconds'] = monotonic()-checked
        if data is not None:
            for probe, name, key in (
                    (_support, 'interval supporting facets', 'support_probe_seconds'),
                    (_radial, 'interval strict kernel and radial winding', 'radial_probe_seconds')):
                if expired():
                    return finish('open', dict(reason='Geometry allowance exhausted'), 'allowance')
                checked = monotonic()
                geometry = probe(faces, data)
                if profile is not None:
                    profile[key] = monotonic()-checked
                if geometry is not None:
                    checked = monotonic()
                    body = inherited_dispatch._body(points, geometry, distance_cache)
                    if profile is not None:
                        profile['metric_bank_seconds'] = monotonic()-checked
                    return finish('admissible', body, name+' with full exact metric validation')
    fallback_profile = {} if profile is not None else None
    verdict, info = inherited_dispatch.classify_pose(faces, points, deadline, fallback_profile)
    if profile is not None:
        profile['fallback'] = fallback_profile
    return finish(verdict, info, 'inherited closed-kernel dispatcher')
