"""Exact preparation of a circle secant line with its collision factor removed.

No numerical evaluator, field construction, roots, solver, or body decision.
The caller supplies its selected exact scalar type and exact sign operation.
Unsupported geometry returns None; malformed types and expired work raise.
"""

SCHEMA = 'checked-circle-secant-v1'


class _Inconclusive(Exception):
    pass


def prepare(origin, q, n, radius, seed, *, circle_label, point_label,
            scalar_type, sign, check_deadline=None):
    """Return exact linear direction coefficients for both circle charts.

    ``sign(x)`` returns -1, 0, 1, or None if inconclusive. The selected
    scalar type must implement exact arithmetic and construction from integers;
    its origin/runtime is the caller's source-binding obligation. This routine
    does not infer exactness from numerical closeness. ``seed`` must be the
    caller's established fixed seed, not a point varying with the parameter.

    Coefficient pairs mean [constant, linear]. The returned direction is
    q_coefficient(t)*q + n_coefficient(t)*n. A sphere consumer may normalize
    cross(b-a,d) only when its squared norm is proved positive, and must retain
    BOTH sphere signs. No claim is made about admissibility or existence.
    """
    if scalar_type in (float, complex, int, bool):
        raise TypeError('An exact field scalar type is required')
    if type(circle_label) is not int or type(point_label) is not int:
        raise TypeError('Normalized integer labels required')
    if circle_label == point_label or circle_label in seed or point_label not in seed:
        return None
    origin, q, n, b = map(tuple, (origin, q, n, seed[point_label]))
    if any(len(v) != 3 for v in (origin, q, n, b)):
        raise ValueError('Three-dimensional frame and seed required')
    if any(type(x) is not scalar_type for v in (origin, q, n, b) for x in v) or type(radius) is not scalar_type:
        raise TypeError('All geometry must use the selected exact scalar type')
    zero, one = scalar_type(0), scalar_type(1)

    def sg(x):
        if check_deadline is not None:
            check_deadline()
        value = sign(x)
        if value is None:
            raise _Inconclusive
        if type(value) is not int or value not in (-1, 0, 1):
            raise ValueError('Invalid exact sign result')
        return value

    def dot(x, y):
        return sum((a*b for a, b in zip(x, y)), zero)

    try:
        if sg(radius) != 1:
            return None
        if any(sg(x) for x in (dot(q, q)-one, dot(n, n)-one, dot(q, n))):
            return None
        v = tuple(x-y for x, y in zip(b, origin))
        cosine, sine = dot(v, q)/radius, dot(v, n)/radius
        if any(sg(x-radius*(cosine*a+sine*c)) for x, a, c in zip(v, q, n)):
            return None
        if sg(cosine*cosine+sine*sine-one):
            return None
        # The usual half-angle pair vanishes only at cosine=-1, sine=0.
        N, D = (one, zero) if sg(one+cosine) == 0 else (sine, one+cosine)
        if sg(N*N+D*D) != 1:
            raise ValueError('Invalid checked homogeneous parameter')
    except _Inconclusive:
        return None
    if check_deadline is not None:
        check_deadline()
    return dict(schema=SCHEMA, circle_label=circle_label, point_label=point_label,
                frame=dict(origin=origin, q=q, n=n, radius=radius), point=b,
                cosine=cosine, sine=sine, homogeneous_parameter=dict(N=N, D=D),
                charts={
                    'direct': dict(q=(-N, -D), n=(D, -N), collision_factor=(-N, D)),
                    'reciprocal': dict(q=(-D, -N), n=(-N, D), collision_factor=(D, -N))},
                both_sphere_signs_required=True,
                collision_inadmissible_only_by_distinct_labels=True,
                zero_cross_direction_requires_original_fallback=True,
                classification_complete=False)
