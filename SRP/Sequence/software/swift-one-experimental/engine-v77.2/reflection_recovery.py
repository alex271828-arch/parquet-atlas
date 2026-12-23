"""Checked reflection reduction and exact recovery in a fixed planar gauge.

This is a coordinate symmetry check, not an assumed combinatorial symmetry.
The supported fixed-circle formula is center + radius*(radial*cos + normal*sin),
where cos=s*(1-t*t)/(1+t*t), sin=s*2*t/(1+t*t).  With the checked frames,
reflection in z=0 sends every parameter t to -t and keeps each chart s.
Thus the closed half-domain first_chart*t1 >= 0 covers every orbit.  Its
boundary must be retained, and every certified root must have its reflected
box restored unless a later, separate output-equivalence rule identifies it.

Exact polynomial parity verifies reconstruction and zero-set invariance.
Failure to establish any hypothesis disables the reduction; it excludes no
configuration.  Reflection alone never establishes distinctness of roots.
"""
from hashlib import sha256
import json

from lifted_exact_seed import ExactSeedVerifier


def _parity(polynomial, z_indices):
    return {sum(m[i] for i in z_indices) % 2
            for m, coefficient in polynomial.items() if coefficient}


def _check_closure(closure):
    exact = ExactSeedVerifier(closure)
    z_raw = [i for i, (_, axis) in enumerate(exact.variable_map) if axis == 2]
    point_count = term_count = 0
    for point in exact.reduced['points'].values():
        for axis, polynomial in enumerate(point):
            if not _parity(polynomial, z_raw) <= {int(axis == 2)}:
                raise ValueError('Point reconstruction does not commute with z reflection')
            point_count += 1
            term_count += len(polynomial)
    row_signs = []
    for polynomial in exact.reduced['equations']:
        parity = _parity(polynomial, z_raw)
        if len(parity) > 1:
            raise ValueError('A closure equation has mixed z parity')
        row_signs.append(-1 if parity == {1} else 1)
    return dict(variable_map=[list(pair) for pair in closure.variables],
                negated_indices=[i for i, (_, axis) in enumerate(closure.variables) if axis == 2],
                point_polynomials=point_count, point_terms=term_count,
                equation_signs=row_signs)


def verify(model, original, strengthened=None):
    """Return a JSON-safe checked reduction, or supported=False with its reason.

The caller must use the same model and closures when consuming this result.
Only the established ProperPiece fixed-circle parameter convention is covered.
"""
    result = dict(schema='fixed-plane-reflection-v1', supported=False)
    try:
        if original is None or original.faces != model.faces:
            raise ValueError('Missing closure for the supplied original faces')
        if not model.seed or not all(point[2].is_zero() for point in model.seed.values()):
            raise ValueError('The fixed seed is not exactly in z=0')
        if not model.frames or len(model.frames) != len(model.selected['parameters']):
            raise ValueError('Missing fixed-circle frames')
        for frame, parameter in zip(model.frames, model.selected['parameters']):
            if frame['target'] != parameter['vertex']:
                raise ValueError('Fixed-circle frame and parameter targets differ')
            if not (frame['center'][2].is_zero() and frame['radial'][2].is_zero()
                    and frame['normal'][0].is_zero() and frame['normal'][1].is_zero()
                    and (frame['normal'][2]-1).is_zero() and frame['radius'] > 0):
                raise ValueError('Fixed-circle reflection or positive-radius hypothesis failed')
        checked = _check_closure(original)
        if not checked['negated_indices']:
            raise ValueError('Closure has no reflected coordinate variables')
        checks = dict(original=checked)
        if strengthened is not None:
            if strengthened.faces != model.faces:
                raise ValueError('Strengthened closure uses different original faces')
            extra = _check_closure(strengthened)
            if extra['variable_map'] != checked['variable_map']:
                raise ValueError('Closure coordinate maps differ')
            checks['strengthened'] = extra
        result.update(supported=True,
            face_sha256=sha256(json.dumps(model.faces, separators=(',', ':')).encode()).hexdigest(),
            variable_map=checked['variable_map'], negated_indices=checked['negated_indices'],
            first_circle_target=model.frames[0]['target'], checks=checks,
            parameter_map='charts unchanged; all t coordinates negated',
            ordinary_sphere_sign_map='all cross-product sphere signs negated',
            representative_condition='first_chart_sign * t1 >= 0',
            boundary_retained=True, restore_reflected_roots=True)
    except (ValueError, TypeError, KeyError, IndexError, AttributeError, NotImplementedError) as exc:
        result['reason'] = str(exc)
    return result


def mirror_box(box, verification):
    """Exact image of an Arb box; neither intersection nor numerical fitting."""
    if not verification.get('supported'):
        raise ValueError('Reflection recovery requires a supported verification')
    if len(box) != len(verification['variable_map']):
        raise ValueError('Root box and verified coordinate map differ')
    negated = set(verification['negated_indices'])
    return [-value if i in negated else value for i, value in enumerate(box)]


def mirror_neighborhood(root, verification, source_index=None):
    """Transfer proved metric existence/uniqueness through a checked bijection.

The geometric admissibility flag is deliberately retained as supplied; this
operation does not add an admissibility or a complete-enumeration claim.
Do not merge this result with another root merely because their boxes overlap.
"""
    if root.get('metric_existence_unique') is not True:
        raise ValueError('An existing certified metric root neighborhood is required')
    result = dict(root)
    result['box'] = mirror_box(root['box'], verification)
    result['origin'] = 'exact reflection of a certified metric root neighborhood'
    result['reflection_transfer'] = dict(schema=verification['schema'],
        source_index=source_index, negated_indices=list(verification['negated_indices']))
    return result
