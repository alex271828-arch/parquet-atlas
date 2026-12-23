"""Outward necessary evaluator for arbitrary proper-piece action plans.

This module excludes boxes only. Every surviving, singular, unfinished, or
budget-limited branch remains OPEN. It never accepts a realization. All source
constants and geometric restrictions come from the supplied original faces.
"""
from collections import Counter
from hashlib import sha256
from itertools import combinations
import json

from flint import arb, arb_mat, ctx
import interval_pruning as ip
import geometry_pruning as gp
import runtime
import proper_piece_planning as planning
from radius_box_propagation import RadiusBoxes, InconsistentBalls
from univariate_piece_ranges import FixedCirclePiece

add, sub, scale, dot, cross = (getattr(ip, name) for name in ('add', 'sub', 'scale', 'dot', 'cross'))


def square(x):
    return (x*x).nonnegative_part()


def norm(v):
    return sum((square(x) for x in v), arb(0))


class Empty(Exception):
    pass


class Undecided(Exception):
    pass


def _constant(pair):
    return arb(pair[0]) + arb(pair[1])*arb(5).sqrt()


def _finite(points):
    return all(x.is_finite() for p in points.values() for x in p)


def _restrict(value, lower, upper):
    if not value.is_finite():
        raise Undecided('nonfinite interval')
    try:
        return value.intersection(arb(lower).union(arb(upper)))
    except ValueError as exc:
        raise Empty('disjoint necessary interval') from exc


class ProperPiece:
    def __init__(self, faces, *, action_plan=None, base_face=None,
                 precision=128, geometry=True, geometry_seconds=.003,
                 extension_faces=None):
        self.faces = [list(f) for f in faces]
        self.precision = precision
        self.geometry = geometry
        self.geometry_seconds = geometry_seconds
        self.extension_faces = None if extension_faces is None else [list(f) for f in extension_faces]
        self.extra_required_pairs = set()
        self.plan = planning.plan(self.faces, base_face=base_face) if action_plan is None else action_plan
        digest = sha256(json.dumps(self.faces, separators=(',', ':')).encode()).hexdigest()
        if self.plan['input_face_sha256'] != digest:
            raise ValueError('Action plan belongs to a different original face list')
        if not self.plan['supported']:
            raise ValueError('No supported two-circle construction')
        self.selected = self.plan['selected']
        self.base = self.selected['base_face']
        self.proper_stars = [(s['center'], list(s['rays'])) for s in self.plan['stars']]
        self.vertices = sorted({v for f in self.faces for v in f})
        self.steps = self.selected['tail']['steps']
        with ctx.workprec(self.precision):
            base = self.faces[self.selected['base_face']]
            self.seed = ip.boxes({v: (x, y, runtime.A())
                                 for v, (x, y) in zip(base, runtime.panel(len(base)))})
            self.req = ip._requirements(tuple(map(tuple, self.faces)), self.precision)
            self._add_extension_requirements()
            self.radius_boxes = RadiusBoxes(self.req)
            self.frames = []
            for parameter in self.selected['parameters']:
                a, b = parameter['anchors']
                target = parameter['vertex']
                edge = sub(self.seed[b], self.seed[a])
                d2 = self.req[tuple(sorted((a, b)))][0]
                ra, rb = (self.req[tuple(sorted((target, v)))][0] for v in (a, b))
                if not d2 > 0:
                    raise ValueError('Fixed circle lacks a positive constant anchor distance')
                coefficient = (ra-rb+d2)/(2*d2)
                height2 = ra-coefficient*coefficient*d2
                if not height2 > 0:
                    raise ValueError('Fixed circle radius was not proved positive')
                normal = (arb(0), arb(0), arb(1))
                self.frames.append(dict(center=add(self.seed[a], scale(edge, coefficient)),
                    radial=scale(cross(normal, edge), 1/d2.sqrt()), normal=normal,
                    radius=height2.sqrt(), target=target))
            self.star_constants = [dict(numerator=_constant(s['numerator']),
                lower=_constant(s['denominator_lower'])) for s in self.plan['stars']]
            self.univariate = self._compile_univariate_blocks()
        unit = {pair for pair, values in planning._prescriptions(self.faces).items() if (1, 1) in values}
        neighbors = {v: set() for v in self.vertices}
        for a, b in unit:
            neighbors[a].add(b)
            neighbors[b].add(a)
        self.diameter_pairs = sorted({tuple(sorted((b, c))) for o, x in unit
                                     for b, c in combinations(neighbors[o] & neighbors[x], 2)})

    def _add_extension_requirements(self):
        """Add necessary original-component chords, never expression identities.

Only chords whose endpoints belong to the selected core enter the contractor.
The original core faces, action plan, frames, and implicit root equations stay
unchanged. Extra constraints describe extendability, not standalone core roots.
"""
        if self.extension_faces is None:
            return
        def cyclic(face):
            t = tuple(face); reverse = t[::-1]
            return min(*(t[i:]+t[:i] for i in range(len(t))),
                       *(reverse[i:]+reverse[:i] for i in range(len(t))))
        core = Counter(map(cyclic, self.faces))
        full = Counter(map(cyclic, self.extension_faces))
        if any(full[face] < count for face, count in core.items()):
            raise ValueError('Extension faces must contain every original core face')
        known = set(self.vertices)
        original = planning._prescriptions(self.faces)
        extended = planning._prescriptions(self.extension_faces)
        requirements = ip._requirements(tuple(map(tuple, self.extension_faces)), self.precision)
        for pair, prescribed in extended.items():
            if not set(pair) <= known or not set(prescribed)-set(original.get(pair, ())):
                continue
            # Keep construction radii first. Additional, even conflicting,
            # radii are residual requirements checked wherever both ends exist.
            self.req[pair] = list(self.req.get(pair, ()))+list(requirements[pair])
            self.extra_required_pairs.add(pair)

    def _compile_univariate_blocks(self):
        """Recognize independent fixed-circle/star/panel subexpressions.

The present helper supports an equilateral unit circle only. Other original
chord/radius choices deliberately keep the general constant-frame evaluation.
No computed point outside the fixed base may be treated as a constant here.
"""
        blocks = {}
        fixed = set(self.seed)
        for parameter_index, parameter in enumerate(self.selected['parameters']):
            if parameter['squared_anchor_distance'] != [1, 1] or parameter['squared_radii'] != [[1, 1], [1, 1]]:
                continue
            moving = parameter['vertex']
            for star_stage, step in enumerate(self.steps):
                if step['kind'] != 'proper_star' or moving not in step['sum_anchors']:
                    continue
                paired = next(v for v in step['sum_anchors'] if v != moving)
                if not {step['center'], step['other'], paired} <= fixed:
                    continue
                target = step['vertex']
                allowed = fixed | {moving, target}
                for panel_stage in range(star_stage+1, len(self.steps)):
                    panel_step = self.steps[panel_stage]
                    if panel_step['kind'] != 'panel' or target not in panel_step['anchors']:
                        continue
                    if not set(panel_step['anchors']) <= allowed:
                        continue
                    face = self.faces[panel_step['face']]
                    anchors = panel_step['anchors']
                    coeff = ip._affine_coefficients(len(face), tuple(face.index(v) for v in anchors), self.precision)
                    star = dict(center=step['center'], target=target, other=step['other'],
                                a=step['sum_anchors'][0], b=step['sum_anchors'][1])
                    for chart in (-1, 1):
                        block = FixedCirclePiece(self.seed,
                            (moving, *parameter['anchors']), star, face, anchors,
                            [(1-x-y, x, y) for x, y in coeff],
                            self.star_constants[step['star_index']]['numerator'], chart)
                        blocks.setdefault(panel_stage, []).append((parameter_index, chart, block))
                    break
        return blocks

    @staticmethod
    def trig(t, chart):
        if chart not in (-1, 1):
            raise ValueError('Circle chart must be -1 or +1')
        q = square(t)
        return (_restrict(chart*(1-q)/(1+q), -1, 1),
                _restrict(chart*2*t/(1+q), -1, 1))

    def check(self, points):
        if not _finite(points):
            raise Undecided('nonfinite coordinate enclosure')
        for (a, b), lengths in self.req.items():
            if a not in points or b not in points:
                continue
            d2 = norm(sub(points[a], points[b]))
            if not d2.is_finite():
                raise Undecided('nonfinite chord enclosure')
            if any(not d2.overlaps(length) for length in lengths):
                raise Empty('original chord '+str((a, b)))
        for a, b in self.diameter_pairs:
            if a in points and b in points and norm(sub(points[a], points[b])) > 3:
                raise Empty('common unit centers diameter '+str((a, b)))

    def contract(self, points, changed):
        if not _finite(points):
            raise Undecided('nonfinite construction result')
        try:
            result, updates = self.radius_boxes.contract(points, changed)
        except InconsistentBalls as exc:
            raise Empty('original radius coordinate bounds') from exc
        return result, updates

    def _merge(self, points, placed):
        result = dict(points)
        for v, q in placed.items():
            if not all(x.is_finite() for x in q):
                raise Undecided('nonfinite required placement')
            if v not in result:
                result[v] = q
                continue
            # A new enclosure is an additional constraint, never permission to
            # widen the retained coordinate. Roundoff ties keep the old ball.
            merged = []
            for old, restriction in zip(result[v], q):
                try:
                    candidate, _ = RadiusBoxes.intersection(old, restriction)
                except InconsistentBalls as exc:
                    raise Empty('disjoint required placements') from exc
                merged.append(candidate)
            result[v] = tuple(merged)
        return self.contract(result, placed.keys())

    def _balls(self, points, target):
        choices = [(v, self.req[tuple(sorted((v, target)))][0])
                   for v in sorted(points) if tuple(sorted((v, target))) in self.req]
        if not choices:
            raise Undecided('no bounded fallback anchors')
        result = None
        for anchor, radius2 in choices:
            if not radius2.is_finite() or not radius2 > 0:
                raise Undecided('uncertain original radius')
            spread = arb(0, 1)*radius2.sqrt()
            box = tuple(x+spread for x in points[anchor])
            if result is None:
                result = box
            else:
                try:
                    result = tuple(x.intersection(y) for x, y in zip(result, box))
                except ValueError as exc:
                    raise Empty('disjoint original sphere coordinate boxes') from exc
        return result

    def complete_balls(self, points):
        result = dict(points)
        while len(result) < len(self.vertices):
            progress = False
            for v in self.vertices:
                if v in result:
                    continue
                try:
                    result[v] = self._balls(result, v)
                except Undecided:
                    continue
                progress = True
            if not progress:
                raise Undecided('disconnected unconstructed vertices')
        return self.contract(result, result.keys())[0]

    def _sphere(self, points, step):
        target = step['vertex']
        if step.get('frame') == 'unit_center_pair':
            center = points[step['center']]
            a, b = (points[v] for v in step['other_anchors'])
            u, w = sub(a, center), sub(b, center)
            D = _restrict(2+2*dot(u, w), 1, 4)
            foot = add(center, scale(add(u, w), 1/D))
            N = cross(u, w)
            G = D*(4-D)/4
            try:
                G = G.intersection(norm(N))
            except ValueError as exc:
                raise Empty('inconsistent sphere normal identities') from exc
            height = (1-1/D).nonnegative_part()
            if not G.is_finite() or not height.is_finite():
                raise Undecided('nonfinite sphere quantities')
            if not G > 0:
                spread = arb(0, 1)*height.sqrt()
                coarse = tuple(x+spread for x in foot)
                balls = self._balls(points, target)
                try:
                    coarse = tuple(x.intersection(y) for x, y in zip(coarse, balls))
                except ValueError as exc:
                    raise Empty('singular sphere coordinate bounds') from exc
                return [({target: coarse}, 'both', True)]
            off = scale(N, (height/G).nonnegative_part().sqrt())
        else:
            a, b, c = (points[v] for v in step['anchors'])
            ra, rb, rc = (self.req[tuple(sorted((target, v)))][0] for v in step['anchors'])
            u, w = sub(b, a), sub(c, a)
            N = cross(u, w)
            G = norm(N)
            if not G.is_finite():
                raise Undecided('nonfinite sphere Gram')
            if not G > 0:
                return [({target: self._balls(points, target)}, 'both', True)]
            uu, uw, ww = norm(u), dot(u, w), norm(w)
            h, k = (ra-rb+uu)/2, (ra-rc+ww)/2
            offset = add(scale(u, (ww*h-uw*k)/G), scale(w, (uu*k-uw*h)/G))
            foot = add(a, offset)
            height = ra-norm(offset)
            if height < 0:
                raise Empty('negative sphere height')
            if not height.is_finite():
                raise Undecided('nonfinite sphere height')
            off = scale(N, (height.nonnegative_part()/G).nonnegative_part().sqrt())
        return [({target: sub(foot, off)}, -1, False),
                ({target: add(foot, off)}, 1, False)]

    def _multisphere(self, points, step):
        """Solve sphere differences with an absolute fixed center.

For A_i=2(p_i-p_o), any constant x0 gives the identical equation
A_i(p_target-x0)=|p_i-x0|²-|p_o-x0|²+r_o-r_i.  Evaluating that
centered residual avoids the dependency in an uncertain relative origin.
Only proved nonsingular minors contribute bounds.  Their intersections are
necessary coordinate constraints, not analytic derivative expressions.
"""
        target = step['vertex']
        origin = step['linear_origin']
        r0 = self.req[tuple(sorted((target, origin)))][0]
        anchors = [v for v in step['anchors'] if v != origin]
        rays = [sub(points[v], points[origin]) for v in anchors]
        rows = [scale(v, 2) for v in rays]
        rhs = [norm(ray)+r0-self.req[tuple(sorted((target, v)))][0]
               for v, ray in zip(anchors, rays)]
        choices = []
        for ids in combinations(range(len(rows)), 3):
            matrix = arb_mat([rows[i] for i in ids])
            determinant = matrix.det()
            score = abs(float(determinant.mid())) if determinant.is_finite() else 0
            choices.append((score, ids, matrix, determinant))
        retained = None
        for _, ids, matrix, determinant in sorted(choices, key=lambda row: row[0], reverse=True):
            if not determinant.is_finite() or determinant.contains(0):
                continue
            try:
                answer = matrix.solve(arb_mat([[rhs[i]] for i in ids]))
            except (ValueError, ZeroDivisionError):
                continue
            x = tuple(answer[i, 0] for i in range(3))
            if not all(v.is_finite() for v in x):
                continue
            if any(not dot(row, x).overlaps(value) for row, value in zip(rows, rhs)):
                raise Empty('inconsistent sphere difference equations')
            point = add(points[origin], x)
            if retained is None:
                retained = self._balls(points, target)
            try:
                retained = tuple(RadiusBoxes.intersection(a, b)[0] for a, b in zip(retained, point))
            except InconsistentBalls as exc:
                raise Empty('sphere linear solution outside original radius bounds') from exc
            # This exact dyadic vector only selects the center of an identity;
            # it is never treated as a root or an exclusion certificate.
            fixed = tuple(q.mid() for q in point)
            origin_norm = norm(sub(points[origin], fixed))
            centered = [norm(sub(points[v], fixed))-origin_norm+r0
                        -self.req[tuple(sorted((target, v)))][0] for v in anchors]
            try:
                delta_matrix = matrix.solve(arb_mat([[centered[i]] for i in ids]))
            except (ValueError, ZeroDivisionError):
                continue
            delta = tuple(delta_matrix[i, 0] for i in range(3))
            if not all(q.is_finite() for q in delta):
                continue
            if any(not dot(row, delta).overlaps(value) for row, value in zip(rows, centered)):
                raise Empty('inconsistent centered sphere difference equations')
            try:
                candidate = add(fixed, delta)
                retained = tuple(RadiusBoxes.intersection(a, b)[0] for a, b in zip(retained, candidate))
            except InconsistentBalls as exc:
                raise Empty('centered sphere linear ranges disjoint') from exc
        if retained is not None:
            return [({target: retained}, 'linear', False)]
        return [(point, sign, True) for point, sign, uncertain in self._sphere(points, step['fallback'])]

    def _action(self, points, step):
        kind = step['kind']
        if kind == 'panel':
            children, _ = ip._children(self.faces, points, step, self.req, self.precision)
            return [(children[0], None, False)]
        if kind == 'proper_star':
            v, target = step['center'], step['vertex']
            a, b = step['sum_anchors']
            axis = sub(add(points[a], points[b]), scale(points[v], 2))
            den = norm(axis)
            try:
                den = den.intersection(2+2*dot(sub(points[a], points[v]), sub(points[b], points[v])))
            except ValueError as exc:
                raise Empty('inconsistent proper star identities') from exc
            constants = self.star_constants[step['star_index']]
            den = _restrict(den, constants['lower'], 4)
            if not den > 0:
                raise Undecided('unresolved positive proper star denominator')
            point = add(sub(scale(points[v], 2), points[step['other']]),
                        scale(axis, constants['numerator']/den))
            return [({target: point}, None, False)]
        if kind == 'sphere':
            return self._sphere(points, step)
        if kind == 'multisphere':
            return self._multisphere(points, step)
        raise Undecided('unsupported action '+str(kind))

    def repropagate_linear_tail(self, points):
        """One monotone pass after other coordinate bounds have contracted.

Only unique linear, proper-star, and affine-panel placements are replayed.
Unknown ranks, multiple sphere children, and ordinary sphere steps keep their
old bounds.  These are necessary coordinate constraints, never Jet expressions.
"""
        out = dict(points); started = False; applied = 0
        for step in self.steps:
            started = started or step['kind'] == 'multisphere'
            if not started or step['kind'] not in ('multisphere', 'proper_star', 'panel'):
                continue
            try:
                # Bypass scheduling/sign-mask overrides: only a unique,
                # non-uncertain child is used and all other cases are retained.
                children = ProperPiece._action(self, out, step)
                if len(children) != 1 or children[0][2]:
                    continue
                placed = children[0][0]
                if not set(placed) <= out.keys():
                    continue
                narrowed, _ = self._merge(out, placed)
                self.check(narrowed)
            except (Undecided, ArithmeticError, ZeroDivisionError, KeyError):
                continue
            out = narrowed; applied += 1
        return out, applied

    def evaluate(self, charts, bounds, return_points=False, max_branches=256):
        if len(charts) != 2 or len(bounds) != 4 or max_branches < 1:
            raise ValueError('Expected two charts, two closed parameter intervals, positive branch budget')
        if any(bounds[i] > bounds[i+1] or bounds[i] < -1 or bounds[i+1] > 1 for i in (0, 2)):
            raise ValueError('Parameter intervals must lie in [-1,1]')
        with ctx.workprec(self.precision):
            return self._evaluate(charts, bounds, return_points, max_branches)

    def _evaluate(self, charts, bounds, return_points, max_branches):
        reasons, uncertainties = Counter(), Counter()
        survivors = []
        updates = 0
        def retain(points, signs, reason, stage):
            row = dict(signs=signs, reason=reason, stage=stage)
            if return_points:
                row['known_points_arb'] = dict(points)
                try:
                    row['points_arb'] = self.complete_balls(points)
                except Empty as exc:
                    reasons[str(exc)] += 1
                    return
                except Undecided:
                    row['points_arb'] = dict(points)
            survivors.append(row)
        points = dict(self.seed)
        intervals = [arb(bounds[2*i]).union(arb(bounds[2*i+1])) for i in range(2)]
        try:
            for i, frame in enumerate(self.frames):
                # Form each endpoint before taking its midpoint; this avoids
                # losing enclosure through host-language midpoint rounding.
                co, si = self.trig(intervals[i], charts[i])
                point = add(frame['center'], scale(add(scale(frame['radial'], co),
                    scale(frame['normal'], si)), frame['radius']))
                points, count = self._merge(points, {frame['target']: point})
                updates += count
                self.check(points)
        except Empty as exc:
            return dict(excluded=True, branches=0, reason=str(exc), radius_updates=updates)
        except Undecided as exc:
            retain(points, [], str(exc), -1)
            return dict(excluded=not survivors, branches=len(survivors), survivors=survivors,
                        reason=str(exc), radius_updates=updates)
        queue = [(0, points, [])]
        processed = 0
        while queue:
            stage, points, signs = queue.pop()
            if processed >= max_branches:
                retain(points, signs, 'action branch budget', stage)
                continue
            processed += 1
            if stage == len(self.steps):
                try:
                    self.check(points)
                    if self.geometry:
                        answer = gp.exclude_transverse_crossing_boxes(self.faces, points,
                            precision=self.precision, seconds=self.geometry_seconds)
                        if answer['excluded']:
                            raise Empty('original face transverse crossing')
                    retain(points, signs, 'all necessary checks survive', stage)
                except Empty as exc:
                    reasons[str(exc)] += 1
                except Undecided as exc:
                    retain(points, signs, str(exc), stage)
                continue
            step = self.steps[stage]
            try:
                children = self._action(points, step)
            except Empty as exc:
                reasons[str(exc)] += 1
                continue
            except Undecided as exc:
                retain(points, signs, str(exc), stage)
                continue
            for placed, sign, uncertain in children:
                path = signs+[dict(stage=stage, sign=sign)] if sign is not None else signs
                if uncertain:
                    uncertainties[step['kind']+':'+str(step.get('vertex'))] += 1
                try:
                    child, count = self._merge(points, placed)
                    updates += count
                    for parameter_index, chart, block in self.univariate.get(stage, ()):
                        if chart != charts[parameter_index]:
                            continue
                        # A failed optional range calculation is inconclusive;
                        # the independently valid general enclosure is kept.
                        try:
                            ranges = block.ranges(intervals[parameter_index])
                        except (ValueError, ZeroDivisionError):
                            uncertainties['univariate_range'] += 1
                            continue
                        ranges = {v: q for v, q in ranges.items() if v in child}
                        child, count = self._merge(child, ranges)
                        updates += count
                    self.check(child)
                    queue.append((stage+1, child, path))
                except Empty as exc:
                    reasons[str(exc)] += 1
                except Undecided as exc:
                    retain(points, signs, str(exc), stage)
        return dict(excluded=not survivors, branches=len(survivors), survivors=survivors,
                    reason='all finite branches excluded' if not survivors else 'surviving finite branches',
                    reasons=dict(reasons), uncertainties=dict(uncertainties),
                    radius_updates=updates, processed_actions=processed,
                    positive_acceptance=False)
