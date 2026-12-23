"""Complete parameter coverage for dependent one-circle constructions.

Every compact circle chart and sphere sign is covered by closed dyadic cells.
Only a strict metric or intersection contradiction removes a cell. Unresolved
cells are returned explicitly, including singular square-root boundaries.
Surviving smooth roots are isolated and recovered as exact lazy coordinates.
Sampled roots are never promoted to a finite bank without complete coverage.
"""
from collections import Counter
from itertools import product
import time

from flint import arb, ctx

from srp_realizer._island_support.srp_exact.arithmetic import arithmetic_for, Undecided
from srp_realizer._island_support.srp_exact.circle_recovery import interval_geometry_pruner
from .dependent_construction import compile_construction
from .dependent_intervals import Taylor, NonsmoothInterval, value, dyadic_cell, dyadic_endpoints


def _sub(a,b): return tuple(x-y for x,y in zip(a,b))
def _dot(a,b): return sum((x*y for x,y in zip(a,b)),arb(0))
def _cross(a,b):
    return tuple(a[i]*b[j]-a[j]*b[i] for i,j in ((1,2),(2,0),(0,1)))


class ConstructionEvaluator:
    def __init__(self, plan):
        self.plan = plan
        a = arithmetic_for(plan['fixed_points'])
        self.fixed = {int(v):tuple(a.ball(x) for x in p) for v,p in plan['fixed_points'].items()}
        circle = plan['circle']
        self.mid = tuple(a.ball(x) for x in circle['center'])
        self.u = tuple(a.ball(x) for x in circle['basis_u'])
        self.v = tuple(a.ball(x) for x in circle['basis_v'])
        self.steps = []
        for source in plan['steps']:
            step = dict(source)
            if step['kind'] == 'sphere':
                step['radii_squared'] = [a.ball(x) for x in step['radii_squared']]
                step['established_center_metric'] = {k:a.ball(x) for k,x in step['established_center_metric'].items()}
            else:
                step['weights'] = {int(v):[a.ball(x) for x in w] for v,w in step['weights'].items()}
            self.steps.append(step)
        closing = set(plan['closing_constraint_ids'])
        self.checks = [(row['id'],row['vertices'],a.ball(row['squared']))
                       for row in plan['constraints'] if row['id'] in closing]
        self.geometry = interval_geometry_pruner(plan['faces'])

    def evaluate(self, interval, chart, signs, *, order=0, geometry=True, prune_metrics=True):
        t = Taylor.variable(interval,order) if order else interval
        den = 1+t*t
        c = chart['u_sign']*(1-t*t)/den
        s = chart['v_sign']*2*t/den
        points = dict(self.fixed)
        points[self.plan['circle']['vertex']] = tuple(m+x*c+y*s for m,x,y in zip(self.mid,self.u,self.v))
        used = 0
        for step in self.steps:
            if step['kind'] == 'affine':
                refs = step['references']
                for vertex,weights in step['weights'].items():
                    points[vertex] = tuple(sum((w*points[q][j] for w,q in zip(weights,refs)),arb(0)) for j in range(3))
                continue
            x,y,z = (points[q] for q in step['centers'])
            u,v = _sub(y,x),_sub(z,x)
            normal = _cross(u,v)
            known = step['established_center_metric']
            uu = known['uu'] if 'uu' in known else _dot(u,u)
            vv = known['vv'] if 'vv' in known else _dot(v,v)
            uv = (uu+vv-known['bc'])/2 if 'bc' in known else _dot(u,v)
            D = uu*vv-uv*uv
            ra,rb,rc = step['radii_squared']
            d1,d2 = (uu+ra-rb)/2,(vv+ra-rc)/2
            numerator = ra*D-d1*d1*vv+2*d1*d2*uv-d2*d2*uu
            if value(numerator)<0:
                return dict(status='excluded',reason='negative_sphere_Gram',vertex=step['vertex'])
            if not value(D)>0:
                return dict(status='unresolved',reason='center_Gram_not_separated',vertex=step['vertex'])
            alpha,beta = (d1*vv-d2*uv)/D,(d2*uu-d1*uv)/D
            rad = numerator/(D*D)
            if value(rad)<0:
                return dict(status='excluded',reason='negative_height',vertex=step['vertex'])
            if order:
                if not value(rad)>0:
                    raise NonsmoothInterval('Height touches zero')
                height = rad.sqrt() if isinstance(rad,Taylor) else rad.sqrt()
            else:
                height = rad.sqrt() if rad>0 else arb(0).union(rad.upper().sqrt())
            sign = signs[used]
            used += 1
            points[step['vertex']] = tuple(x[j]+alpha*u[j]+beta*v[j]+sign*height*normal[j] for j in range(3))
        residuals = []
        for cid,(u,v),length in self.checks:
            delta = _sub(points[u],points[v])
            residual = _dot(delta,delta)-length
            if prune_metrics and (value(residual)>0 or value(residual)<0):
                return dict(status='excluded',reason='closing_metric',constraint=cid)
            residuals.append(residual)
        balls = {v:tuple(value(x) for x in xyz) for v,xyz in points.items()}
        if geometry:
            certificate = self.geometry(balls)
            if certificate is not None:
                return dict(status='excluded',reason='strict_face_crossing',certificate=certificate)
        return dict(status='unresolved',reason='closing_root_or_unseparated_geometry',
                    residuals=residuals,points=balls)

    def certify_scalar_root(self, interval, chart, signs, *, order=2, endpoints=None):
        """A strict monotonicity bound and opposite endpoint signs prove one root.

        This currently requires exactly one unestablished original chord.
        Multiple closures need a separate exact common-root verification.
        All construction functions must be smooth throughout the closed box.
        """
        if len(self.checks) != 1:
            return None
        try:
            whole = self.evaluate(interval,chart,signs,order=order,geometry=False,prune_metrics=False)
            if 'residuals' not in whole:
                return None
            function = whole['residuals'][0]
            if not isinstance(function,Taylor) or function.jet[1].contains(0):
                return None
            lo,hi = endpoints if endpoints is not None else (interval.lower(),interval.upper())
            if not (lo.is_exact() and hi.is_exact() and lo<hi and interval.contains(lo) and interval.contains(hi)):
                raise ValueError('Root sign endpoints must be exact, ordered and contained')
            left = self.evaluate(lo,chart,signs,order=0,geometry=False,prune_metrics=False)
            right = self.evaluate(hi,chart,signs,order=0,geometry=False,prune_metrics=False)
            if 'residuals' not in left or 'residuals' not in right:
                return None
            fl,fr = left['residuals'][0],right['residuals'][0]
            if not ((fl<0 and fr>0) or (fl>0 and fr<0)):
                return None
            return dict(interval=interval,points=whole['points'],derivative=function.jet[1],
                        endpoint_values=[fl,fr],constraint=self.checks[0][0],
                        method='Strict monotonicity and opposite endpoint signs on a smooth construction branch')
        except NonsmoothInterval:
            return None

    def refine_scalar_root(self, interval, chart, signs, *, iterations=10, order=2):
        """Contract an already certified root with outward interval Newton.

        This does not discover roots or change their count. The mean-value
        theorem encloses the existing root in every returned intersection.
        """
        current = interval
        for _ in range(iterations):
            try:
                whole = self.evaluate(current,chart,signs,order=order,geometry=False,prune_metrics=False)
                residual = whole['residuals'][0]
                if not isinstance(residual,Taylor) or residual.jet[1].contains(0): break
                image = current.mid()-residual.point[0]/residual.jet[1]
                updated = current.intersection(image)
                if not updated.is_finite():
                    raise ArithmeticError('Certified root disappeared during outward contraction')
                current = updated
                if current.rad() < arb(2)**(-120): break
            except NonsmoothInterval:
                break
        result = self.evaluate(current,chart,signs,order=order,geometry=False,prune_metrics=False)
        return current,result['points']


def cover_plan(plan, *, seconds=300, max_depth=40, order=2, progress=None, keep_leaves=True,
               isolate_roots=False):
    """Return complete empty only when the entire closed cover is excluded."""
    started = time.monotonic()
    if not plan['covers_proper_metric_placements']:
        return dict(status='unresolved',complete=False,poses=[],reason='An exceptional center-rank stratum remains unproved',gram_guards=plan['gram_guards'])
    if plan['circle']['status'] != 'circle':
        return dict(status='unresolved',complete=False,poses=[],reason='Finite initial-circle degeneration requires finite recovery')
    evaluator = ConstructionEvaluator(plan)
    signs_list = list(product((-1,1),repeat=plan['lifts']))
    # Each sign/chart has its own cover; shared prefixes never erase another sign.
    queue = [(ci,signs,0,0) for ci in range(len(plan['circle']['charts'])) for signs in signs_list]
    leaves,pending,roots = [],[],[]
    counts = Counter()
    processed = 0
    last_progress = started
    while queue:
        if seconds and time.monotonic()-started >= seconds:
            break
        ci,signs,index,depth = queue.pop()
        interval = dyadic_cell(index,depth)
        chart = plan['circle']['charts'][ci]
        processed += 1
        try:
            result = evaluator.evaluate(interval,chart,signs,order=order)
        except NonsmoothInterval:
            result = evaluator.evaluate(interval,chart,signs,order=0)
        if result['status'] == 'excluded':
            counts[result['reason']] += 1
            if keep_leaves:
                leaves.append(dict(chart=ci,signs=list(signs),index=index,depth=depth,
                                   reason=result['reason']))
        else:
            root = evaluator.certify_scalar_root(interval,chart,signs,order=order,
                endpoints=dyadic_endpoints(index,depth)) if isolate_roots and depth>=12 else None
            if root is not None:
                from .implicit import _box_wire
                refined,points = evaluator.refine_scalar_root(interval,chart,signs,order=order)
                roots.append(dict(chart=ci,signs=list(signs),index=index,depth=depth,
                    isolating_box=_box_wire([interval]),refined_box=_box_wire([refined]),
                    derivative_box=_box_wire([root['derivative']]),endpoint_values=list(map(str,root['endpoint_values'])),
                    endpoint_source='Exact nominal dyadic endpoints; enclosing Arb balls may overlap',
                    constraint=root['constraint'],method=root['method']))
                counts['unique_scalar_root'] += 1
                if keep_leaves:
                    leaves.append(dict(chart=ci,signs=list(signs),index=index,depth=depth,
                                       reason='unique_scalar_root',root=len(roots)-1))
            elif depth >= max_depth:
                pending.append(dict(chart=ci,signs=list(signs),index=index,depth=depth,reason=result['reason']))
            else:
                queue.append((ci,signs,2*index+1,depth+1))
                queue.append((ci,signs,2*index,depth+1))
        if progress and time.monotonic()-last_progress>5:
            progress('dependent interval cover',dict(processed=processed,pending=len(queue)+len(pending),
                     exclusions=dict(counts),seconds=time.monotonic()-started))
            last_progress=time.monotonic()
    pending.extend(dict(chart=ci,signs=list(signs),index=index,depth=depth,reason='allowance_exhausted')
                   for ci,signs,index,depth in queue)
    complete = not pending
    return dict(status=('isolated_parameter_roots' if roots else 'empty') if complete else 'unresolved',
                complete=complete and not roots,complete_parameter_cover=complete,poses=[],
                method='Dependent one-circle construction with complete outward interval cover',
                proper_only=True,seconds=time.monotonic()-started,processed=processed,
                excluded_cells=sum(counts.values())-len(roots),exclusions=dict(counts),scalar_roots=roots,
                unresolved_cells=pending,excluded_cover=leaves,
                charts=plan['circle']['charts'],binary_signs=[list(s) for s in signs_list],
                reason=(None if not roots else 'Complete parameter cover; exact coordinate recovery remains') if complete else 'Parameter cells remain uncertified; no absence claim')


def solve_plan(plan, *, seconds=300, progress=None, **options):
    """A complete proper embedding bank from cover, root recovery and geometry."""
    from .dependent_recovery import RecoveryModel
    from .implicit import _box_read
    from srp_realizer._island_support.srp_exact.visibility import certify_embedding, compact
    previous = ctx.prec
    ctx.prec = 192
    started = time.monotonic()
    try:
        options.setdefault('isolate_roots',True)
        coverage = cover_plan(plan,seconds=seconds,progress=progress,**options)
        if coverage['status']=='empty' and coverage.get('complete'):
            return dict(coverage,face_indices=plan['face_indices'],proof=coverage,
                        recovered_metric_placements=0,proper_placements=0)
        if not coverage.get('complete_parameter_cover'):
            return dict(coverage,face_indices=plan['face_indices'])
        evaluator = ConstructionEvaluator(plan)
        try:
            recovery = RecoveryModel(plan)
        except Undecided as error:
            # Local model failure must not discard completed global coverage
            # or turn an isolated root into an excluded realization.
            return dict(status='unresolved',complete=False,poses=[],face_indices=plan['face_indices'],
                        complete_parameter_cover=True,isolated_roots=len(coverage['scalar_roots']),
                        reason=str(error),unresolved_roots=[dict(root=i,reason=str(error))
                            for i in range(len(coverage['scalar_roots']))],
                        proof=coverage,seconds=time.monotonic()-started)
        poses,excluded,unresolved = [],[],[]
        for ordinal,root in enumerate(coverage['scalar_roots']):
            if seconds and time.monotonic()-started>=seconds:
                unresolved.append(dict(root=ordinal,reason='Coordinate recovery allowance exhausted'))
                break
            interval = _box_read(root['refined_box'])[0]
            bounds = evaluator.evaluate(interval,plan['circle']['charts'][root['chart']],root['signs'],
                order=2,geometry=False,prune_metrics=False)
            if 'points' not in bounds:
                raise ArithmeticError('A certified scalar root lost its construction coordinates')
            answer = recovery.recover(bounds['points'],metadata=dict(dependent_scalar_root=root))
            if answer['status']!='certified':
                unresolved.append(dict(root=ordinal,reason=answer.get('reason'),recovery=answer))
                continue
            points = answer['points']
            geometry = certify_embedding(points,plan['faces'],range(len(plan['faces'])),arithmetic_for(points))
            if geometry['status']=='excluded':
                excluded.append(dict(root=ordinal,geometry=compact(geometry)))
            elif geometry['status']=='certified':
                poses.append(dict(id=f'dependent-{ordinal}',points=points,face_indices=plan['face_indices'],
                                  geometry=compact(geometry),metric_certificate=answer['proof']))
            else:
                unresolved.append(dict(root=ordinal,reason=geometry.get('reason'),geometry=compact(geometry)))
            if progress:
                progress('dependent root recovered',dict(root=ordinal+1,roots=len(coverage['scalar_roots']),
                    proper_placements=len(poses),embedding_exclusions=len(excluded),unresolved=len(unresolved)))
        if unresolved:
            return dict(status='unresolved',complete=False,poses=[],face_indices=plan['face_indices'],
                        complete_parameter_cover=True,isolated_roots=len(coverage['scalar_roots']),
                        reason='Not every isolated construction root has a certified embedding outcome',
                        unresolved_roots=unresolved,proof=coverage,seconds=time.monotonic()-started)
        return dict(status='finite' if poses else 'empty',complete=True,poses=poses,
                    face_indices=plan['face_indices'],method=coverage['method'],
                    isolated_roots=len(coverage['scalar_roots']),recovered_metric_placements=len(coverage['scalar_roots']),
                    proper_placements=len(poses),embedding_exclusions=excluded,
                    proof=coverage,seconds=time.monotonic()-started,
                    proper_only=True,coordinate_semantics='Exact selected roots with lazy coordinate expressions')
    finally:
        ctx.prec = previous


def solve(faces, fixed, *, face_indices=None, seconds=300, progress=None, **options):
    previous = ctx.prec
    ctx.prec = 192
    started = time.monotonic()
    try:
        compiled = compile_construction(faces,fixed,face_indices=face_indices,progress=progress)
        if compiled['status'] != 'compiled': return compiled
        plan = compiled['selected_plan']
        answer = solve_plan(plan,seconds=max(.001,seconds-(time.monotonic()-started)) if seconds else 0,
                            progress=progress,**options)
        answer['face_indices'] = plan['face_indices']
        answer['construction_plan'] = plan
        return answer
    finally:
        ctx.prec = previous
