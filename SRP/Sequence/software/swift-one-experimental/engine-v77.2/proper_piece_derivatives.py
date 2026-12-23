"""Centered two-parameter enclosures of smooth proper-piece constructions.

Every Jet describes an explicit expression on the WHOLE parameter rectangle.
Original-distance clipping and radius propagation are never differentiated.
Unproved denominator/height signs retain the existing finite interval branch.
This module proves necessary exclusions only; it never accepts a realization.
"""
from itertools import combinations
from pathlib import Path
import sys
import numpy as np

from flint import arb, ctx
import interval_pruning as ip
from radius_box_propagation import RadiusBoxes, InconsistentBalls
from construction_metric_identities import MetricIdentities
from proper_piece_interval import Empty

from proper_piece_jet import Jet, DomainUnknown, DomainEmpty


def add(a,b): return tuple(x+y for x,y in zip(a,b))
def sub(a,b): return tuple(x-y for x,y in zip(a,b))
def scale(a,b): return tuple(x*b for x in a)
def dot(a,b): return sum((x*y for x,y in zip(a,b)),Jet.constant(0))
def norm(a): return sum((x**2 for x in a),Jet.constant(0))
def cross(a,b): return tuple(a[(i+1)%3]*b[(i+2)%3]-a[(i+2)%3]*b[(i+1)%3] for i in range(3))
def constants(point): return tuple(Jet.constant(value)for value in point)


def polynomial(coefficients,t):
    out=Jet.constant(0)
    for coefficient in reversed(coefficients):out=out*t+coefficient
    return out


def rational(function,t):
    return polynomial(function.p,t)/polynomial(function.q,t)


class AnalyticPiece:
    def __init__(self,model,*,hessian=False,use_metric_identities=True):
        self.model=model
        self.hessian=hessian
        self.metric_identities=MetricIdentities(model)
        self.use_metric_identities=use_metric_identities
        self._cache_key=None
        self._cache_value=None

    def _panel(self,points,step):
        face=self.model.faces[step['face']];anchors=step['anchors']
        coefficients=ip._affine_coefficients(len(face),tuple(face.index(v)for v in anchors),self.model.precision)
        a,b,c=(points[v]for v in anchors)
        out=dict(points)
        for v,(x,y)in zip(face,coefficients):
            if v not in out:out[v]=add(a,add(scale(sub(b,a),x),scale(sub(c,a),y)))
        return out

    def _star(self,points,step,stage):
        v=step['center'];a,b=step['sum_anchors']
        axis=sub(add(points[a],points[b]),scale(points[v],2))
        denominator=2+2*dot(sub(points[a],points[v]),sub(points[b],points[v]))
        if self.use_metric_identities and self.metric_identities.proper_star_identity(stage):
            constants=self.model.star_constants[step['star_index']]
            restriction=constants['lower'].union(arb(4))
            try:value,_=RadiusBoxes.intersection(denominator.v,restriction)
            except InconsistentBalls:raise DomainUnknown('global star identity bounds inconsistent')
            # This is a range bound for this same function everywhere on the
            # rectangle. Its derivatives are retained, never clipped.
            denominator=Jet(value,denominator.d,c=denominator.c,space=denominator.space,
                            h=denominator.h,cd=denominator.cd)
        if not denominator.v>0:raise DomainUnknown('proper-star denominator not positive on rectangle')
        constant=self.model.star_constants[step['star_index']]['numerator']
        point=add(sub(scale(points[v],2),points[step['other']]),scale(axis,constant/denominator))
        return points|{step['vertex']:point}

    def _sphere(self,points,step,stage):
        """One smooth formula, with both square-root signs retained."""
        target=step['vertex']
        if step.get('frame')=='unit_center_pair':
            center=points[step['center']]
            a,b=(points[v]for v in step['other_anchors'])
            u,w=sub(a,center),sub(b,center)
            denominator=2+2*dot(u,w)
            if not denominator.v>0:raise DomainUnknown('unit-sphere denominator not positive on rectangle')
            foot=add(center,scale(add(u,w),1/denominator))
            normal=cross(u,w)
            # Rewrite only when prior CONSTRUCTIONS impose both unit-ray
            # identities on the entire analytic parameter domain. Merely
            # prescribed unit lengths would not justify this derivative rule.
            if self.use_metric_identities and self.metric_identities.unit_center_identity(stage):
                gram=denominator-denominator**2/4
                if not gram.v>0:gram=norm(normal)
            else:gram=norm(normal)
            if not gram.v>0:raise DomainUnknown('sphere rank not proved on rectangle')
            height=(denominator-1)/denominator
            if height.v<0:raise DomainEmpty('negative unit-sphere squared height')
            offset=scale(normal,(height/gram).sqrt())
        else:
            a,b,c=(points[v]for v in step['anchors'])
            ra,rb,rc=(self.model.req[tuple(sorted((target,v)))][0]for v in step['anchors'])
            u,w=sub(b,a),sub(c,a)
            normal=cross(u,w);gram=norm(normal)
            if not gram.v>0:raise DomainUnknown('sphere rank not proved on rectangle')
            uu,uw,ww=norm(u),dot(u,w),norm(w)
            h,k=(ra-rb+uu)/2,(ra-rc+ww)/2
            offset=add(scale(u,(ww*h-uw*k)/gram),scale(w,(uu*k-uw*h)/gram))
            foot=add(a,offset);height=ra-norm(offset)
            if height.v<0:raise DomainEmpty('negative sphere squared height')
            offset=scale(normal,(height/gram).sqrt())
        return [(points|{target:sub(foot,offset)},-1),(points|{target:add(foot,offset)},1)]

    def _multisphere(self,points,step,pivot=None):
        """Division-free necessary closures, with reconstruction only at rank3."""
        target=step['vertex'];origin=step['linear_origin']
        anchors=[v for v in step['anchors']if v!=origin]
        r0=self.model.req[tuple(sorted((target,origin)))][0]
        rays=[sub(points[v],points[origin])for v in anchors]
        rows=[scale(ray,2)for ray in rays]
        rhs=[norm(ray)+r0-self.model.req[tuple(sorted((target,v)))][0]for v,ray in zip(anchors,rays)]
        choices=[]
        for ids in combinations(range(len(rows)),3):
            if pivot is not None and tuple(pivot)!=ids:continue
            a,b,c=(rows[i]for i in ids)
            determinant=dot(a,cross(b,c))
            score=abs(float(determinant.v.mid()))if determinant.v.is_finite()else 0
            choices.append((score,ids,determinant))
        if not choices:raise DomainUnknown('no multisphere pivot candidate')
        # A fixed numerical ranking selects a polynomial identity; no rank
        # assumption is required to use the two necessary closure equations.
        _,ids,determinant=max(choices,key=lambda item:((item[2].v>0 or item[2].v<0),item[0]))
        a,b,c=(rows[i]for i in ids);h,k,l=(rhs[i]for i in ids)
        numerator=add(add(scale(cross(b,c),h),scale(cross(c,a),k)),scale(cross(a,b),l))
        closure=[(('multisphere_radius',target,tuple(ids)),norm(numerator)-r0*determinant**2)]
        closure.extend((('multisphere_difference',target,i,tuple(ids)),dot(row,numerator)-value*determinant)
                       for i,(row,value)in enumerate(zip(rows,rhs))if i not in ids)
        covered={tuple(sorted((target,v)))for v in step['anchors']}
        if not(determinant.v>0 or determinant.v<0):return None,ids,closure,covered
        result=points|{target:add(points[origin],scale(numerator,1/determinant))}
        return result,ids,closure,covered

    def _residuals(self,points,covered=()):
        out=[]
        for (a,b),radii in self.model.req.items():
            if (a,b)not in getattr(self.model,'extra_required_pairs',()) and ((a,b)in covered or(self.use_metric_identities and self.metric_identities.original_pair_imposed((a,b)))):continue
            if a not in points or b not in points:continue
            value=norm(sub(points[a],points[b]))
            for i,radius in enumerate(radii):out.append(((a,b,i),value-radius))
        return out

    @staticmethod
    def parameter_krawczyk(rows,bounds):
        """A 2 by m fixed left preconditioner; every residual zero is retained.

        Jet.c is the value of this SAME expression at the shared midpoint,
        including its fixed multisphere pivot. It is not the midpoint of the
        interval value. The floating pseudoinverse merely chooses exact dyadic
        coefficients; all subsequent arithmetic and decisions are outward.
        """
        if not rows:return dict(excluded=False,reason='no residuals')
        try:
            numeric=np.asarray([[float(v.mid())for v in row.d]for _,row in rows])
            if not np.isfinite(numeric).all():return dict(excluded=False,reason='nonfinite midpoint derivative')
            inverse=np.linalg.pinv(numeric)
        except(np.linalg.LinAlgError,OverflowError,ValueError):
            return dict(excluded=False,reason='no numeric preconditioner')
        if not np.isfinite(inverse).all():return dict(excluded=False,reason='nonfinite numeric preconditioner')
        center=[]
        for _,row in rows:
            value=row.c if row.space is not None else row.v
            if value is None or not value.is_finite():return dict(excluded=False,reason='midpoint expression unavailable')
            center.append(value)
        space=Jet.context([bounds[:2],bounds[2:]])
        variables=[space.variable(i)for i in range(2)]
        C=[[arb(float(v))for v in row]for row in inverse]
        E=[[arb(i==j)-sum((C[i][k]*rows[k][1].d[j]for k in range(len(rows))),arb(0))for j in range(2)]for i in range(2)]
        image=[];contracted=[]
        for i in range(2):
            value=variables[i].c-sum((C[i][k]*center[k]for k in range(len(rows))),arb(0))+sum((E[i][j]*space.offsets[j]for j in range(2)),arb(0))
            if not value.is_finite():return dict(excluded=False,reason='nonfinite parameter image')
            image.append(value)
            try:restricted,_=RadiusBoxes.intersection(variables[i].v,value)
            except InconsistentBalls:return dict(excluded=True,reason='2D parameter Krawczyk disjoint',axis=i)
            contracted.append(restricted)
        return dict(excluded=False,parameter_box=contracted,image=image,
                    error_norm=max(float(sum((v.abs_upper()for v in row),arb(0)).upper())for row in E))

    @staticmethod
    def _allowed(allowed_paths):
        if allowed_paths is None:return None
        out=[]
        for path in allowed_paths:
            path=path.get('signs',path)
            if isinstance(path,list):path={row['stage']:row['sign']for row in path}
            out.append(dict(path))
        return out

    def analyze(self,charts,bounds,*,max_branches=256,pivots=None,allowed_paths=None):
        """Optionally retain only prefixes already covered by natural survivors.

        Pass ALL natural surviving paths for a cell. Incomplete paths impose
        only their known sign prefix, so every unknown continuation remains.
        None or one empty prefix evaluates every sign path.
        """
        pivots={}if pivots is None else pivots
        allowed=self._allowed(allowed_paths)
        mask=None if allowed is None else tuple(sorted((tuple(sorted(path.items()))for path in allowed),key=repr))
        key=(tuple(charts),tuple(bounds),max_branches,tuple(sorted((stage,tuple(ids))for stage,ids in pivots.items())),mask)
        if key==self._cache_key:return self._cache_value
        with ctx.workprec(self.model.precision):
            result=self._analyze(charts,bounds,max_branches,pivots,allowed)
        self._cache_key=key;self._cache_value=result
        return result

    def _analyze(self,charts,bounds,max_branches,forced_pivots,allowed):
        space=Jet.context([bounds[:2],bounds[2:]],hessian=self.hessian)
        t=[space.variable(i)for i in range(2)]
        points={v:constants(point)for v,point in self.model.seed.items()}
        paths=[];processed=0
        def save(p,signs,status,reason,stage,pivots,closures=(),covered=()):
            rows=list(closures)
            try:rows+=self._residuals(p,covered)
            except(DomainUnknown,DomainEmpty,ArithmeticError,ZeroDivisionError):pass
            violated=next((labels for labels,value in rows if not value.v.contains(0)),None)
            if violated is not None:status='excluded';reason='mean-value original chord '+str(violated)
            krawczyk=None
            if status=='smooth'or(status=='unknown'and closures):
                krawczyk=self.parameter_krawczyk(rows,bounds)
                if krawczyk['excluded']:status='excluded';reason=krawczyk['reason']
            paths.append(dict(points_jet=p,signs=signs,status=status,reason=reason,stage=stage,residuals=rows,pivots=pivots,krawczyk=krawczyk,
                              division_free_closures=len(closures)))
        try:
            for i,frame in enumerate(self.model.frames):
                denominator=1+t[i]**2
                co=charts[i]*(1-t[i]**2)/denominator;si=charts[i]*2*t[i]/denominator
                point=add(constants(frame['center']),scale(add(scale(constants(frame['radial']),co),scale(constants(frame['normal']),si)),frame['radius']))
                points[frame['target']]=point
        except(DomainUnknown,DomainEmpty,ArithmeticError,ZeroDivisionError)as exc:
            save(points,{},'unknown',str(exc),-1,{})
            return dict(paths=paths,processed=0)
        queue=[(0,points,{},{},[],set())]
        while queue:
            stage,points,signs,pivots,closures,covered=queue.pop()
            if processed>=max_branches:
                save(points,signs,'unknown','analytic branch budget',stage,pivots,closures,covered);continue
            processed+=1
            if stage==len(self.model.steps):
                save(points,signs,'smooth','complete smooth construction',stage,pivots,closures,covered);continue
            step=self.model.steps[stage]
            try:
                if step['kind']=='panel':children=[(self._panel(points,step),None)]
                elif step['kind']=='proper_star':children=[(self._star(points,step,stage),None)]
                elif step['kind']=='sphere':children=self._sphere(points,step,stage)
                elif step['kind']=='multisphere':
                    child,pivot,extra,imposed=self._multisphere(points,step,forced_pivots.get(stage))
                    pivots=pivots|{stage:pivot};closures=closures+extra;covered=covered|imposed
                    if child is None:
                        save(points,signs|{stage:'linear'},'unknown','multisphere rank unresolved; polynomial closure retained',stage,pivots,closures,covered)
                        continue
                    children=[(child,'linear')]
                else:raise DomainUnknown('unsupported analytic action '+str(step['kind']))
                for child,sign in children:
                    path=signs|{stage:sign}if sign is not None else signs
                    if allowed is not None and not any(self._compatible(path,wanted)for wanted in allowed):continue
                    # This replacement is an algebraic rewrite of an explicit
                    # univariate expression, not a feasible-locus range clip.
                    for axis,chart,block in self.model.univariate.get(stage,()):
                        if chart!=charts[axis]:continue
                        replacements={v:tuple(rational(f,t[axis])for f in functions)for v,functions in block.coordinates.items()if v in child}
                        child=child|replacements
                    queue.append((stage+1,child,path,pivots,closures,covered))
            except DomainEmpty as exc:save(points,signs,'excluded',str(exc),stage,pivots,closures,covered)
            except(DomainUnknown,ArithmeticError,ZeroDivisionError)as exc:save(points,signs,'unknown',str(exc),stage,pivots,closures,covered)
        return dict(paths=paths,processed=processed)

    @staticmethod
    def _compatible(path,signs):
        for stage,sign in path.items():
            wanted=signs.get(stage)
            # Linear reconstruction covers every solution of every sphere
            # sign. A natural 'both' enclosure likewise imposes no sign.
            if sign=='linear' or wanted in(None,'both','linear'):continue
            if sign!=wanted:return False
        return True

    def contract(self,charts,bounds,branch,*,max_branches=256,allowed_paths=None):
        """Intersect one natural branch with all compatible analytic covers."""
        with ctx.workprec(self.model.precision):
            result=self.analyze(charts,bounds,max_branches=max_branches,allowed_paths=allowed_paths)
            signs={row['stage']:row['sign']for row in branch.get('signs',[])}
            paths=[p for p in result['paths']if self._compatible(p['signs'],signs)]
            surviving=[p for p in paths if p['status']!='excluded']
            if not paths:
                return dict(excluded=False,points_arb=dict(branch['points_arb']),reason='no matching analytic path',smooth_paths=0,unknown_paths=1,parameter_cover_complete=False)
            if not surviving:
                return dict(excluded=True,reason='all compatible mean-value paths excluded',analytic_paths=len(paths))
            common=set.intersection(*(set(p['points_jet'])for p in surviving))
            out=dict(branch['points_arb']);updates=0
            try:
                for vertex in sorted(common&out.keys()):
                    coordinate=[]
                    for axis in range(3):
                        enclosure=surviving[0]['points_jet'][vertex][axis].v
                        for path in surviving[1:]:enclosure=enclosure.union(path['points_jet'][vertex][axis].v)
                        value,changed=RadiusBoxes.intersection(out[vertex][axis],enclosure)
                        coordinate.append(value);updates+=int(changed)
                    out[vertex]=tuple(coordinate)
                out,radius_updates=self.model.radius_boxes.contract(out,common)
                # Reuse the natural equations with their tightened anchors.
                # These monotone feasible-coordinate bounds do not alter Jets
                # or their derivatives, nor any parameter coverage statement.
                out,replayed_actions=self.model.repropagate_linear_tail(out)
            except InconsistentBalls:
                return dict(excluded=True,reason='natural and mean-value coordinate boxes disjoint')
            except Empty as exc:
                return dict(excluded=True,reason='natural reconstruction after contraction: '+str(exc))
            original=[arb(bounds[2*i]).union(arb(bounds[2*i+1]))for i in range(2)]
            parameter_boxes=[dict(signs=p['signs'],box=p['krawczyk']['parameter_box']if p['krawczyk']and 'parameter_box'in p['krawczyk']else original,
                                  contracted=bool(p['krawczyk']and 'parameter_box'in p['krawczyk']))for p in surviving]
            parameter_hull=list(parameter_boxes[0]['box'])
            for row in parameter_boxes[1:]:parameter_hull=[x.union(y)for x,y in zip(parameter_hull,row['box'])]
            return dict(excluded=False,points_arb=out,coordinate_updates=updates,radius_updates=radius_updates,
                replayed_natural_actions=replayed_actions,
                smooth_paths=sum(p['status']=='smooth'for p in surviving),unknown_paths=sum(p['status']=='unknown'for p in surviving),
                analytic_paths=len(paths),parameter_boxes=parameter_boxes,parameter_cover_complete=True,parameter_hull=parameter_hull,
                reasons=sorted({p['reason']for p in surviving}))
