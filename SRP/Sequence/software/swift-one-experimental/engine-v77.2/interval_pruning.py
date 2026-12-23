"""Outward interval exclusions before expensive exact finite reconstruction.

This module proves absence only. Every finite sign is retained, and uncertain
Gram determinants, unknown operations and surviving leaves are inconclusive.
It never accepts a realization or changes the exact search domain on a miss.
"""
from functools import lru_cache
from itertools import combinations
from time import monotonic

from flint import arb, ctx
import runtime
from one_parameter.geometry import enclosure


def add(a,b): return tuple(x+y for x,y in zip(a,b))
def sub(a,b): return tuple(x-y for x,y in zip(a,b))
def scale(a,t): return tuple(x*t for x in a)
def dot(a,b): return sum((x*y for x,y in zip(a,b)),arb(0))
def cross(a,b): return tuple(a[(i+1)%3]*b[(i+2)%3]-a[(i+2)%3]*b[(i+1)%3] for i in range(3))
def norm(a): return dot(a,a)


@lru_cache(maxsize=512)
def _requirements(face_key,precision):
    with ctx.workprec(precision):
        out={}
        for f in face_key:
            n=len(f)
            for i,j in combinations(range(n),2):
                # Chord length of a unit regular polygon, squared. Evaluated
                # with directed Arb bounds, including transcendental rounding.
                r=(arb(j-i)/n).sin_pi()**2/(arb(1)/n).sin_pi()**2
                out.setdefault(tuple(sorted((f[i],f[j]))),[]).append(r)
        return out


def boxes(points):
    """Outward qqbar -> Arb via FLINT's qqbar_get_arb, without float bounds."""
    cache={}
    def bound(x):
        key=x.text()
        if key not in cache: cache[key]=enclosure(x)
        return cache[key]
    return {v:tuple(map(bound,q)) for v,q in points.items()}


def _bad_chord(points,req):
    for (a,b),radii in req.items():
        if a not in points or b not in points: continue
        d=norm(sub(points[a],points[b]))
        for r in radii:
            residual=d-r
            if not residual.contains(0):
                return dict(reason='prescribed chord excludes zero',labels=[a,b],residual=str(residual))
    return None


def _merge(points,placed):
    for v,q in placed.items():
        if v in points and any(not x.overlaps(y) for x,y in zip(points[v],q)):
            return None,dict(reason='two required placements are disjoint',vertex=v)
    result=dict(points)
    # Existing coordinates have already enclosed every exact realization of
    # this branch. Keeping them avoids widening from alternative expressions.
    for v,q in placed.items():
        if v not in result: result[v]=q
    return result,None


@lru_cache(maxsize=512)
def _affine_coefficients(n,indices,precision):
    with ctx.workprec(precision):
        local=runtime.panel(n)
        a,b,c=indices
        ax,ay=local[a]
        bx,by=local[b][0]-ax,local[b][1]-ay
        cx,cy=local[c][0]-ax,local[c][1]-ay
        den=bx*cy-by*cx
        if not den: raise ValueError('Invalid regular-panel affine anchors')
        return tuple((enclosure(((x-ax)*cy-(y-ay)*cx)/den),
                      enclosure((bx*(y-ay)-by*(x-ax))/den)) for x,y in local)


@lru_cache(maxsize=128)
def _panel(n,precision):
    with ctx.workprec(precision):
        return tuple((enclosure(x),enclosure(y)) for x,y in runtime.panel(n))


def _children(faces,points,step,req,precision):
    kind=step['kind']
    if kind=='sphere':
        v=step['vertex'];anchors=step['anchors']
        if v in points or any(a not in points for a in anchors):
            raise ValueError('Invalid sphere construction labels')
        for ids in combinations(anchors,3):
            a,b,c=(points[i] for i in ids)
            ra,rb,rc=(req[tuple(sorted((v,i)))][0] for i in ids)
            u,w=sub(b,a),sub(c,a)
            normal=cross(u,w);gram=norm(normal)
            if not gram>0: continue
            uu,uw,ww=norm(u),dot(u,w),norm(w)
            h=(ra-rb+uu)/2;k=(ra-rc+ww)/2
            offset=add(scale(u,(ww*h-uw*k)/gram),scale(w,(uu*k-uw*h)/gram))
            foot=add(a,offset)
            height=ra-norm(offset)
            if height<0:
                return [],dict(reason='negative squared sphere height',vertex=v,anchors=list(ids),height=str(height),gram=str(gram))
            # max(height,0) encloses every feasible nonnegative height even if
            # its current interval straddles zero. Both square-root signs stay.
            off=scale(normal,(height.max(arb(0))/gram).sqrt())
            return [{v:sub(foot,off)},{v:add(foot,off)}],dict(reason='both sphere signs enclosed',vertex=v,anchors=list(ids),gram=str(gram),height=str(height))
        return None,dict(reason='uncertain or singular sphere Gram',vertex=v)
    if kind=='panel':
        f=faces[step['face']];anchors=step['anchors']
        if len(set(anchors))!=3 or any(v not in points or v not in f for v in anchors):
            raise ValueError('Invalid panel anchors')
        coeffs=_affine_coefficients(len(f),tuple(f.index(v) for v in anchors),precision)
        a,b,c=(points[v] for v in anchors)
        return [{v:add(a,add(scale(sub(b,a),x),scale(sub(c,a),y)))
                 for v,(x,y) in zip(f,coeffs)}],dict(reason='affine panel enclosed',face=step['face'])
    if kind=='hinge':
        parent,child=faces[step['parent']],faces[step['child']]
        a,b=step['edge']
        if parent[(parent.index(a)+1)%len(parent)]!=b: a,b=b,a
        if parent[(parent.index(a)+1)%len(parent)]!=b or child[(child.index(b)+1)%len(child)]!=a:
            raise ValueError('Unoriented hinge')
        v=step['vertex'];incident=[i for i,f in enumerate(faces) if v in f]
        if v not in (a,b) or len(incident)!=3 or not {step['parent'],step['child']}<=set(incident):
            raise ValueError('Hinge is not justified by a trivalent endpoint')
        other,=set(incident)-{step['parent'],step['child']}
        m,n,k=len(parent),len(child),len(faces[other])
        cm,cn,ck=(-((arb(2)/size).cos_pi()) for size in (m,n,k))
        sm,sn=(arb(2)/m).sin_pi(),(arb(2)/n).sin_pi()
        denominator=sm*sn
        if not denominator>0: return None,dict(reason='uncertain hinge angle denominator')
        d=(ck-cm*cn)/denominator;height=1-d*d
        if height<0: return [],dict(reason='negative trivalent hinge height',height=str(height))
        h=height.max(arb(0)).sqrt()
        edge=sub(points[b],points[a]);back=sub(points[parent[parent.index(a)-1]],points[a])
        q=scale(sub(back,scale(edge,cm)),1/sm);normal=cross(edge,q)
        i=child.index(b);ordered=child[i:]+child[:i];out=[]
        for sign in (-1,1):
            trans=add(scale(q,d),scale(normal,h*sign))
            out.append({v:add(points[b],add(scale(edge,-x),scale(trans,y)))
                        for v,(x,y) in zip(ordered,_panel(n,precision))})
        return out,dict(reason='both trivalent hinge signs enclosed')
    return None,dict(reason='unsupported interval construction',kind=kind)


def exclude_tail(faces,points,steps,start=0,max_nodes=256,precision=128,seconds=1.0,geometry=False):
    """Prove all descendants impossible, or leave the exact branch unchanged.

    points are exact qqbar coordinates. steps may be a partial schedule: any
    survivor at its end makes the result inconclusive. Work limits do likewise.
    Optional geometry checks reuse strict crossings at partial placements and
    the existing closed-kernel rule at complete placements. They prove absence
    only; metric components must leave this option disabled. No completeness
    of the plan is assumed.
    """
    began=monotonic()
    if precision<32 or max_nodes<1 or seconds<=0:
        raise ValueError('Positive precision/work limits required')
    if not 0<=start<=len(steps): raise ValueError('Invalid construction cursor')
    deadline=began+seconds
    if geometry:
        from geometry_pruning import exclude_transverse_crossing_boxes
        import precompile_kernel
        oriented=precompile_kernel.orient(faces)
        vertices=set().union(*map(set,faces))
    with ctx.workprec(precision):
        req=_requirements(tuple(map(tuple,faces)),precision)
        stack=[(start,boxes(points),[])];proof=[];nodes=0;unresolved=[];survivors=0
        while stack and nodes<max_nodes and monotonic()<deadline:
            stage,p,path=stack.pop();nodes+=1
            bad=_bad_chord(p,req)
            if bad is not None:
                proof.append(dict(stage=stage,path=path,**bad));continue
            if geometry:
                crossing=exclude_transverse_crossing_boxes(faces,p,precision=precision,
                    seconds=seconds,deadline=deadline)
                if crossing['excluded']:
                    proof.append(dict(stage=stage,path=path,reason='partial surface crossing',
                                      edge=crossing['edge'],face=crossing['face']));continue
                if monotonic()>=deadline:
                    unresolved.append(dict(stage=stage,path=path,reason='Interval geometry allowance exhausted'));break
                if vertices<=p.keys():
                    try:kernel=precompile_kernel.check(p,oriented,deadline)
                    except TimeoutError:
                        unresolved.append(dict(stage=stage,path=path,reason='Interval kernel allowance exhausted'));break
                    if kernel is not None:
                        proof.append(dict(stage=stage,path=path,reason=kernel['reason']));continue
            if stage==len(steps):
                survivors+=1
                # One possible descendant is enough to require exact work.
                break
            children,why=_children(faces,p,steps[stage],req,precision)
            if children is None:
                unresolved.append(dict(stage=stage,path=path,**why));break
            if not children:
                proof.append(dict(stage=stage,path=path,**why));continue
            for sign,placed in reversed(list(enumerate(children))):
                q,bad=_merge(p,placed)
                if bad is not None:
                    proof.append(dict(stage=stage,path=path+[sign],**bad));continue
                stack.append((stage+1,q,path+[sign]))
        excluded=not stack and not survivors and not unresolved
        return dict(excluded=excluded,nodes=nodes,precision=precision,
                    remaining=len(stack),survivors=survivors,unresolved=unresolved,
                    proof=proof,seconds=monotonic()-began,
                    reason='Every interval branch excluded' if excluded else 'Inconclusive; exact domain retained')


def exclude_step(faces,points,step,precision=128):
    return exclude_tail(faces,points,[step],precision=precision,max_nodes=8,seconds=1.0)
