"""Exact-coplanarity contact exclusions after outward interval broad phases.

Only two necessary proper-embedding conditions are used: a vertex label outside
an input face cannot be in that face's relative interior, and disjoint surface
edges cannot cross in both relative interiors. No convexity of the body, strict
kernel or minimum vertex separation is assumed. Tangency, coplanar overlap of
parallel edges, shared endpoints and uncertain inequalities remain inconclusive.
"""
from itertools import combinations
from time import monotonic
from flint import ctx
import runtime
import interval_pruning as ip


def _sub(a,b): return tuple(x-y for x,y in zip(a,b))
def _cross(a,b): return tuple(a[(i+1)%3]*b[(i+2)%3]-a[(i+2)%3]*b[(i+1)%3] for i in range(3))
def _dot(a,b): return sum((x*y for x,y in zip(a,b)),runtime.A())


def exclude_coplanar_contact(faces,points,precision=128,seconds=.2):
    """Prove one illegal contact or return inconclusive; never accept a body.

    points are exact qqbar coordinates. Prescribed regular faces are convex in
    their given cyclic order. Native exact operations cannot be interrupted by
    this cooperative deadline; the normal-command watchdog must bound them.
    """
    began=monotonic()
    if precision<32 or seconds<=0: raise ValueError('Positive precision/work allowance required')
    tested=0;exact_tests=0
    def finish(excluded,reason,**details):
        return dict(excluded=excluded,reason=reason,tested=tested,exact_tests=exact_tests,
                    precision=precision,seconds=monotonic()-began,**details)
    with ctx.workprec(precision):
        boxes=ip.boxes(points)
        for fi,face in enumerate(faces):
            if not set(face)<=points.keys(): continue
            a,b,c=(boxes[v] for v in face[:3]);normal=ip.cross(ip.sub(b,a),ip.sub(c,a))
            if not ip.norm(normal)>0: continue
            exact_normal=None
            for v in sorted(points.keys()-set(face)):
                if monotonic()-began>=seconds:
                    return finish(False,'Contact pruning allowance exhausted')
                tested+=1
                residual=ip.dot(normal,ip.sub(boxes[v],a))
                if not residual.contains(0): continue
                margins=[ip.dot(ip.cross(ip.sub(boxes[y],boxes[x]),ip.sub(boxes[v],boxes[x])),normal)
                         for x,y in zip(face,face[1:]+face[:1])]
                if not all(margin>0 for margin in margins): continue
                exact_tests+=1
                if exact_normal is None:
                    pa,pb,pc=(points[k] for k in face[:3])
                    exact_normal=_cross(_sub(pb,pa),_sub(pc,pa))
                exact_residual=_dot(exact_normal,_sub(points[v],points[face[0]]))
                if not exact_residual:
                    return finish(True,'Vertex lies in relative interior of a nonincident face',
                                  vertex=v,face=fi,plane_residual_exact=exact_residual.text(),
                                  interior_margins=list(map(str,margins)))
        edges={}
        for fi,face in enumerate(faces):
            for u,v in zip(face,face[1:]+face[:1]):
                if u in points and v in points:
                    edges.setdefault(tuple(sorted((u,v))),set()).add(fi)
        for (one,first_faces),(two,second_faces) in combinations(sorted(edges.items()),2):
            if monotonic()-began>=seconds:
                return finish(False,'Contact pruning allowance exhausted')
            if set(one)&set(two) or first_faces&second_faces: continue
            tested+=1
            a,b=map(boxes.__getitem__,one);c,d=map(boxes.__getitem__,two)
            u,w,delta=ip.sub(b,a),ip.sub(d,c),ip.sub(c,a)
            normal=ip.cross(u,w);den=ip.norm(normal)
            if not den>0: continue
            plane=ip.dot(normal,delta)
            if not plane.contains(0): continue
            t=ip.dot(ip.cross(delta,w),normal)/den
            s=ip.dot(ip.cross(delta,u),normal)/den
            if not (t>0 and t<1 and s>0 and s<1): continue
            exact_tests+=1
            pa,pb=map(points.__getitem__,one);pc,pd=map(points.__getitem__,two)
            exact_residual=_dot(_cross(_sub(pb,pa),_sub(pd,pc)),_sub(pc,pa))
            if not exact_residual:
                return finish(True,'Disjoint surface edges cross in both relative interiors',
                              edges=[list(one),list(two)],edge_faces=[sorted(first_faces),sorted(second_faces)],
                              parameters=[str(t),str(s)],coplanarity_exact=exact_residual.text(),
                              direction_cross_norm=str(den))
    return finish(False,'No forbidden coplanar contact certified; original domain retained')
