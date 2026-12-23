"""Cheap rigorous absence test for a surface edge piercing a face interior.

Hypotheses: input faces are prescribed convex regular polygons with their cyclic
labels, and supplied exact coordinates contain any candidate under test. Full
face validity is checked by the exact engine. A strict transverse crossing rules
out proper embedding, including bodies with nonempty boundary-only kernels.
Coplanar contact, tangency and uncertain inequalities are left to the classifier.
"""
from time import monotonic
from flint import ctx
import interval_pruning as ip


def exclude_transverse_crossing(faces,points,precision=128,seconds=.2):
    """Return an exclusion witness or an inconclusive result; never acceptance.

    Incomplete placements are permitted. Only edges with both ends known and
    faces with all corners known participate. Thus the same rule can be used
    during reconstruction as well as before complete-body admissibility.
    """
    start=monotonic()
    if precision<32 or seconds<=0: raise ValueError('Positive precision/work allowance required')
    with ctx.workprec(precision):
        boxes=ip.boxes(points)
        answer=exclude_transverse_crossing_boxes(faces,boxes,precision=precision,
            seconds=seconds,deadline=start+seconds)
    answer['seconds']=monotonic()-start
    return answer


def exclude_transverse_crossing_boxes(faces,boxes,precision=128,seconds=.2,*,deadline=None):
    """Apply the same strict test to coordinates already enclosed outward.

    The caller owns the enclosure and its construction coverage. A shared
    absolute deadline keeps successive lookahead nodes within one allowance.
    No endpoint or side interval containing zero can certify a crossing.
    """
    start=monotonic()
    if precision<32 or seconds<=0: raise ValueError('Positive precision/work allowance required')
    deadline=start+seconds if deadline is None else min(deadline,start+seconds)
    tested=0
    def exhausted():
        return dict(excluded=False,reason='Interval geometry allowance exhausted',
                    tested=tested,seconds=monotonic()-start)
    if monotonic()>=deadline:return exhausted()
    with ctx.workprec(precision):
        edge_faces={}
        for i,f in enumerate(faces):
            if monotonic()>=deadline:return exhausted()
            for u,v in zip(f,f[1:]+f[:1]):
                if u in boxes and v in boxes:
                    edge_faces.setdefault(tuple(sorted((u,v))),[]).append(i)
        for j,g in enumerate(faces):
            if monotonic()>=deadline:return exhausted()
            if not set(g)<=boxes.keys(): continue
            a,b,c=(boxes[v] for v in g[:3])
            normal=ip.cross(ip.sub(b,a),ip.sub(c,a))
            for (u,v),incident in edge_faces.items():
                if monotonic()>=deadline:return exhausted()
                if j in incident: continue
                tested+=1
                pu,pv=boxes[u],boxes[v]
                du=ip.dot(normal,ip.sub(pu,a));dv=ip.dot(normal,ip.sub(pv,a))
                if not ((du>0 and dv<0) or (du<0 and dv>0)): continue
                t=du/(du-dv)
                point=ip.add(pu,ip.scale(ip.sub(pv,pu),t))
                margins=[ip.dot(ip.cross(ip.sub(boxes[y],boxes[x]),ip.sub(point,boxes[x])),normal)
                         for x,y in zip(g,g[1:]+g[:1])]
                if all(margin>0 for margin in margins):
                    return dict(excluded=True,reason='Surface edge transversely pierces face interior',
                                edge=[u,v],edge_faces=incident,face=j,parameter=str(t),
                                endpoint_plane_values=[str(du),str(dv)],interior_margins=list(map(str,margins)),
                                precision=precision,tested=tested,seconds=monotonic()-start)
    return dict(excluded=False,reason='No strict transverse crossing certified; original domain retained',
                tested=tested,seconds=monotonic()-start)
