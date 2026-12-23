"""Exact structural detector of four-tip circle strips with square or pentagon closure.

No candidate identifiers, saved full-body geometry, polygon-size guess for the
known arc, or numerical recognition threshold occurs in the detector.
"""
from collections import defaultdict
from itertools import combinations,product
import sympy as S
from .arithmetic import ExactArithmetic,Undecided,chord_squared
from .regular_interfaces import _circle


def uniform_arc(points,labels,a):
    """Verify the full exact chord matrix of an ordinary equal-step arc."""
    ps=[points[v] for v in labels]
    edges=[a.sub(v,u) for u,v in zip(ps,ps[1:])]
    if any(not a.equal(a.dot(e,e),1) for e in edges):return None
    cosine=a.simplify(a.dot(edges[0],edges[1]))
    if a.sign(1-cosine*cosine)<=0:return None
    for i,j in combinations(range(len(labels)),2):
        k=j-i
        wanted=a.simplify(k+2*sum((k-r)*S.chebyshevt(r,cosine) for r in range(1,k)))
        d=a.sub(ps[i],ps[j])
        if a.sign(wanted)<=0 or not a.equal(a.dot(d,d),wanted):return None
    circle=_circle(points,labels,a)
    if circle is None:return None
    apothem2=a.simplify(circle['radius_squared']-S.Rational(1,4))
    if a.sign(apothem2)<=0:return None
    return dict(step_cosine=cosine,circle_center=circle['center'],
                circle_radius_squared=circle['radius_squared'],
                edge_apothem_squared=apothem2,
                path_normal=a.cross(edges[0],edges[1]),
                tip_circle_radius_squared=S.Rational(3,4))


def _followup_candidates(faces, known, path, tips, pentagon, triangle, edge_tips):
    """Find the complete followup incidence before any coordinate arithmetic.

    A sixth distinct known point, two new triangles and a prescribed polygon
    corner are all necessary. Their absence is a structural non-match, not
    an exclusion of the current realization.
    """
    used=set(path)|set(tips)|set(pentagon)
    pivot=path[-1];last_tip=tips[-1];old_corner=pentagon[-2]
    result=[]
    for edge,choices in edge_tips.items():
        if pivot not in edge:continue
        fixed=next(v for v in edge if v!=pivot)
        if fixed in path:continue
        extended=list(path)+[fixed]
        for new_tip,edge_face in choices:
            if new_tip in used or new_tip in known:continue
            connector=triangle.get(frozenset((pivot,last_tip,new_tip)))
            if connector is None:continue
            for fi,face in enumerate(faces):
                if len(face)<3 or len(set(face))!=len(face):continue
                if not {last_tip,old_corner,new_tip}<=set(face):continue
                index=face.index(last_tip);ordered=list(face[index:])+list(face[:index])
                if ordered[1]!=old_corner:ordered=[ordered[0]]+list(reversed(ordered[1:]))
                if ordered[1]!=old_corner or ordered[-1]!=new_tip:continue
                result.append(dict(arc=extended,known_arc_vertex=fixed,tip=new_tip,
                    edge_triangle_face=edge_face,consecutive_tip_triangle_face=connector,
                    target_face=fi,target_polygon=ordered,corner_vertex=last_tip,
                    chord_vertices=[old_corner,new_tip],
                    required_chord_squared=chord_squared(len(face),2)))
    return sorted(result,key=lambda r:(r['target_face'],r['known_arc_vertex'],r['tip']))


def _followups(faces, points, path, tips, pentagon, triangle, edge_tips, a,
               candidates=None):
    """Certify every structurally eligible sixth-point metric extension."""
    if candidates is None:
        candidates=_followup_candidates(faces,set(points),path,tips,pentagon,triangle,edge_tips)
    result=[];checked={}
    for candidate in candidates:
        arc=tuple(candidate['arc'])
        if arc not in checked:
            try:checked[arc]=uniform_arc(points,arc,a) is not None
            except Undecided:checked[arc]=False
        if checked[arc]:result.append(candidate)
    return result


def detect(faces,points,arithmetic=None,all_orientations=False,require_followup=False):
    """Recognize exact regions; optionally require their usable followup.

    The optional orchestrator needs a sixth known arc vertex. Test that
    incidence first, so an ineligible independent polygon never pays for
    exact circumcircle identities. The default still returns regions without
    followups for callers studying the base chart.
    """
    a=arithmetic or ExactArithmetic();known=set(points)
    if require_followup and len(known)<6:return []
    triangle={frozenset(f):i for i,f in enumerate(faces) if len(f)==3 and len(set(f))==3}
    edge_tips=defaultdict(list);neighbors=defaultdict(set)
    for i,f in enumerate(faces):
        if len(f)!=3 or len(set(f))!=3:continue
        fixed=set(f)&known
        if len(fixed)!=2:continue
        u,v=sorted(fixed);tip=next(iter(set(f)-known))
        edge_tips[(u,v)].append((tip,i));neighbors[u].add(v);neighbors[v].add(u)
    paths=[]
    def extend(path):
        if len(path)==5:paths.append(tuple(path));return
        for v in sorted(neighbors[path[-1]]-set(path)):extend(path+[v])
    for v in sorted(neighbors):extend([v])
    pentagons=[(i,tuple(f)) for i,f in enumerate(faces) if len(f) in (4,5) and len(set(f))==len(f)]
    result=[];seen={}
    for path in paths:
        metric=None;metric_checked=False
        if not require_followup:
            try:metric=uniform_arc(points,path,a)
            except Undecided:continue
            if metric is None:continue
            metric_checked=True
        choices=[edge_tips[tuple(sorted(edge))] for edge in zip(path,path[1:])]
        for selected in product(*choices):
            tips=tuple(x[0] for x in selected)
            if len(set(tips))!=4:continue
            connecting=[triangle.get(frozenset((path[i+1],tips[i],tips[i+1]))) for i in range(3)]
            if any(fi is None for fi in connecting):continue
            for pent_id,pent in pentagons:
                if not {tips[1],tips[2]}<=set(pent):continue
                # Ordered closure [b1,q,p8,p9,b2], up to reversal/rotation.
                index=pent.index(tips[1]);ordered=pent[index:]+pent[:index]
                if ordered[-1]!=tips[2]:ordered=(ordered[0],)+tuple(reversed(ordered[1:]))
                if ordered[-1]!=tips[2]:continue
                interior=ordered[1:-1]
                if set(interior)&(known|set(tips)):continue
                first=triangle.get(frozenset((tips[0],tips[1],interior[0])))
                last=triangle.get(frozenset((tips[2],tips[3],interior[-1])))
                if first is None or last is None:continue
                strip_ids=[x[1] for x in selected]+connecting
                ids=tuple(sorted(strip_ids+[pent_id,first,last]))
                if len(set(ids))!=10:continue
                key=(ids,path if all_orientations else None)
                candidates=_followup_candidates(faces,known,path,tips,ordered,triangle,edge_tips)
                if require_followup and not candidates:continue
                if not metric_checked:
                    try:metric=uniform_arc(points,path,a)
                    except Undecided:metric=None
                    metric_checked=True
                if metric is None:continue
                followups=_followups(faces,points,path,tips,ordered,triangle,edge_tips,a,candidates)
                if require_followup and not followups:continue
                descriptor=dict(arc=list(path),tips=list(tips),pentagon=list(ordered),
                    pentagon_face=pent_id,closure_size=len(ordered),edge_triangle_faces=[x[1] for x in selected],
                    consecutive_tip_triangle_faces=connecting,
                    end_triangle_faces=[first,last],face_indices=list(ids),
                    new_vertices=sorted(set(tips)|set(interior)),followups=followups,**metric)
                if key in seen:
                    index=seen[key]
                    if len(followups)>len(result[index]['followups']):result[index]=descriptor
                else:
                    seen[key]=len(result);result.append(descriptor)
    return sorted(result,key=lambda r:(-bool(r['followups']),-len(r['followups']),
                                       r['face_indices'],r['arc']))
