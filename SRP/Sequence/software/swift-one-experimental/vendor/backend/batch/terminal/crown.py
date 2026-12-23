"""Build and check existence witnesses with a regular virtual rim. No coverage is claimed."""
from itertools import combinations
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT))
from trivalent_metric import A, add, chord, cosine, cross, dot, norm, panel, scale, sine, sub


def edge_cycle(face,a,b):
    for f in (face,face[::-1]):
        i = f.index(a)
        if f[(i+1)%len(f)]==b:
            return f[i:]+f[:i]
    raise ValueError('Patch does not contain the directed hinge edge')


def recognize(faces):
    """Find an alternating triangular annulus and congruent, corner-sharing panels."""
    panels = []
    for bottom in faces:
        n = len(bottom)
        if n%2 or n<6:
            continue
        rim = []
        for a,b in zip(bottom,bottom[1:]+bottom[:1]):
            triangles=[f for f in faces if len(f)==3 and a in f and b in f]
            if len(triangles)!=1: break
            rim.append(next(v for v in triangles[0] if v not in (a,b)))
        if len(rim)!=n or len(set(rim))!=n or set(rim)&set(bottom):continue
        triangles={frozenset(f) for f in faces if len(f)==3}
        if any(frozenset((rim[i],rim[(i+1)%n],bottom[(i+1)%n])) not in triangles for i in range(n)):continue
        for start in (0,1):
            cycle = rim[start:]+rim[:start]
            upper=[]
            for i in range(0,n,2):
                hits = [f for f in faces if len(f)>3 and cycle[i] in f and cycle[i+1] in f]
                if len(hits)!=1:break
                upper.append(edge_cycle(hits[0],cycle[i],cycle[i+1]))
            if len(upper)!=n//2 or len({len(f) for f in upper})!=1:continue
            if any(len(set(f)&set(upper[(i+1)%len(upper)]))!=1 for i,f in enumerate(upper)):continue
            fixed=set(bottom)|set(rim)|set().union(*upper)
            apex=set().union(*faces)-fixed
            if len(apex)!=1:continue
            peak,=apex
            if any(len(f)!=3 for f in faces if peak in f):continue
            panels.append((bottom[start:]+bottom[:start],cycle,upper,peak))
    if len(panels)!=1:raise ValueError('Expected one matching patch')
    return panels[0]


def construct(faces,pent_sign,apex_sign):
    bottom,rim,upper,peak=recognize(faces)
    n=len(bottom)
    radius=A(1)/(2*sine(1,n))
    height=(1-1/(4*cosine(1,2*n)*cosine(1,2*n))).sqrt()
    points={v:(radius*cosine(2*i,n),radius*sine(2*i,n),A(0)) for i,v in enumerate(bottom)}
    points.update({v:(radius*cosine(2*i+1,n),radius*sine(2*i+1,n),height) for i,v in enumerate(rim)})
    def prescribe(v,point):
        if v in points and points[v]!=point:raise ValueError(f'Conflicting placements of {v}')
        points[v]=point
    def hinge(face,fold_cos,fold_sin):
        a,b=(points[i] for i in face[:2])
        e=sub(b,a)
        inward=(-e[1],e[0],A())
        transverse=add(scale(inward,fold_cos),(A(),A(),fold_sin))
        return {v:add(a,add(scale(e,x),scale(transverse,y))) for v,(x,y) in zip(face,panel(len(face)))}
    pair=upper[:2]
    v,=set(pair[0])&set(pair[1])
    def delta(c):
        return sub(hinge(pair[0],c,A())[v],hinge(pair[1],c,A())[v])
    d0=delta(A())
    slope=sub(delta(A(1)),d0)
    axis=next(j for j in range(2) if slope[j])
    fold=-d0[axis]/slope[axis]
    sine_fold=(1-fold*fold).sqrt()*pent_sign
    for face in upper:
        for vertex,xyz in hinge(face,fold,sine_fold).items():
            prescribe(vertex,xyz)
    anchors=sorted({v for f in faces if peak in f for v in f if v!=peak})
    a=points[anchors[0]]
    apex_height=(1-a[0]*a[0]-a[1]*a[1]).sqrt()
    prescribe(peak,(A(),A(),a[2]+apex_height*apex_sign))
    for face in faces:
        for i,j in combinations(range(len(face)),2):
            if norm(sub(points[face[i]],points[face[j]]))!=chord(len(face),j-i):
                raise ValueError('Incorrect prescribed chord')
    return points,dict(bottom=bottom,virtual_rim=rim,attached_panels=upper,apex=peak,apex_anchors=anchors,
                       rim_height=height.text(),panel_fold_cosine=fold.text(),panel_fold_sine=sine_fold.text(),
                       apex_height_above_anchor_plane=(apex_height*apex_sign).text())


def crossing(faces,points):
    """Use float proposals, retaining a crossing only from strict exact signs."""
    import numpy as np
    nums={v:np.array(list(map(float,p))) for v,p in points.items()}
    edges=sorted({tuple(sorted((u,v))) for f in faces for u,v in zip(f,f[1:]+f[:1])})
    for i,f in enumerate(faces):
        polygon=np.array([nums[v] for v in f])
        normal=np.cross(polygon[1]-polygon[0],polygon[2]-polygon[0])
        for u,v in edges:
            if u in f or v in f:continue
            au, av=(float((nums[k]-polygon[0])@normal) for k in (u,v))
            if au*av>=-1e-10:continue
            x=nums[u]+au/(au-av)*(nums[v]-nums[u])
            margins=np.cross(np.roll(polygon,-1,axis=0)-polygon,x-polygon)@normal
            if min(margins)<=1e-10:continue
            a,b,c=(points[k] for k in f[:3])
            n=cross(sub(b,a),sub(c,a))
            su,sv=(dot(n,sub(points[k],a)) for k in (u,v))
            if su.sign()*sv.sign()>=0:continue
            t=su/(su-sv)
            point=add(points[u],scale(sub(points[v],points[u]),t))
            sides=[dot(n,cross(sub(points[d],points[e]),sub(point,points[e]))) for e,d in zip(f,f[1:]+f[:1])]
            if (dot(n,sub(point,a)).sign()==0 and all(m.sign()>0 for m in sides)
                    and t.sign()>0 and (1-t).sign()>0):
                return dict(reason='strict edge-face crossing',face=i,edge=[u,v],
                            parameter_exact=t.text(),intersection_exact=[x.text() for x in point],
                            endpoint_signed_plane_values=[su.text(),sv.text()],
                            strict_edge_halfplane_values=[m.text() for m in sides])
    return None
