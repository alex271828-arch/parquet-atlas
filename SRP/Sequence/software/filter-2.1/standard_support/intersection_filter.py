"""Prove proper edge/face intersections using interval line-plane predicates."""
from .propagation_filter import vsub,vadd,vmul,dot,cross,divide,neg,ONE,ZERO
from .metric_filter import key

def intersects(faces,P):
    edges=set()
    for f in faces:
        for u,v in zip(f,f[1:]+f[:1]):
            if u in P and v in P:edges.add(key(u,v))
    for face in faces:
        if not all(v in P for v in face):continue
        for i in range(1,len(face)-1):
            a,b,c=[P[v] for v in (face[0],face[i],face[i+1])];normal=cross(vsub(b,a),vsub(c,a))
            for u,v in edges:
                if u in face or v in face:continue
                p,q=P[u],P[v]
                sp=dot(normal,vsub(p,a));sq=dot(normal,vsub(q,a))
                if sp[1]<0 and sq[0]>0:pass
                elif sq[1]<0 and sp[0]>0:p,q=q,p;sp,sq=sq,sp
                else:continue
                # sp < 0 < sq; t = -sp/(sq-sp) is rigorously inside (0,1).
                from .propagation_filter import sub
                t=divide(neg(sp),sub(sq,sp));point=vadd(p,vmul(vsub(q,p),t))
                if all(dot(normal,cross(vsub(y,x),vsub(point,x)))[0]>0 for x,y in ((a,b),(b,c),(c,a))):return True
    return False
