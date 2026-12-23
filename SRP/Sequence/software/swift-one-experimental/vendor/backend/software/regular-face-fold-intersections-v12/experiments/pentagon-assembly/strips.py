"""Two seven-bar strips spanning all alternating pentagon contacts on C39."""
from argparse import ArgumentParser
from itertools import combinations, product
from collections import defaultdict
from pathlib import Path
import sys, json, math
from time import monotonic
from fractions import Fraction
import numpy as np
from flint import ctx, arb
from scipy.optimize import brentq

HERE=Path(__file__).resolve().parent
V12=HERE.parents[1]
sys.path.insert(0,str(V12/'experiments/contact-seed-patch'))
import two_contacts as tc
from two_contacts import cross,dot,vecadd as add,vecsub as sub,times,norm2,trig,cs
from certify import Jet

class Undefined(Exception):pass
class Impossible(Undefined):pass

def configure(cycles):
    tc.FACES,tc.STARS,tc.EDGES=tc.topology(cycles)
    patches={v:{w for a,b,i in st for w in tc.FACES[i]} for v,st in tc.STARS.items()
             if sorted([len(tc.FACES[i]) for a,b,i in st])==[3,3,5,5]
             and [len(tc.FACES[i]) for a,b,i in st][:2]==[len(tc.FACES[i]) for a,b,i in st][2:]}
    edges={frozenset(e) for e in tc.EDGES}
    def edge(a,b):return frozenset([a,b]) in edges
    strips=[]
    for A,B in combinations(sorted(patches),2):
        if patches[A]&patches[B]:continue
        bars=[(u,v) for u in sorted(patches[A]) for v in sorted(patches[B]) if edge(u,v)]
        if len(bars)!=7:continue
        for j in sorted(patches[B]):
            anchors=[u for u,v in bars if v==j]
            if len(anchors)!=2 or not edge(*anchors):continue
            # Use the actual triangle of contact A on this edge as hinge reference.
            if not any(set(tc.FACES[t])=={A,*anchors} for _,_,t in tc.STARS[A]):continue
            for i,k in ((i,k) for i in sorted(patches[B]-{j,B}) for k in sorted(patches[B]-{j,B,i})):
                if not any(set(tc.FACES[t])=={B,j,i} for _,_,t in tc.STARS[B]):continue
                pent=next((tc.FACES[t] for _,_,t in tc.STARS[B]
                           if len(tc.FACES[t])==5 and B in tc.FACES[t] and j in tc.FACES[t]
                           and edge(k,j) and k in tc.FACES[t]),None)
                if pent is None or edge(k,B):continue
                centers_i=[a for a,b in bars if b==i]
                centers_k=[a for a,b in bars if b==k]
                if len(centers_i)!=2 or len(centers_k)!=2:continue
                if not edge(*centers_i) or not edge(*centers_k):continue
                unused=[(a,b) for a,b in bars if b not in (i,j,k)]
                if len(unused)!=1:continue
                strips.append(dict(A=A,B=B,hinge=anchors,i=i,ic=centers_i,j=j,k=k,kc=centers_k,
                                   unused=unused[0],bars=bars))
    return patches,strips

def lift(p,q,r,hp,hq,hr,sign):
    a,b=sub(q,p),sub(r,p); aa,bb,ab=dot(a,a),dot(b,b),dot(a,b)
    n=cross(a,b);gram=dot(n,n)
    if not positive(gram):raise Undefined('unresolved anchor collinearity')
    d,e=(aa+hp-hq)/2,(bb+hp-hr)/2
    m,nn=bb*d-ab*e,aa*e-ab*d
    rad=gram*hp-d*m-e*nn
    if not positive(rad):
        if positive(-rad):raise Impossible('negative height')
        if isinstance(rad,arb):rad=rad.nonnegative_part()
        else:raise Undefined('unresolved or zero height derivative')
    h=sqrt(rad)
    return add(p,times(1/gram,add(add(times(m,a),times(nn,b)),times(sign*h,n))))

def positive(x):
    if hasattr(x,'name'): return True  # numerical discovery circuit; certified evaluation checks the predicate
    return (x.val if isinstance(x,Jet) else x)>0

def sqrt(x):
    if hasattr(x,'name'): return type(x)('std::sqrt('+x.name+')')
    if isinstance(x,Jet):
        r=x.val.sqrt();return Jet(r,[a/(2*r) for a in x.der])
    return x.sqrt() if isinstance(x,arb) else math.sqrt(x)

def basis(X,c,n,i,cos,sin):
    e=sub(X[n],X[c]);v=times(1/sin,sub(sub(X[i],X[c]),times(cos,e)))
    return e,v,cross(e,v)

def run_strip(s,u,t,word,rigor=False,reverse_chart=False,return_sine=False):
    c60,s60=trig(3,rigor);c108,s108=trig(5,rigor)
    A,B=s['A'],s['B'];i,j,k=s['i'],s['j'],s['k']
    P=tc.patch(A,u,rigor)
    a,b=s['hinge']; e=sub(P[b],P[a])
    side=times(1/s60,sub(sub(P[A],P[a]),times(c60,e)))
    # Use projective circle homogeneous coordinates; the infinity chart is t=infinity -> (-1,0).
    ct,st=cs(t) if t is not None else (-1,0)
    if reverse_chart:ct=-ct  # t denotes cot(theta/2), retaining exact angle pi at 0
    P[j]=add(P[a],add(times(c60,e),times(s60,add(times(ct,side),times(st,cross(e,side))))))
    P[i]=lift(P[s['ic'][0]],P[s['ic'][1]],P[j],1,1,1,word[0])
    P[k]=lift(P[s['kc'][0]],P[s['kc'][1]],P[j],1,1,1,word[1])
    P[B]=lift(P[j],P[i],P[k],1,1,2-2*c108,word[2])
    # Signed half-angle on B-j. Calibrate the sign to the same intrinsic oriented star
    # as tc.patch; negative returned contact fold remains recorded for the orientation test.
    axis=sub(P[j],P[B]);r=sub(P[i],P[j]);v=sub(P[k],P[j])
    rp=sub(r,times(dot(r,axis),axis)); vp=sub(v,times(dot(v,axis),axis))
    cj=-dot(rp,vp)/(s60*s108)
    ref=tc.patch(B,1)
    orientation=int(np.sign(dot(sub(ref[j],ref[B]),cross(sub(ref[i],ref[j]),sub(ref[k],ref[j])))))
    sj=orientation*dot(axis,cross(r,v))/(s60*s108)
    table=[a for a,b,face in tc.STARS[B]]
    factor=(1-s60/(1+c60)*s108/(1+c108))/(1+s60/(1+c60)*s108/(1+c108))
    denom=1-cj+factor*factor*(1+cj)
    if not positive(denom):raise Undefined('unresolved reciprocal rotation')
    co=(1-cj-factor*factor*(1+cj))/denom
    so=2*factor*sj/denom
    cosine,sine=(cj,sj) if table.index(j)%2==0 else (co,so)
    if hasattr(cosine,'name') or positive(1+cosine):
        v=sine/(1+cosine)
    else:v=None
    # Local star frames reconstructed from the known triangle, using homogeneous
    # sin/cos contact rotations. No division by the tangent of either incident fold.
    i0=table.index(i);j0=table.index(j)
    start=i0 if (i0+1)%4==j0 else j0
    turns=[trig(len(tc.FACES[face]),rigor) for a,b,face in tc.STARS[B]]
    rays={i0:sub(P[i],P[B]),j0:sub(P[j],P[B])}
    for step in (1,2):
        q=(start+step)%4
        a,b=rays[(q-1)%4],rays[q]
        normal=times(1/turns[(q-1)%4][1],cross(a,b))
        c,sn=(cj,sj) if (q-j0)%2==0 else (co,so)
        tangent=add(times(c,cross(normal,b)),times(sn,normal))
        rays[(q+1)%4]=add(times(turns[q][0],b),times(turns[q][1],tangent))
    for q,(a,b,fi) in enumerate(tc.STARS[B]):
        f=tc.FACES[fi];n=len(f);idx=f.index(B)
        direction=1 if f[(idx+1)%n]==a else -1
        c,sn=turns[q];px,py,dx,dy=0,0,1,0
        for offset in range(1,n):
            px,py=px+dx,py+dy;ca=px-c*py/sn;cb=py/sn
            label=f[(idx+direction*offset)%n]
            if label not in P:P[label]=add(P[B],add(times(ca,rays[q]),times(cb,rays[(q+1)%4])))
            dx,dy=-c*dx-sn*dy,sn*dx-c*dy
    first,last=s['unused']
    return norm2(sub(P[first],P[last]))-1,sine if return_sine else v,P

def isolate(s,u,t,word):
    with ctx.workprec(160):
        center=arb(float(t)); seed=arb(str(u));r=arb(2)**-35
        def fun(w):
            h,v,p=run_strip(s,seed,Jet(w,[arb(1)]),word,True)
            return h.val,h.der[0],v.val if isinstance(v,Jet) else v
        f0,d0,v0=fun(center)
        _,D,V=fun(center+arb(0,r))
        if d0.contains(0) or D.contains(0):return
        image=center-f0/D
        if not abs(image-center)<r:return
        return dict(sheet=word,hinge_t=str(image),other_star_t=str(V),derivative=str(D),
                    contact_orientation_positive=bool(V>0),seed_u=str(seed),closure=s['unused'])

def fiber(s,u,steps):
    tic=monotonic();result=[]
    # Sampling only proposes boxes; the Arb test certifies individual roots.
    for word in product([-1,1],repeat=3):
        previous=None
        for angle in np.linspace(-math.pi+1e-5,math.pi-1e-5,steps):
            t=math.tan(angle/2)
            try:h=run_strip(s,u,t,word)[0]
            except Undefined:previous=None;continue
            if previous and previous[1]*h<0:
                try:
                    f=lambda x:run_strip(s,u,x,word)[0]
                    root=brentq(f,previous[0],t,xtol=1.e-13)
                    rec=isolate(s,u,root,word)
                    if rec:result.append(rec)
                except (Undefined,ValueError):pass
            previous=t,h
    return dict(seed=u,elapsed=monotonic()-tic,local_roots=result,global_coverage=False)

def main():
    p=ArgumentParser(description=__doc__);p.add_argument('--input',type=Path,required=True)
    p.add_argument('--out',type=Path,required=True);p.add_argument('--steps',type=int,default=512)
    p.add_argument('--seed',type=float,nargs='*',default=[.25,.5,1.])
    a=p.parse_args()
    raw=json.loads(a.input.read_text());patches,strips=configure(raw['faces'] if isinstance(raw,dict) else raw)
    rows=[]
    for s in strips:
        print(s['A'],s['B'],s['unused'],flush=True)
        tests=[]
        for u in a.seed:
            v=fiber(s,u,a.steps);tests.append(v);print(u,len(v['local_roots']),round(v['elapsed'],2),flush=True)
        rows.append(dict(chart=s,fibers=tests))
    a.out.parent.mkdir(parents=True,exist_ok=True)
    a.out.write_text(json.dumps(dict(patches={str(k):sorted(v) for k,v in patches.items()},strips=rows,
                          global_coverage=False),indent=2)+'\n')
if __name__=='__main__':main()
