"""Compile two independent arm constructions and a sign-free terminal edge test from a face list."""
from collections import Counter
from itertools import combinations
from pathlib import Path
import numpy as np
from flint import arb,arb_series,ctx
from arm_scan import scan, sigma, vs
from math import sqrt as fsqrt

class Unresolved(Exception):pass
class Impossible(Exception):pass

def add(x,y):return tuple(a+b for a,b in zip(x,y))
def sub(x,y):return tuple(a-b for a,b in zip(x,y))
def scale(k,x):return tuple(k*a for a in x)
def dot(x,y):return sum(a*b for a,b in zip(x,y))
def cross(x,y):return (x[1]*y[2]-x[2]*y[1],x[2]*y[0]-x[0]*y[2],x[0]*y[1]-x[1]*y[0])
def base(x):return x[0] if isinstance(x,arb_series) else x
def sqrt(x):
    if isinstance(x,(arb,arb_series)):
        if not base(x)>0:raise Unresolved('unseparated height')
        return x.sqrt()
    return np.sqrt(x)
def div(a,b):
    if isinstance(b,(arb,arb_series)) and base(b).contains(0):raise Unresolved('unseparated denominator')
    return a/b

def choose(fs):
    survey=scan(fs,5);out=[]
    E=sigma(fs)[2]
    for plan in survey['pairs_with_arms']:
        if 'score' not in plan:continue
        h,j=plan['folds']
        common=set(E[h])&set(E[j])
        nbr=set(E[h])|set(E[j]);r,s,*_=plan['example']
        if len(r)==len(s) or not common or any(len(fs[i])!=3 for i in nbr):continue
        best=plan['example']
        # Prefer the central hinge pair that exposes both alternating contacts
        # to opposite sides of a strip of four triangles.
        p=next(iter((set(h)&set(j))))
        other=tuple(sorted(set(h)^set(j)))
        complement=next((idx for idx in E[other] if idx not in common),None)
        if complement is None or len(fs[complement])!=5:continue
        valence=sum(p in f for f in fs)
        orientation=int(len(r)==8)
        out.append(((plan['score'],valence,-orientation,h,j),plan))
    if not out:raise ValueError('No matching edge/vertex terminal pair')
    return min(out,key=lambda v:v[0])[1]

def shape(n,exact):
    rt=(arb(3).sqrt() if exact else np.sqrt(3))
    if n==3:return [(0,0),(1,0),(.5,rt/2)]
    if n!=5:raise ValueError('Supported panels are triangles and pentagons')
    phi=(1+(arb(5).sqrt() if exact else np.sqrt(5)))/2;c=(1-phi)/2;s=sqrt(1-c*c)
    return [(0,0),(1,0),(c+phi,s),(1+phi*c,phi*s),(c,s)]

def fill(X,f,abc,templates):
    i,j,k=map(f.index,abc);pts=templates[len(f)];a,b,c=[pts[l] for l in [i,j,k]]
    u=sub(b,a);v=sub(c,a);det=u[0]*v[1]-u[1]*v[0]
    P,Q,R=map(X.get,abc)
    for d,point in zip(f,pts):
        if d in X:continue
        w=sub(point,a);l=(w[0]*v[1]-w[1]*v[0])/det;m=(u[0]*w[1]-u[1]*w[0])/det
        X[d]=add(P,add(scale(l,sub(Q,P)),scale(m,sub(R,P))))

class Model:
    def __init__(self,fs,p):
        self.fs=fs;self.p=p;self.h=p['folds'];r,s,path1,path2=p['example']
        if len(r)==5:r,s,path1,path2=s,r,path2,path1
        self.r=r;self.s=s;self.paths=(path1,path2);self.cut=next(i for i,(a,b) in enumerate(zip(path1,path2)) if a!=b)
        self.common=path1[:self.cut];self.tails=[z[self.cut:] for z in self.paths]
        # Pin the face common to both hinge edges: both neighboring panels
        # then move by separate rotations about fixed axes.
        if [z[0] for z in self.common[:3]]==['base','fold','fold']:
            members=sigma(fs)[2];u,v=self.h;middle,=set(members[u])&set(members[v])
            self.common=(('base',middle),*(('fold',edge,middle,next(i for i in members[edge] if i!=middle)) for edge in self.h),*self.common[3:])
        self.dists={tuple(sorted((a,b))):(2 if len(f)==5 and (min((i-j)%5,(j-i)%5)==2) else 1)
                    for f in fs for i,a in enumerate(f) for j,b in enumerate(f) if i<j}
        with ctx.workprec(224):self.shapes={b:{n:shape(n,b) for n in set(map(len,fs))} for b in [False,True]}
    def lengths(self,v,anchors,phi):return tuple(1 if self.dists[tuple(sorted((v,p)))]==1 else phi*phi for p in anchors)
    def sphere_parts(self,X,v,anchors,phi):
        a,b,c=(X[i] for i in anchors);u=sub(b,a);w=sub(c,a);n=cross(u,w);det=dot(n,n)
        r,s,t=self.lengths(v,anchors,phi)
        p=(r+dot(u,u)-s)/2;q=(r+dot(w,w)-t)/2
        z=scale(div(1,det),add(scale(p,cross(w,n)),scale(q,cross(n,u))))
        return add(a,z),n,div(r-dot(z,z),det)
    def execute(self,X,ops,ts,ch,sg,phi,shapes):
        X=dict(X);fs=self.fs
        for op in ops:
            kind=op[0]
            if kind=='base':
                f=fs[op[1]];X.update({v:(x,y,0) for v,(x,y) in zip(f,shapes[len(f)])})
            elif kind=='fold':
                e,fi,gi=op[1:];j=self.h.index(e);a,b=e;t=ts[j];co=(1-t*t)/(1+t*t);si=2*t/(1+t*t)
                if ch[j]:co=-co
                f,g=fs[fi],fs[gi];edge=sub(X[b],X[a]);neighbor=next(v for v in (f[f.index(a)-1],f[(f.index(a)+1)%len(f)]) if v!=b)
                c,s=shapes[len(f)][-1];old=scale(1/s,sub(sub(X[neighbor],X[a]),scale(c,edge)))
                gnormal=add(scale(-co,old),scale(si,cross(edge,old)))
                w=next(v for v in (g[g.index(a)-1],g[(g.index(a)+1)%len(g)]) if v!=b)
                c,s=shapes[len(g)][-1];X[w]=add(X[a],add(scale(c,edge),scale(s,gnormal)));fill(X,g,(a,b,w),shapes)
            elif kind=='sphere':
                v,anchors=op[1:]
                foot,n,hsq=self.sphere_parts(X,v,anchors,phi);X[v]=add(foot,scale(sg[v]*sqrt(hsq),n))
            elif kind=='panel':
                fi,abc=op[1:];fill(X,fs[fi],abc[:3],shapes)
            elif kind=='contact':
                v,fi,gi=op[1:];rows=[f for f in fs if v in f];links={}
                for f in rows:
                    i=f.index(v);links[f[i-1]]=f[(i+1)%len(f)]
                missing=[k for k in links if k not in X]
                if len(missing)>1:raise ValueError('Nonpropagated star')
                if missing:
                    m=missing[0];b=links[m];c=links[b];a=links[c]
                    A,B,C=[sub(X[i],X[v]) for i in (a,b,c)];axis=add(A,B)
                    X[m]=add(X[v],sub(scale(div(2*dot(axis,C),dot(axis,axis)),axis),C))
                for f in rows:
                    anchors=[w for w in f if w in X];fill(X,f,anchors[:3],shapes)
            else:raise ValueError(kind)
        return X
    def pair_eval(self,ts,ch,sg,exact=False,detail=False,signed=False):
        phi=(1+(arb(5).sqrt() if exact else np.sqrt(5)))/2
        common=self.execute({},self.common,ts,ch,sg,phi,self.shapes[exact])
        left,right=[self.execute(common,ops,ts,ch,sg,phi,self.shapes[exact]) for ops in self.tails]
        u,v,*anchors=self.r;p,n,h=self.sphere_parts(left,u,anchors[:3],phi);q,m,k=self.sphere_parts(left,v,anchors[3:],phi)
        d=sub(p,q);A=dot(d,d)+h*dot(n,n)+k*dot(m,m)-self.lengths(u,[v],phi)[0]
        B=2*dot(d,n);C=-2*dot(d,m);D=-2*dot(n,m)
        E=A*A+h*B*B-k*(C*C+h*D*D);F=2*(A*B-k*C*D)
        edge=E*E-h*F*F
        if signed:
            su=sg[u]*sqrt(h);sv=sg[v]*sqrt(k)
            edge=A+B*su+C*sv+D*su*sv
        target,*anchors=self.s
        a=right[anchors[0]];U,V,W=[sub(right[i],a) for i in anchors[1:]]
        cof=[cross(V,W),cross(W,U),cross(U,V)];N=dot(U,cof[0]);r0,*rr=self.lengths(target,anchors,phi)
        bis=[(dot(z,z)+r0-r)/2 for z,r in zip((U,V,W),rr)]
        num=add(scale(bis[0],cof[0]),add(scale(bis[1],cof[1]),scale(bis[2],cof[2])))
        gram=dot(num,num)-r0*N*N
        if detail:return edge,gram,h,k,N
        return edge,gram

def compile_model(fs,selection=None):
    p=selection or choose(fs)
    return Model(fs,p)
