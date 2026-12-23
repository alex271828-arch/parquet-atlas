"""Test a fold frontier by changing sphere centers to the best conditioned available triangle."""
import ctypes
from collections import Counter
from itertools import combinations
from time import monotonic

import numpy as np
from flint import arb,ctx
from compile import geom,register
from plans import api

def add(u,v):return tuple(a+b for a,b in zip(u,v))
def sub(u,v):return tuple(a-b for a,b in zip(u,v))
def scale(c,u):return tuple(c*x for x in u)
def dot(u,v):return sum(a*b for a,b in zip(u,v))
def norm(u):return sum(a**2 for a in u)
def cross(u,v):return (u[1]*v[2]-u[2]*v[1],u[2]*v[0]-u[0]*v[2],u[0]*v[1]-u[1]*v[0])
def distance(u,v):return norm(sub(u,v))
def pair(i,j):return (i,j) if i<j else (j,i)
def enclosing(lo,hi):return arb(float(lo)).union(arb(float(hi)))

class Prefix:
    """Record the existing compiler's base, hinge, contact and affine instructions."""
    def start_program(self,n,tracked):self.steps=[];return 0
    def add_move(self,program,indices,coefficients):
        raw=list((ctypes.c_int*9).from_address(indices))
        values=list((ctypes.c_double*16).from_address(coefficients))
        self.steps.append((raw,[enclosing(l,h) for l,h in zip(values[::2],values[1::2])],[]))
    def row(self,program,target,i,j,k,al,ah,bl,bh):
        self.steps[-1][2].append((target,i,j,k,enclosing(al,ah),enclosing(bl,bh)))
    # These checks are independent necessary filters in the reference kernel.
    # Omitting them here only enlarges the companion's surviving domain.
    def ignore(self,*args):pass
    bar=extra=circle=panel=mark_surface_fold=ignore

    def place(self,ts,charts):
        p={}
        for op,coef,rows in self.steps:
            kind,a,b,c,v,h,n0,n1,n2=op
            if kind==4:break
            if kind==0:
                for target,_,_,_,al,be in rows:p[target]=(al,be,arb(0))
            elif kind==1:
                e=sub(p[b],p[a]);normal=scale(coef[0],cross(sub(p[n1],p[n0]),sub(p[n2],p[n1])))
                t=ts[h];den=1+t**2;co=(1-t**2)/den*(-1 if charts[h] else 1);si=2*t/den
                frame=sub(scale(co,normal),scale(si,cross(e,normal)));y=cross(frame,scale(-1,e))
                for target,_,_,_,al,be in rows:p[target]=add(p[b],add(scale(-al,e),scale(be,y)))
            elif kind in (2,3):
                if kind==3 and not h:
                    u=sub(p[a],p[v]);w=sub(p[c],p[v]);den=2+2*dot(u,w)
                    if not den>0:return None
                    p[n0]=add(p[v],sub(scale(coef[0]/den,add(u,w)),sub(p[b],p[v])))
                for target,i,j,k,al,be in rows:
                    p[target]=add(p[i],add(scale(al,sub(p[j],p[i])),scale(be,sub(p[k],p[i]))))
            else:break
        return p

class Reconstruction:
    def __init__(self,plan):
        _,self.faces,_=api.normalize(plan['whole_body_faces'])
        self.vertices=sorted(set().union(*map(set,self.faces)))
        self.prefix=Prefix();register(self.prefix,dict(plan),tracked=0)
        self.chords={}
        for f in self.faces:
            for i,j in combinations(range(len(f)),2):
                k=min(j-i,len(f)-j+i)
                self.chords[pair(f[i],f[j])]=arb(1) if k==1 else ((arb.pi()*k/len(f)).sin()/(arb.pi()/len(f)).sin())**2
        self.count=Counter()

    def sphere(self,p,v,o,a,b):
        u,w=sub(p[a],p[o]),sub(p[b],p[o]);normal=cross(u,w);g=dot(u,w)
        def bound(i,j):
            z=pair(i,j)
            return self.chords[z] if z in self.chords else distance(p[i],p[j])
        aa,bb=bound(o,a),bound(o,b)
        also=(aa+bb-bound(a,b))/2
        if not g.overlaps(also):return False
        g=g.intersection(also);den=aa*bb-g**2;other=norm(normal)
        if not den.overlaps(other):return False
        den=den.intersection(other)
        if not den>0:return None
        r=self.chords[pair(v,o)]
        h=(aa+r-self.chords[pair(v,a)])/2;k=(bb+r-self.chords[pair(v,b)])/2
        l=(h*bb-k*g)/den;t=(k*aa-h*g)/den;height=r-l*h-t*k
        if height<0:return False
        base=add(p[o],add(scale(l,u),scale(t,w)))
        offset=scale((height.nonnegative_part()/den).sqrt(),normal)
        uncertainty=max(float(y.rad())+float(z.rad()) for y,z in zip(base,offset))
        return (-uncertainty,float(den.lower())),base,offset

    def possible(self,p):
        self.nodes+=1
        if p is None or self.nodes>self.max_nodes or monotonic()>=self.stop:
            self.count['unfinished']+=1;return True
        for (a,b),d in self.chords.items():
            if a in p and b in p and not distance(p[a],p[b]).overlaps(d):
                self.count['chord']+=1;return False
        if len(p)==len(self.vertices):self.count['full placement']+=1;return True
        for f in self.faces:
            anchors=[v for v in f if v in p];remaining=set(f)-p.keys()
            if len(anchors)>=3 and remaining:
                a,b,c=anchors[:3];q=p.copy()
                for v in remaining:
                    l,r=geom.affine(f,[a,b,c],v);q[v]=add(p[a],add(scale(l,sub(p[b],p[a])),scale(r,sub(p[c],p[a]))))
                return self.possible(q)
        best=None
        for v in self.vertices:
            if v in p:continue
            neighbors=[k for k in p if pair(v,k) in self.chords]
            for o,a,b in combinations(neighbors,3):
                trial=self.sphere(p,v,o,a,b)
                if trial is False:self.count['sphere or anchor']+=1;return False
                if trial is None:continue
                score,base,offset=trial
                score=(score[0],len(neighbors),score[1],-v)
                if best is None or score>best[0]:best=(score,v,base,offset)
        if best is None:self.count['no usable pivot']+=1;return True
        _,v,base,offset=best
        for sign in (-1,1):
            q=p.copy();q[v]=add(base,scale(sign,offset))
            if self.possible(q):return True
        return False

def contract(plan,rows,depth,max_hulls=24,max_nodes=256,seconds=2.0):
    """Only remove rows contained in a fully contradicted hull; preserve every surviving sign word."""
    if not (0<=depth<=28 and max_hulls>=0 and max_nodes>=1 and seconds>=0):raise ValueError('Invalid reconstruction limits')
    if rows.ndim!=2 or rows.shape[1]!=5 or rows.dtype!=np.uint64:raise ValueError('Expected uint64 signed fold rectangles')
    if len(rows) and (np.any(rows[:,:2]>1) or np.any(rows[:,2:4]>=(1<<depth))):raise ValueError('Invalid fold rectangle')
    start=monotonic();stop=start+seconds if seconds else float('inf')
    keep=np.ones(len(rows),bool);queue=[];hulls=nodes=0;excluded=[]
    with ctx.workprec(160):
        em=Reconstruction(plan);em.max_nodes=max_nodes;em.stop=stop
        for patch in sorted(set(map(tuple,rows[:,:2]))):
            queue.append(np.flatnonzero(np.all(rows[:,:2]==patch,axis=1)))
        while queue and hulls<max_hulls and monotonic()<stop:
            ids=queue.pop(0);part=rows[ids];lo=part[:,2:4].min(axis=0);hi=part[:,2:4].max(axis=0)
            angles=[(2*arb(int(a))/(1<<depth)-1).union(2*arb(int(b)+1)/(1<<depth)-1) for a,b in zip(lo,hi)]
            patch=tuple(map(int,part[0,:2]));em.nodes=0;hulls+=1
            possible=em.possible(em.prefix.place(angles,patch));nodes+=em.nodes
            if not possible:
                keep[ids]=False
                excluded.append(dict(chart=patch,lower=lo.tolist(),upper=hi.tolist(),rows=len(ids)))
                continue
            axis=int((hi-lo).argmax())
            if hi[axis]!=lo[axis]:
                cut=part[:,2+axis]<=(int(lo[axis])+int(hi[axis]))//2
                queue.extend((ids[cut],ids[~cut]))
    return rows[keep],dict(offered=len(rows),retained=int(keep.sum()),excluded=int((~keep).sum()),depth=depth,
                            hulls=hulls,nodes=nodes,max_hulls=max_hulls,max_nodes=max_nodes,seconds=monotonic()-start,
                            budget_seconds=seconds,predicates=dict(em.count),excluded_hulls=excluded)
