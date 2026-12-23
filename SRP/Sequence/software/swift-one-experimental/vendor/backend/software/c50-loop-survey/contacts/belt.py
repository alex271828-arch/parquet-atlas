"""Recognize contact patches joined by a four-triangle strip; evaluate necessary bridges."""
import argparse
from hashlib import sha256
from itertools import combinations, product
import json
from math import sqrt
from pathlib import Path
from time import monotonic

from flint import arb, ctx
import numpy as np


def strip_model(faces):
    vertices=sorted({v for face in faces for v in face})
    unit={tuple(sorted((a,b))) for f in faces for a,b in zip(f,f[1:]+f[:1])}
    triangles={frozenset(f) for f in faces if len(f)==3}
    incident={v:[f for f in faces if v in f] for v in vertices}
    def setup(vertex,external,center,other):
        star=incident[vertex]
        if sorted(map(len,star))!=[3,3,5,5]:return
        if frozenset([external,center,vertex]) not in triangles:return
        def rotate(first,middle,last):
            for face in star:
                if len(face)!=5:continue
                for sign in (1,-1):
                    for i in range(5):
                        row=[face[(i+sign*j)%5] for j in range(5)]
                        if row[:3]==[first,middle,last]:return row
        pent=rotate(other,center,vertex)
        if pent is None:return
        neighbors={f[(f.index(vertex)+s)%len(f)] for f in star for s in (1,-1)}
        missing=neighbors-{external,center,pent[3]}
        if len(missing)!=1:return
        second=rotate(missing.pop(),vertex,external)
        if second is not None:return (vertex,external,center,other,pent,second)
    contacts=[v for v in vertices if sorted(map(len,incident[v]))==[3,3,5,5]]
    for va,vb in combinations(contacts,2):
        A={x for f in incident[va] for x in f};B={x for f in incident[vb] for x in f}
        if A & B:continue
        bars=[(x,y) for x,y in product(A,B) if tuple(sorted((x,y))) in unit]
        if len(bars)!=5:continue
        graph={}
        for x,y in bars:
            graph.setdefault(x,set()).add(y);graph.setdefault(y,set()).add(x)
        ends=[x for x in A if x in graph and len(graph[x])==1]
        if len(ends)!=1 or len(graph)!=6:continue
        chain=[ends[0]]
        while len(nexts:=graph[chain[-1]]-set(chain))==1:chain.append(nexts.pop())
        if len(chain)!=6 or not all(frozenset(chain[i:i+3]) in triangles for i in range(4)):continue
        left=setup(va,chain[0],chain[2],chain[4]);right=setup(vb,chain[5],chain[3],chain[1])
        if left is None or right is None:continue
        bridges={v:sorted(k for k in A|B if tuple(sorted([k,v])) in unit) for v in vertices if v not in A|B}
        yield chain,(left,right),{v:ns for v,ns in bridges.items() if len(ns)>=4}


def add(a,b):return tuple(p+q for p,q in zip(a,b))
def sub(a,b):return tuple(p-q for p,q in zip(a,b))
def mul(k,a):return tuple(k*p for p in a)
def dot(a,b):return sum(p*q for p,q in zip(a,b))
def cross(a,b):return (a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0])


def tri(previous,u,v,cs):
    # Reflect the preceding equilateral apex in its hinge, then rotate about the unit axis.
    axis=sub(v,u);mid=mul(.5,add(u,v));arm=sub(mid,previous);co,si=cs
    return add(mid,add(mul(co,arm),mul(si,cross(axis,arm))))


class Empty(Exception):pass
class Open(Exception):pass


def fill_pent(X,order,twocos72):
    a,b,c,d,e=order
    direction=sub(X[c],X[b])
    step=sub(mul(twocos72,direction),sub(X[b],X[a]))
    X[d]=add(X[c],step);X[e]=add(X[d],sub(mul(twocos72,step),direction))


def patch(X,descriptor,sgn,cos108,twocos72,interval):
    q,a,c,e,first,second=descriptor
    u,v=sub(X[a],X[c]),sub(X[e],X[c])
    r=dot(u,v);den=1-r*r
    if not den>0:raise Open
    alpha=(.5-r*cos108)/den;beta=(cos108-r*.5)/den
    tangent=add(mul(alpha,u),mul(beta,v))
    h2=(1-dot(tangent,tangent))/den
    if h2<0:raise Empty
    if interval and h2.contains(0) and not h2.is_exact():raise Open
    h=h2.sqrt() if interval else sqrt(h2)
    X[q]=add(X[c],add(tangent,mul(sgn*h,cross(u,v))))
    fill_pent(X,first,twocos72)
    ray3=sub(X[first[3]],X[q]);ray1=sub(X[a],X[q]);ray2=sub(X[c],X[q])
    axis=add(ray1,ray3);den=dot(axis,axis)
    if not den>0:raise Open
    X[second[0]]=add(X[q],sub(mul(2*dot(axis,ray2)/den,axis),ray2))
    fill_pent(X,second,twocos72)


def four_spheres(centers):
    rows=[sub(c,centers[0]) for c in centers[1:]]
    cof=[cross(rows[(i+1)%3],rows[(i+2)%3]) for i in range(3)]
    det=dot(rows[0],cof[0])
    parts=[mul(dot(row,row)/2,n) for row,n in zip(rows,cof)]
    numerator=add(add(parts[0],parts[1]),parts[2])
    return dot(numerator,numerator)-det*det


def positions(model,angles,signs,interval=False):
    chain,patches,bridges=model
    a,b,c,d,e,f=chain
    root3=arb(3).sqrt() if interval else sqrt(3)
    root5=arb(5).sqrt() if interval else sqrt(5)
    cos108=(1-root5)/4
    X={b:(0,0,0),c:(1,0,0),d:(.5,root3/2,0)}
    X[a]=tri(X[d],X[b],X[c],angles[0])
    X[e]=tri(X[b],X[c],X[d],angles[1])
    X[f]=tri(X[c],X[d],X[e],angles[2])
    for p,s in zip(patches,signs):patch(X,p,s,cos108,(root5-1)/2,interval)
    return X


def evaluate(model,angles,signs,interval=False):
    X=positions(model,angles,signs,interval)
    return [four_spheres([X[w] for w in subset]) for _,ns in sorted(model[2].items()) for subset in combinations(ns,4)]


def trig(ts):
    return [((1-t*t)/(1+t*t),2*t/(1+t*t)) for t in ts]


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('input',type=Path);p.add_argument('output',type=Path)
    p.add_argument('--middle',type=float,default=.5,help='Fixed central hinge tangent-half-angle for the local proposals')
    args=p.parse_args();data=args.input.read_bytes();faces=json.loads(data)['faces'];models=list(strip_model(faces))
    if len(models)!=1:raise ValueError(f'Expected one strip, found {len(models)}')
    model=models[0];rng=np.random.default_rng(2);sgns=list(product([1,-1],repeat=2));middle=args.middle
    from scipy.optimize import root
    # Fix the middle hinge and find proposal zeros in the two free endpoint hinges.
    proposals=[]
    for signs in sgns:
        def fn(pair):
            try:return evaluate(model,trig([pair[0],middle,pair[1]]),signs)
            except (Empty,Open,ValueError):return [100.,100.]
        roots=[]
        for start in rng.uniform(-1.5,1.5,(80,2)):
            sol=root(fn,start)
            if np.max(np.abs(fn(sol.x)))>1e-8 or np.max(abs(sol.x))>20:continue
            if any(np.linalg.norm(sol.x-r)<1e-4 for r in roots):continue
            roots.append(sol.x)
        proposals.append({'signs':signs,'roots':[list(r) for r in roots]})
    # A finite chart box, not merely a point: certify exclusion by the two bridge tests.
    ctx.prec=128
    fixtures=[]
    for center in ([.25,middle,-.25],[.25,middle,.25],[.5,middle,-.5],[.5,middle,.5],[-.25,middle,.25]):
        test=[]
        for bits in sgns:
            for power in range(9,25,2):
                angles=trig([arb(t,arb((1,-power))) for t in center])
                try:values=evaluate(model,angles,bits,True)
                except Empty:test.append({'signs':bits,'power':power,'result':'infeasible patch'});break
                except Open:continue
                if any(not x.contains(0) for x in values):
                    test.append({'signs':bits,'power':power,'excludes_zero':[not v.contains(0) for v in values],
                                 'ranges':[[str(v.lower()),str(v.upper())] for v in values],
                                 'result':'bridge excluded'});break
        fixtures.append({'center':center,'branches':test})
    result={'input_sha256':sha256(data).hexdigest(),'chain':model[0],'patches':model[1],'outside_bridges':model[2],
            'sampled_slice_middle_fold_tangent':middle,'numerical_proposals':proposals,'interval_boxes':fixtures,
            'scope':'Necessary conditions on a central belt. Finite samples do not exhaust the three folds.'}
    args.output.write_text(json.dumps(result,indent=2)+'\n')


if __name__=='__main__':main()
