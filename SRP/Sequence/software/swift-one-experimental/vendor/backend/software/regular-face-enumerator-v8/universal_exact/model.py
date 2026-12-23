"""Exact decision and finite enumeration of labeled starry regular-panel spheres."""
import argparse
from collections import defaultdict
from fractions import Fraction
from itertools import combinations
import json
import math
import os
import signal
import subprocess
import sys
from pathlib import Path
from time import monotonic

import sympy as sp
import z3 as z


def orient(faces):
    """Check a connected closed combinatorial sphere and coherently orient its faces."""
    if not isinstance(faces,list) or any(not isinstance(f,list) for f in faces):
        raise ValueError('Expected a JSON list of face cycles')
    kinds={type(v) for f in faces for v in f}
    if kinds not in ({int},{str}):raise ValueError('Use uniformly integer or uniformly string labels')
    if not faces or any(len(f)<3 or len(set(f))!=len(f) for f in faces):
        raise ValueError('Expected face cycles with at least three distinct vertices')
    edges=defaultdict(list)
    links=defaultdict(lambda:defaultdict(list))
    for i,f in enumerate(faces):
        for j,b in enumerate(f):
            a,c=f[j-1],f[(j+1)%len(f)]
            edges[tuple(sorted((a,b)))].append((i,a<b))
            links[b][a].append(c)
            links[b][c].append(a)
    if any(len(v)!=2 for v in edges.values()) or len(links)-len(edges)+len(faces)!=2:
        raise ValueError('Expected a closed spherical 2-manifold')
    for link in links.values():
        if any(len(row)!=2 for row in link.values()): raise ValueError('Invalid vertex link')
        seen=set()
        stack=[next(iter(link))]
        while stack:
            v=stack.pop()
            if v not in seen:
                seen.add(v)
                stack.extend(link[v])
        if len(seen)!=len(link):raise ValueError('Disconnected vertex link')
    adj=defaultdict(list)
    for (i,s),(j,t) in edges.values():
        adj[i].append((j,s==t))
        adj[j].append((i,s==t))
    flip={0:False}
    todo=[0]
    while todo:
        i=todo.pop()
        for j,different in adj[i]:
            parity=flip[i]^different
            if j not in flip:
                flip[j]=parity
                todo.append(j)
            elif flip[j]!=parity:raise ValueError('Nonorientable input')
    if len(flip)!=len(faces):raise ValueError('Disconnected input')
    return [f[::-1] if flip[i] else f[:] for i,f in enumerate(faces)]


def dot(a,b):return sum(x*y for x,y in zip(a,b))
def sub(a,b):return [x-y for x,y in zip(a,b)]
def cross(a,b):return [a[(i+1)%3]*b[(i+2)%3]-a[(i+2)%3]*b[(i+1)%3] for i in range(3)]
def variables(name):return [z.Real(f'{name}_{j}') for j in range(3)]
def rat(r):return z.RealVal(str(r))


def turn(n,constraints):
    """Root-isolate 2 cos(2 pi/n) via the reciprocal cyclotomic polynomial."""
    x=sp.Symbol('x')
    f=sp.Poly(sp.cyclotomic_poly(n,x),x)
    d=f.degree()//2
    cheb=[sp.Integer(2),x]
    for j in range(2,d+1):cheb.append(sp.expand(x*cheb[-1]-cheb[-2]))
    p=sp.Poly(f.nth(d)+sum(f.nth(d+j)*cheb[j] for j in range(1,d+1)),x)
    if p.degree()==1:return rat(-p.nth(0)/p.nth(1))
    (lo,hi),_=p.intervals(eps=sp.Rational(1,1000))[-1]
    t=z.Real(f'turn_{n}')
    val=rat(0)
    for a in p.all_coeffs():val=val*t+int(a)
    constraints.extend([val==0,t>rat(lo),t<rat(hi)])
    return t


class Problem:
    def __init__(self,cycles,positive_defect=False):
        self.faces=faces=orient(cycles)
        labels=sorted(set().union(*map(set,faces)))
        P=self.points={v:variables(f'p{i}') for i,v in enumerate(labels)}
        m=self.metric=[]
        turns={n:turn(n,m) for n in sorted({len(f) for f in faces})}
        anchor=max(faces,key=len)
        a,b,c=anchor[:3]
        h=z.Real('anchor_height')
        u=turns[len(anchor)]
        P[a]=[rat(0)]*3
        P[b]=[rat(1),rat(0),rat(0)]
        P[c]=[1+u/2,h,rat(0)]
        m.extend([h>0,4*h*h==4-u*u])
        known={a,b,c}

        def develop(f):
            u=turns[len(f)]
            for j in range(3,len(f)):
                a,b,c=f[j-3:j]
                v=f[j]
                q=[z.simplify(P[a][i]+(1+u)*(P[c][i]-P[b][i])) for i in range(3)]
                if v in known:
                    m.extend(P[v][i]==q[i] for i in range(3))
                else:
                    P[v]=q
                    known.add(v)
        develop(anchor)
        remaining=[f for f in faces if f is not anchor and len(f)>3]
        triples=[]
        while remaining:
            choices=[]
            for j,f in enumerate(remaining):
                for k in range(len(f)):
                    g=f[k:]+f[:k]
                    choices.append((len(known.intersection(g[:3])),-len(known.intersection(g[3:])),j,k))
            _,_,j,k=max(choices)
            f=remaining.pop(j)
            g=f[k:]+f[:k]
            known.update(g[:3])
            develop(g)
            triples.append(g)
        # Each triangle needs its three unit edges. For larger panels the first
        # two unit edges and their turn determine all the other edges via recurrence.
        edges=set()
        for f in faces:
            if len(f)==3:edges.update(tuple(sorted((v,f[i-1]))) for i,v in enumerate(f))
        for f in triples:
            a,b,c=f[:3]
            edges.update([tuple(sorted((a,b))),tuple(sorted((b,c)))])
            m.append(2*dot(sub(P[b],P[a]),sub(P[c],P[b]))==turns[len(f)])
        for a,b in sorted(edges):
            v=sub(P[a],P[b])
            m.append(dot(v,v)==1)
        self.defects={v:2-sum((Fraction(len(f)-2,len(f)) for f in faces if v in f),Fraction()) for v in labels}
        self.bad_defect=next((v for v in labels if positive_defect and self.defects[v]<=0),None)
        if self.bad_defect is not None:m.append(z.BoolVal(False))
        self.metric=[z.simplify(e) for e in m if not z.is_true(z.simplify(e))]
        self.geometry=[]
        def add(name,exprs):
            self.geometry.append((name,exprs))
        o=variables('star')
        # Choose the representative with the coherently oriented normals outward.
        add('strict_star',[dot(cross(sub(P[f[1]],P[f[0]]),sub(P[f[2]],P[f[0]])),sub(o,P[f[0]]))<0 for f in faces])
        for i,a in enumerate(labels):
            s=variables(f'expose{i}')
            add(f'expose_{i}',[dot(s,sub(P[a],P[b]))>=1 for b in labels if b!=a])
        for (i,f),(j,g) in combinations(enumerate(faces),2):
            shared=set(f)&set(g)
            def adjacent(face,a,b):return (face.index(a)-face.index(b))%len(face) in (1,len(face)-1)
            if len(shared)>2 or (len(shared)==2 and not all(adjacent(face,*shared) for face in (f,g))):
                add(f'face_intersection_{i}_{j}',[z.BoolVal(False)])
                continue
            s=variables(f'sep{i}_{j}')
            base=min(shared) if shared else None
            offset=dot(s,P[base]) if shared else z.Real(f'offset{i}_{j}')
            v=[dot(s,P[a])==offset for a in shared if a!=base]
            v.extend(dot(s,P[a])>=offset+1 for a in f if a not in shared)
            v.extend(dot(s,P[b])<=offset-1 for b in g if b not in shared)
            add(f'separate_{i}_{j}',v)

