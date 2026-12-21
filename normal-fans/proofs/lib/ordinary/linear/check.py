"""Exact positive tangent equilibrium or a separating-row certificate.

The C++ dual simplex proposes certificates. Their replay uses only Python
integers and does not invoke the solver. The field generator t is the
positive root of t^2+t-1=0. Entries are integers or [a,b] for a+b*t.
"""
import argparse
import json
from math import gcd, lcm
import os
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

HERE = Path(__file__).resolve().parent
OT = (1,0)
ZE = (0,0)
TT = (0,1)
MT = (0,-1)
MO = (-1,0)
# Rays in the basis 1, exp(2*pi*i/h) of the tangent plane. The angle
# at dart d is swept before encountering d, as in core.
DIRS = {
    3: ((OT,ZE), (ZE,OT), (MO,MO)),
    4: ((OT,ZE), (ZE,OT), (MO,ZE), (ZE,MO)),
    5: ((OT,ZE), (ZE,OT), (MO,TT), (MT,MT), (TT,MO)),
    6: ((OT,ZE), (ZE,OT), (MO,OT), (MO,ZE), (ZE,MO), (OT,MO)),
}


def sign(a,b):
    p = 2*a-b
    if p >= 0 and b >= 0:
        return int(bool(p or b))
    if p <= 0 and b <= 0:
        return -1
    return 1 if (p*p>5*b*b)==(p>0) else -1


def integerize(raw):
    """Clear all denominators by the same positive factor."""
    v=list(raw)
    if not all(d>0 for a,b,d in v):
        raise ValueError('nonpositive field denominator')
    m=lcm(*(d for a,b,d in v))
    values=[(a*(m//d), b*(m//d)) for a,b,d in v]
    g=gcd(*(c for ab in values for c in ab))
    return [[a//g,b//g] if b else a//g for a,b in values]


def standard(darts):
    """Arbitrary-precision fallback and cross-check via project simplex."""
    import importlib.util
    path=HERE.parents[1]/'core/balance.py'
    if not hasattr(standard,'module'):
        spec=importlib.util.spec_from_file_location('eq_general',path)
        standard.module=importlib.util.module_from_spec(spec)
        spec.loader.exec_module(standard.module)
    module=standard.module
    report=module.solve(darts)
    if not module.verify(darts,report):
        raise ArithmeticError('generic proof failed')
    # sqrt(5) = 1+2*t
    if report['roots']=='c':
        raw=[(a+b,2*b,d) for a,b,d in report['vector']]
    elif report['roots']=='':
        raw=[(a,0,d) for a,d in report['vector']]
    else:
        raise ValueError('unexpected field')
    return dict(positive=report['kind']=='positive',vector=integerize(raw))


def verify(darts, cert):
    """Exact certificate check by signs and matrix products alone."""
    pos=cert['positive']
    if type(pos) is not bool or not isinstance(cert['vector'],list):
        return False
    v=[]
    for x in cert['vector']:
        if type(x) is int:
            v.append((x,0))
        elif isinstance(x,list) and len(x)==2 and all(type(i) is int for i in x):
            v.append(x)
        else:
            return False
    k,n,o=zip(*darts)
    m=len(darts)
    if not m or m%2 or sorted(n)!=list(range(m)):
        return False
    edge=[-1]*m
    num=0
    for d,j in enumerate(o):
        if not (0<=j<m and j!=d and o[j]==d):
            return False
        if d<j:
            edge[d]=edge[j]=num
            num+=1
    if pos:
        if len(v)!=num or any(sign(a,b)<=0 for a,b in v):
            return False
    else:
        col=[[0,0] for i in range(num)]
    used=[False]*m
    level=0
    for root in range(m):
        if used[root]:
            continue
        ring=[]
        d=root
        h=1
        while not used[d]:
            if k[d] not in DIRS:
                return False
            h=lcm(h,k[d])
            used[d]=True
            ring.append(d)
            d=n[d]
        if h not in DIRS or d!=root or len({edge[i] for i in ring})!=len(ring):
            return False
        if pos:
            ax=bx=ay=by=0
        elif level+2<=len(v):
            (a,b),(c,f)=v[level:level+2]
        else:
            return False
        angle=0
        dirs=DIRS[h]
        for j in ring:
            angle+=h//k[j]
            (r,s),(u,w)=dirs[angle%h]
            e=edge[j]
            if pos:
                a,b=v[e]
                ax+=a*r+b*s
                bx+=a*s+b*(r-s)
                ay+=a*u+b*w
                by+=a*w+b*(u-w)
            else:
                col[e][0]+=a*r+b*s+c*u+f*w
                col[e][1]+=a*s+b*(r-s)+c*w+f*(u-w)
        if angle!=h or (pos and (ax or bx or ay or by)):
            return False
        level+=2
    if pos:
        return True
    signs={sign(a,b) for a,b in col}
    return len(v)==level and -1 not in signs and 1 in signs


def solve_batch(maps,exe=None):
    if exe is None:
        with TemporaryDirectory() as folder:
            binary=Path(folder)/'simplex'
            subprocess.run([os.environ.get('CXX','c++'),'-std=c++20','-O3',
                            str(HERE/'batch.cpp'),'-o',binary],check=True)
            return solve_batch(maps,binary)
    keys=list(maps)
    result={}
    for i in range(0,len(keys),1024):
        group=keys[i:i+1024]
        text=''.join(str(len(maps[key]))+' '+' '.join(str(w) for d in maps[key] for w in d)+'\n' for key in group)
        rows=subprocess.run([str(exe)],input=text,text=True,stdout=subprocess.PIPE,check=True).stdout.splitlines()
        for key,row in zip(group,rows,strict=True):
            if row=='?':
                result[key]=standard(maps[key])
            else:
                q,*v=map(int,row.split())
                if q not in (0,1) or len(v)%3:
                    raise ValueError('invalid proposal')
                result[key]=dict(positive=bool(q),vector=integerize(zip(*[iter(v)]*3)))
    return result
