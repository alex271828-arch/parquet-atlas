"""Rigorous integer rejection checks; numerical discovery is not imported."""
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations
from collections import deque
import hashlib,json,sys
from pathlib import Path

from .angle_intervals import pi_bounds, cos_bounds

S=1<<70
T=1<<40


def ceildiv(a,b):return -((-a)//b)


@lru_cache(None)
def cosine(n,k):
    k=min(k%n,(-k)%n)
    if not k:return (S,S)
    if 2*k==n:return (-S,-S)
    lo,hi=pi_bounds()
    assert 2*k*hi/n<lo
    lower=cos_bounds(2*k*hi/n)[0]
    upper=cos_bounds(2*k*lo/n)[1]
    return lower.numerator*S//lower.denominator,ceildiv(upper.numerator*S,upper.denominator)


@lru_cache(None)
def chord(n,k):
    k=min(k%n,(-k)%n)
    if k==0:return 0,0
    if k==1:return S,S
    c=cosine(n,k);a=(S-c[1],S-c[0])
    c=cosine(n,1);b=(S-c[1],S-c[0])
    return a[0]*S//b[1],ceildiv(a[1]*S,b[0])


def fingerprint(faces):
    return hashlib.sha256(json.dumps(faces,separators=(',',':')).encode()).hexdigest()


def distances(faces):
    n=max(v for f in faces for v in f)+1
    adj=[set() for _ in range(n)]
    for f in faces:
        for a,b in zip(f,f[1:]+f[:1]):adj[a].add(b);adj[b].add(a)
    dist=[None]*n;dist[0]=0;q=deque([0])
    while q:
        a=q.popleft()
        for b in adj[a]:
            if dist[b] is None:dist[b]=dist[a]+1;q.append(b)
    assert all(v is not None for v in dist)
    return dist[1:]


def affine_rows(faces):
    result=[]
    for f in faces:
        co=cosine(len(f),1);a=S+2*co[0],S+2*co[1]
        for k in range(len(f)-3):
            row={}
            for j,value in enumerate(((-S,-S),a,(-a[1],-a[0]),(S,S))):
                v=f[k+j]-1
                if v>=0:row[v]=value
            result.append(row)
    return result


def verify_linear(faces,certificate):
    """Bound any residual identity using |p_i dot p_j| <= hop_i*hop_j.

    For actual coordinates X, A X=0. A candidate identity is
    sum(lambda_e * distance_e^2) = trace(H*(A'Y+Y'A+E)) = trace(H E).
    Integer interval evaluation bounds E and the left hand side. A strict
    gap proves impossibility; no near-zero quantity is treated as zero.
    """
    try:
        if certificate.get('format')!='bounded-linear-metric-1':return None
        if certificate['input_sha256']!=fingerprint(faces):return None
        n=max(v for f in faces for v in f)
        lam=certificate['lambda'];Y=certificate['Y']; A=affine_rows(faces)
        if len(Y)!=len(A) or any(len(r)!=n for r in Y):return None
        if any(type(v)is not int for v in lam) or any(type(v)is not int for r in Y for v in r):return None
        low=[[0]*n for _ in range(n)];high=[[0]*n for _ in range(n)]
        leftlo=lefthi=0;k=0
        for f in faces:
            for i,j in combinations(range(len(f)),2):
                coefficient=lam[k];k+=1
                a,b=chord(len(f),j-i)
                leftlo+=min(a*coefficient,b*coefficient)
                lefthi+=max(a*coefficient,b*coefficient)
                u,v=f[i]-1,f[j]-1
                for x,y,sgn in ((u,u,1),(v,v,1),(u,v,-1),(v,u,-1)):
                    if x>=0 and y>=0:
                        low[x][y]+=sgn*coefficient*S;high[x][y]+=sgn*coefficient*S
        if k!=len(lam):return None
        for row,weights in zip(A,Y):
            for i,(a,b) in row.items():
                for j,y in enumerate(weights):
                    if not y:continue
                    lo,hi=min(a*y,b*y),max(a*y,b*y)
                    low[i][j]-=hi;high[i][j]-=lo
                    low[j][i]-=hi;high[j][i]-=lo
        bounds=distances(faces)
        error=sum(max(abs(low[i][j]),abs(high[i][j]))*bounds[i]*bounds[j]
                  for i in range(n) for j in range(n))
        gap=max(leftlo-error,-lefthi-error)
        return dict(gap_numerator=gap,denominator=S*T) if gap>0 else None
    except (ValueError,KeyError,IndexError,TypeError,AssertionError):return None


def verify_psd(faces,certificate):
    """Prove lambda.d < 0 although lambda.d = ||F X||^2 + trace(E H).

    A X=0 and |H_ij| <= hop_i hop_j. All bounds are integer intervals;
    the factor F is rational and its Gram matrix is PSD by construction.
    """
    try:
        if certificate['format']!='bounded-psd-metric-1':return None
        if certificate['input_sha256']!=fingerprint(faces):return None
        n=max(v for f in faces for v in f)
        lam=certificate['lambda'];Y=certificate['Y'];F=certificate['F'];A=affine_rows(faces)
        if len(Y)!=len(A) or any(len(r)!=n for r in Y+F):return None
        if any(type(v)is not int for v in lam) or any(type(v)is not int for r in Y+F for v in r):return None
        low=[[0]*n for _ in range(n)];high=[[0]*n for _ in range(n)]
        lefthi=0;k=0
        for f in faces:
            for i,j in combinations(range(len(f)),2):
                coefficient=lam[k];k+=1
                a,b=chord(len(f),j-i);lefthi+=max(a*coefficient,b*coefficient)*T
                u,v=f[i]-1,f[j]-1
                for x,y,sgn in ((u,u,1),(v,v,1),(u,v,-1),(v,u,-1)):
                    if x>=0 and y>=0:
                        low[x][y]+=sgn*coefficient*S*T;high[x][y]+=sgn*coefficient*S*T
        if k!=len(lam):return None
        for row,weights in zip(A,Y):
            for i,(a,b) in row.items():
                for j,y in enumerate(weights):
                    if not y:continue
                    lo,hi=min(a*y,b*y)*T,max(a*y,b*y)*T
                    low[i][j]-=hi;high[i][j]-=lo
                    low[j][i]-=hi;high[j][i]-=lo
        for i in range(n):
            for j in range(n):
                value=sum(row[i]*row[j] for row in F)*S
                low[i][j]-=value;high[i][j]-=value
        bounds=distances(faces)
        error=sum(max(abs(low[i][j]),abs(high[i][j]))*bounds[i]*bounds[j]
                  for i in range(n) for j in range(n))
        gap=-lefthi-error
        return dict(gap_numerator=gap,denominator=S*T*T) if gap>0 else None
    except (ValueError,KeyError,IndexError,TypeError,AssertionError):return None


def distance_bound(faces,certificate):
    """Enclose a target squared distance using a verified approximate identity."""
    if certificate['input_sha256']!=fingerprint(faces):raise ValueError('input mismatch')
    n=max(v for f in faces for v in f);A=affine_rows(faces)
    lam=certificate['lambda'];Y=certificate['Y'];u,v=certificate['vertices']
    assert 0<=u<v<=n
    assert len(Y)==len(A) and all(len(r)==n for r in Y)
    assert all(type(v)is int for v in lam) and all(type(v)is int for r in Y for v in r)
    if 24<=n<=256:
        from .native_distance import bound
        result=bound(faces,u,v,lam,Y)
        if result is not None:return result
    low=[[0]*n for _ in range(n)];high=[[0]*n for _ in range(n)]
    for x,y,sgn in ((u-1,u-1,-1),(v-1,v-1,-1),(u-1,v-1,1),(v-1,u-1,1)):
        if x>=0 and y>=0:low[x][y]+=sgn*S*T;high[x][y]+=sgn*S*T
    leftlo=lefthi=0;k=0
    for f in faces:
        for i,j in combinations(range(len(f)),2):
            coefficient=lam[k];k+=1;a,b=chord(len(f),j-i)
            leftlo+=min(a*coefficient,b*coefficient);lefthi+=max(a*coefficient,b*coefficient)
            p,q=f[i]-1,f[j]-1
            for x,y,sgn in ((p,p,1),(q,q,1),(p,q,-1),(q,p,-1)):
                if x>=0 and y>=0:low[x][y]+=sgn*coefficient*S;high[x][y]+=sgn*coefficient*S
    assert k==len(lam)
    for row,weights in zip(A,Y):
        for i,(a,b) in row.items():
            for j,y in enumerate(weights):
                lo,hi=min(a*y,b*y),max(a*y,b*y)
                low[i][j]-=hi;high[i][j]-=lo;low[j][i]-=hi;high[j][i]-=lo
    bounds=distances(faces)
    error=sum(max(abs(low[i][j]),abs(high[i][j]))*bounds[i]*bounds[j] for i in range(n) for j in range(n))
    return (leftlo-error)//T,ceildiv(lefthi+error,T)
