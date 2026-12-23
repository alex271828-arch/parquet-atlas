"""Multihomogeneous necessary closure tensors for a ring of five pentagons.

Compute a rank lower bound in characteristic zero by exact finite-field
specialization. Matrix columns are the monomials on (P^1)^5 of degree 2
in each contact. Cyclic splits compare the direct and reverse paths between
the same two frames as proportional eight-component dual quaternions.
"""
from itertools import combinations, product
from pathlib import Path
from time import monotonic
import argparse
import json

from flint import nmod_mat


def matrix_data(p):
    from flint import fmpz
    if p<=5 or not fmpz(p).is_prime():raise ValueError('A splitting prime greater than five is required')
    phi=next(i for i in range(p) if (i*i-i-1)%p==0)
    h=pow(2,-1,p); C=(phi+2)*h*h%p
    def mul(A,B):
        w,x,y,z=A; W,X,Y,Z=B
        return tuple(v%p for v in (w*W-C*x*X-y*Y-C*z*Z,
             w*X+x*W+y*Z-z*Y, w*Y+y*W+C*(z*X-x*Z), w*Z+z*W+x*Y-y*X))
    def prodq(A,B):
        u=mul(A[:4],B[:4]);l=mul(A[:4],B[4:]);r=mul(A[4:],B[:4]);return u+tuple((x+y)%p for x,y in zip(l,r))
    unit=(1,0,0,0,0,0,0,0);zero=(0,)*4
    G=(0,-(phi-1)*h,C,0,0,0,0,phi*h)
    hs=[(1,0,phi,0),(0,0,0,2),(3*C,0,-3*C*phi,0)]
    factors=[prodq(G,v+zero) for v in hs]
    def conj(A):return tuple((v if i%4==0 else -v)%p for i,v in enumerate(A))
    monomials=list(product(range(3),repeat=5));pairs=list(combinations(range(8),2))
    rows=[[] for i in range(5*4*len(pairs)+6)]
    for mo in monomials:
        vv=[factors[i] for i in mo]; n=0
        for start in range(5):
            cycle=vv[start:]+vv[:start]
            for split in range(1,5):
                a,b=unit,unit
                for v in cycle[:split]:a=prodq(a,v)
                for v in cycle[split:]:b=prodq(b,v)
                b=conj(b)
                for i,j in pairs:
                    rows[n].append((a[i]*b[j]-a[j]*b[i])%p);n+=1
        whole=unit
        for v in vv:whole=prodq(whole,v)
        for i in (1,2,3,5,6,7):rows[n].append(whole[i]);n+=1
    return rows,monomials


def elevate(rows, degrees, axis, p):
    """Multiply the current homogeneous consequences by both coordinate letters."""
    degrees=list(degrees); original=list(product(*(range(d+1) for d in degrees)))
    degrees[axis]+=1; target=list(product(*(range(d+1) for d in degrees)))
    indices={m:i for i,m in enumerate(target)}
    flat=[]
    for shift in (0,1):
        dest=[indices[tuple(v+int(i==axis)*shift for i,v in enumerate(m))] for m in original]
        for old in rows:
            row=[0]*len(target)
            for j,x in zip(dest,old):row[j]=x
            flat.append(row)
    red,rank=nmod_mat(flat,p).rref()
    return [[int(red[i,j]) for j in range(len(target))] for i in range(rank)],degrees


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--prime',type=int,default=65521);p.add_argument('--out',type=Path);p.add_argument('--degree',type=int,default=2)
    args=p.parse_args();start=monotonic();rows,mon=matrix_data(args.prime); A=nmod_mat(rows,args.prime);r=A.rank()
    d=dict(prime=args.prime,rows=len(rows),columns=len(mon),rank=r,corank=len(mon)-r,seconds=monotonic()-start)
    if args.degree>2:
        red,rank=A.rref(); rows=[[int(red[i,j]) for j in range(red.ncols())] for i in range(rank)]; deg=[2]*5; d['elevation']=[]
        for level in range(3,args.degree+1):
            for axis in range(5):
                rows,deg=elevate(rows,deg,axis,args.prime); item=dict(degrees=deg,rank=len(rows),corank=len(rows[0])-len(rows),seconds=monotonic()-start)
                d['elevation'].append(item); print(item,flush=True)
                if args.out:args.out.write_text(json.dumps(d,indent=2)+'\n')
    if args.out:args.out.write_text(json.dumps(d,indent=2)+'\n')
    print(d)
