"""Numerical proposals followed by local Arb derivative isolation on the same signed sheets."""
import argparse,json
from pathlib import Path
from itertools import product
from time import monotonic
import numpy as np
from flint import arb,arb_series,ctx,arb_mat
from lift import evaluate
from search import recognize,digest

def proposals(n,seed,n_signs=8):
    rng=np.random.default_rng(seed);t=rng.uniform(-1,1,n);v=rng.uniform(-1,1,n)
    cs=rng.choice([-1,1],(2,n));signs=rng.choice([-1,1],(n_signs,n));ok=np.ones(n,dtype=bool)
    for i in range(25):
        if not np.any(ok):break
        ind=np.where(ok)[0];a=t[ind];b=v[ind];cc=cs[:,ind];ss=signs[:,ind]
        with np.errstate(invalid='ignore',divide='ignore',over='ignore'):
            f,g=evaluate(a,b,cc,ss);sol=(np.abs(f)+np.abs(g))<1e-11
            valid=np.isfinite(f+g)
            for j in np.where(sol & valid)[0]:
                yield [float(a[j]),float(b[j])],cc[:,j].tolist(),ss[:,j].tolist()
            ok[ind]=False
            j=valid&~sol
            if not np.any(j):continue
            ind=ind[j];a=a[j];b=b[j];cc=cc[:,j];ss=ss[:,j];f=f[j];g=g[j]
            h=1e-18
            ax,ay=evaluate(a+1j*h,b,cc,ss);bx,by=evaluate(a,b+1j*h,cc,ss)
            # For an infeasible perturbed sphere with a real negative radicand,
            # the real unperturbed residual already failed the valid test above.
            ax=ax.imag/h;ay=ay.imag/h;bx=bx.imag/h;by=by.imag/h;det=ax*by-ay*bx
            dx=(by*f-bx*g)/det;dy=(ax*g-ay*f)/det
            z=np.maximum(1,np.maximum(np.abs(dx),np.abs(dy))*5)
            t[ind]=a-dx/z;v[ind]=b-dy/z
            ok[ind]=np.isfinite(dx+dy)&(np.abs(t[ind])<=1)&(np.abs(v[ind])<=1)

def jq(u,charts,s):
    F=np.array(evaluate(*u,charts,s,rational=True),dtype=object)
    J=[]
    for i in [0,1]:
        xs=[arb_series([x,arb(i==j)],prec=2) for j,x in enumerate(u)]
        vals=evaluate(*xs,charts,s,rational=True)
        J.append([x[1] for x in vals])
    return F,arb_mat([[J[0][0],J[1][0]],[J[0][1],J[1][1]]])
def prove(seed,c,s,powers=(30,36,42,48,55)):
    z=list(map(arb,seed))
    try:
        for k in range(5):
            V,J=jq(z,c,s);w=J.solve(arb_mat(2,1,list(V)));z=[(a-w[i,0]).mid() for i,a in enumerate(z)]
        V,J=jq(z,c,s);D=J.inv();D=arb_mat([[D[i,j].mid() for j in range(2)] for i in range(2)])
        if not abs(D.det())>0:return
        for power in powers:
            rad=arb((1,-power));xx=[q+arb(0,rad) for q in z];_,J1=jq(xx,c,s);K=arb_mat([[1,0],[0,1]])-D*J1
            bound=max(sum(abs(K[i,j]) for j in range(2)) for i in range(2))
            off=D*arb_mat(2,1,list(V))
            if bound<1 and max(abs(off[i,0]) for i in range(2))+rad*bound<rad and abs(J1.det())>0:
                return dict(center=[str(x) for x in z],radius_power=power,contraction=str(bound),determinant=str(J1.det()))
    except (ValueError,ZeroDivisionError):return

def main(a):
    raw=a.input.read_bytes();model=recognize(json.loads(raw)['faces']);assert model
    begin=monotonic();roots={};tries=0
    while tries<a.starts:
        for z,c,s in proposals(min(20000,a.starts-tries),a.seed+tries):
            key=(tuple(c),tuple(s),*np.round(z,7))
            if key not in roots:roots[key]={'proposal':z,'charts':c,'signs':s}
        tries+=min(20000,a.starts-tries)
    numeric=monotonic()-begin;count=0
    for q in roots.values():
        pr=prove(q['proposal'],q['charts'],q['signs']);q['local_isolation']=pr
        if pr:count+=1
    data=dict(scope='Local signed zero controls of this pair of necessary arm equations. Every result must be reconstructed and tested for C50. No global completeness from starts.',faces_sha256=digest(raw),starts=tries,
              model=model[0],distinct_signed_proposals=len(roots),isolated=count,numerical_seconds=numeric,total_seconds=monotonic()-begin,roots=list(roots.values()))
    with a.out.open('x') as f:json.dump(data,f)
    print(tries,len(roots),count,numeric,monotonic()-begin)
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('input',type=Path);p.add_argument('out',type=Path);p.add_argument('--starts',type=int,default=200000);p.add_argument('--seed',type=int,default=5122)
    with ctx.workprec(160):main(p.parse_args())
