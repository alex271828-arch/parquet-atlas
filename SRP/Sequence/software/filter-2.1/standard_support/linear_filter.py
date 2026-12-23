"""Numerically propose, rigorously verify a bounded linear metric contradiction."""
from .linear_probe import np,build,finite
from .certificates import verify_linear,fingerprint,T
from itertools import combinations
import time


def check(faces):
    start=time.monotonic()
    A,B,C,b,eq,pairs=build(faces)
    x=np.linalg.lstsq(C,b,rcond=1e-10)[0]
    residual=finite(C@x-b)
    magnitude=float(np.max(abs(residual)))
    if magnitude<1e-6:return dict(excluded=False,residual=magnitude,seconds=time.monotonic()-start)
    residual/=max(abs(residual))
    lam=[int(round(float(v)*T)) for v in residual]
    n=B.shape[0];M=np.zeros((n,n))
    for coefficient,(fi,i,j) in zip(lam,eq):
        u,v=faces[fi][i]-1,faces[fi][j]-1
        for a,c,sgn in ((u,u,1),(v,v,1),(u,v,-1),(v,u,-1)):
            if a>=0 and c>=0:M[a,c]+=sgn*coefficient/T
    inv=np.linalg.pinv(A,rcond=1e-11)
    Y=finite(inv.T@M@(np.eye(n)-.5*inv@A))
    weights=[[int(round(float(v)*T)) for v in row] for row in Y]
    certificate=dict(format='bounded-linear-metric-1',input_sha256=fingerprint(faces),lambda_=lam,Y=weights)
    certificate['lambda']=certificate.pop('lambda_')
    verified=verify_linear(faces,certificate)
    return dict(excluded=verified is not None,residual=magnitude,seconds=time.monotonic()-start,
                certificate=certificate if verified else None,verification=verified)


