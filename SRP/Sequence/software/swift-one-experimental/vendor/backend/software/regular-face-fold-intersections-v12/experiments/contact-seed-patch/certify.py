"""Directed real local-independence witness for the two-contact curves."""
from itertools import permutations
from math import prod
from pathlib import Path
import json
import two_contacts as tc
import numpy as np
from flint import arb, arb_mat, ctx
from two_contacts import model,find_real,BARS,CENTERS,FRAMEWORK

class Jet:
    def __init__(self,val,der=None):
        self.val=val if isinstance(val,arb) else arb(val)
        self.der=(arb(0),)*8 if der is None else tuple(der)
    def __add__(self,b):
        if not isinstance(b,Jet):return Jet(self.val+b,self.der)
        return Jet(self.val+b.val,[a+c for a,c in zip(self.der,b.der)])
    __radd__=__add__
    def __neg__(self):return Jet(-self.val,[-a for a in self.der])
    def __sub__(self,b):return self+(-b)
    def __rsub__(self,b):return b+(-self)
    def __mul__(self,b):
        if not isinstance(b,Jet):return Jet(self.val*b,[a*b for a in self.der])
        return Jet(self.val*b.val,[a*b.val+c*self.val for a,c in zip(self.der,b.der)])
    __rmul__=__mul__
    def __truediv__(self,b):
        if not isinstance(b,Jet):return Jet(self.val/b,[a/b for a in self.der])
        value=self.val/b.val
        return Jet(value,[(a-value*c)/b.val for a,c in zip(self.der,b.der)])
    def __rtruediv__(self,b):
        value=b/self.val
        return Jet(value,[-value*d/self.val for d in self.der])
    def __pow__(self,n):
        if n==2:return self*self
        raise ValueError(n)

def jets(values):
    xs=[Jet(v,[arb(i==j) for j in range(8)]) for i,v in enumerate(values)]
    return model(xs,True)

def submatrix(J,rows,cols):
    return arb_mat([[J[r,c] for c in cols] for r in rows])

def cert(center):
    ctx.prec=160
    center=[arb(float(x)) for x in center]
    radius=arb(2)**-35
    x=[v+arb(0,radius) if i<6 else v for i,v in enumerate(center)]
    y0=jets(center);y=jets(x)
    J=arb_mat([r.der for r in y])
    L=submatrix(J,range(6),range(6));M=submatrix(arb_mat([r.der for r in y0]),range(6),range(6))
    # Approximate inverse with exact binary64 entries, used as a fixed preconditioner.
    R=arb_mat([[arb(float(s)) for s in row] for row in M.inv().tolist()])
    I=arb_mat([[arb(int(i==j)) for j in range(6)] for i in range(6)])
    E=I-R*L
    residual=R*arb_mat([[r.val] for r in y0[:6]])
    row_norms=[sum(abs(E[i,j]) for j in range(6)) for i in range(6)]
    image_bounds=[abs(residual[i,0])+radius*row_norms[i] for i in range(6)]
    assert all(q<1 for q in row_norms) and all(q<radius for q in image_bounds) and not R.det().contains(0)
    k=max(q.upper() for q in row_norms);image_bound=max(q.upper() for q in image_bounds)
    # Determinant of the effective two-by-two derivative after solving the six pose equations.
    dlocal=J.det()/L.det()
    assert not dlocal.contains(0)
    return dict(seed_edges=tc.FRAMEWORK["seed_edges"],seed_values=[0.5,0.5],
                motion_variables='three Cayley rotation parameters and translation',
                motion_center=[str(v) for v in center[:6]],radius=str(radius),
                contraction_norm=str(k),krawczyk_image_radius=str(image_bound),
                pose_jacobian_det=str(L.det()),full_jacobian_det=str(J.det()),
                effective_jacobian_det=str(dlocal),closure_ranges=[str(r.val) for r in y[6:]],
                interpatch_bars=tc.BARS,unit_sphere_centers=tc.CENTERS,
                scope='real local analytic assembly sheet; no global norm, root, or C39 coverage claim')
if __name__=='__main__':
    tc.use_default()
    result=cert(find_real(.5,.5))
    out=Path(__file__).resolve().parent/'witness.json'
    out.write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result,indent=2))
