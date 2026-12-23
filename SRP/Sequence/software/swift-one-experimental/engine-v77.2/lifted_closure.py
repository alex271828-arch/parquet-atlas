"""Research: outward contraction of a complete implicit quadratic closure.

The caller supplies a covering coordinate box. No parameter derivative, square
root choice, or division by a moving geometric determinant occurs here.
Every zero in the input box remains in the returned box. An unresolved box is
never accepted as a realization. Numerical QR/inversion only chooses a fixed
dyadic preconditioner; all exclusion/uniqueness decisions use Arb arithmetic.
"""
from pathlib import Path
import os,sys,time,re
import numpy as np
from scipy.linalg import qr
from flint import arb,arb_mat
import sympy as S

import runtime,input_field_compiler as compiler,native_planning,constant_rows
from interval_linear_contract import contract as linear_contract
from radius_box_propagation import RadiusBoxes, InconsistentBalls


def scalar(expr):
    expr=S.sympify(expr)
    if expr.is_Rational:return arb(int(expr.p))/int(expr.q)
    if expr.is_Add:return sum((scalar(x)for x in expr.args),arb(0))
    if expr.is_Mul:
        out=arb(1)
        for x in expr.args:out*=scalar(x)
        return out
    if expr.is_Pow:
        base,power=expr.args
        if power==S.Rational(1,2):return scalar(base).sqrt()
        if power.is_Integer:
            n=int(power);out=arb(1);b=scalar(base)
            for _ in range(abs(n)):out*=b
            return out if n>=0 else 1/out
    if expr.func in(S.cos,S.sin)and(expr.args[0]/S.pi).is_Rational:
        q=scalar(expr.args[0]/S.pi)
        return q.cos_pi()if expr.func==S.cos else q.sin_pi()
    raise ValueError('Unsupported exact coefficient: '+str(expr))


class Closure:
    def __init__(self,faces,base,stars=()):
        self.faces=faces;start=time.monotonic()
        choices=native_planning.select(faces)['candidates']
        selection=next(c for c in choices if c['base_face']==base and not c['remaining_steps'])
        plan=selection['plan'];cut=selection['cut']
        block=compiler.compile_local(faces,plan,cut['segment_index'],cut['stage'],source_sha256='0'*64)
        R=block.backend.R
        for center,neighbors in stars:
            a,b,c,d=neighbors;p=block.points;v=p[center]
            u=[p[a][i]+p[c][i]-2*v[i]for i in range(3)]
            w=[p[b][i]+p[d][i]-2*v[i]for i in range(3)]
            for i in range(3):block.backend.equation(u[(i+1)%3]*w[(i+2)%3]-u[(i+2)%3]*w[(i+1)%3],'proper_star',{})
        system=block.coefficient_system()
        reduced=constant_rows.affine_reduce(system['equations'],R,system['points'])
        if reduced['inconsistent']:raise ValueError('Inconsistent input closure')
        active=reduced['active'];self.n=len(active);self.block=block
        self.active=active;self.variables=[];self.scale=scalar(block.metadata['euclidean_scale'][1])
        for i in active:
            ordinal,axis=map(int,re.fullmatch(r'v(\d+)_(\d+)',str(R.symbols[i])).groups())
            assert block.metadata['events'][ordinal]['kind']in('circle','sphere')
            self.variables.append((block.metadata['events'][ordinal]['vertex'],axis))
        coefficient_cache={}
        def convert(c):
            if c not in coefficient_cache:coefficient_cache[c]=scalar(R.domain.to_sympy(c))
            return coefficient_cache[c]
        def polynomial(p):
            row=[]
            for m,c in p.items():
                assert all(m[i]==0 for i in range(R.ngens)if i not in active)
                ids=tuple(j for j,i in enumerate(active)for _ in range(m[i]))
                assert len(ids)<=2
                row.append((ids,convert(c)))
            return row
        self.rows=[polynomial(p)for p in reduced['equations']]
        self.point_rows={v:[polynomial(p)for p in point]for v,point in reduced['points'].items()}
        self.preparation_seconds=time.monotonic()-start

    def point_box(self,points):
        return [points[v][i]/self.scale if i==1 else points[v][i]for v,i in self.variables]

    def values(self,x):
        out=[]
        for row in self.rows:
            total=arb(0)
            for ids,c in row:
                value=c
                for j in ids:value*=x[j]
                total+=value
            out.append(total)
        return out

    def points(self,x):
        out={}
        for v,rows in self.point_rows.items():
            point=[]
            for axis,row in enumerate(rows):
                total=arb(0)
                for ids,c in row:
                    term=c
                    for j in ids:term*=x[j]
                    total+=term
                point.append(total*self.scale if axis==1 else total)
            out[v]=tuple(point)
        return out

    def jacobian(self,x):
        out=[]
        for row in self.rows:
            derivative=[arb(0)for _ in range(self.n)]
            for ids,c in row:
                if len(ids)==1:derivative[ids[0]]+=c
                elif len(ids)==2:
                    i,j=ids;derivative[i]+=c*x[j];derivative[j]+=c*x[i]
            out.append(derivative)
        return out

    def contract(self,box,iterations=3,uniqueness=False,least_squares=True,left_null=True):
        x=list(box);changed=False;selected=None;contraction=None
        if len(x)!=self.n or any(not v.is_finite()for v in x):return dict(excluded=False,reason='nonfinite',box=x)
        for iteration in range(iterations):
            values=self.values(x)
            if any(not v.contains(0)for v in values):return dict(excluded=True,reason='polynomial_range',iterations=iteration)
            J=self.jacobian(x)
            numeric=np.asarray([[float(v.mid())for v in row]for row in J])
            if not np.isfinite(numeric).all():break
            mid=[v.mid()for v in x];delta=arb_mat([[v-m]for v,m in zip(x,mid)]);center=self.values(mid)
            if left_null and len(self.rows)>self.n:
                # Necessary constant linear combinations with almost-zero
                # linear part expose the overdetermined closing equations.
                # Quadratic F has the EXACT centered Taylor identity below.
                U,_,_=np.linalg.svd(numeric,full_matrices=True)
                L=arb_mat([[arb(float(v))for v in row]for row in U[:,self.n:].T])
                JM=arb_mat(self.jacobian(mid));JX=arb_mat(J)
                remainder=L*arb_mat([[v]for v in center])+(L*JM)*delta+(L*(JX-JM))*delta/2
                if any(not remainder[i,0].contains(0)for i in range(len(self.rows)-self.n)):
                    return dict(excluded=True,reason='left_null_quadratic',iterations=iteration+1)
            selected=list(range(len(self.rows)))if least_squares else list(map(int,qr(numeric.T,pivoting=True,mode='economic')[2][:self.n]))
            try:inverse=np.linalg.pinv(numeric)if least_squares else np.linalg.inv(numeric[selected,:])
            except np.linalg.LinAlgError:break
            if not np.isfinite(inverse).all():break
            C=arb_mat([[arb(float(v))for v in row]for row in inverse])
            jac=arb_mat([J[i]for i in selected]);A=C*jac;error=arb_mat(np.eye(self.n,dtype=int).tolist())-A
            if any(not error[i,j].is_finite()for i in range(self.n)for j in range(self.n)):break
            b=-C*arb_mat([[center[i]]for i in selected])
            linear=linear_contract(A,b,[delta[i,0]for i in range(self.n)])
            if linear['excluded']:return dict(excluded=True,reason='interval_linear_disjoint',iterations=iteration+1)
            delta=arb_mat([[v]for v in linear['delta']])
            newton=arb_mat([[m]for m in mid])+b+error*delta
            new=[]
            try:
                for i,v in enumerate(x):
                    retained,_=RadiusBoxes.intersection(v,mid[i]+delta[i,0])
                    retained,_=RadiusBoxes.intersection(retained,newton[i,0])
                    new.append(retained)
            except InconsistentBalls:return dict(excluded=True,reason='krawczyk_disjoint',iterations=iteration+1)
            if uniqueness:
                norms=[sum((error[i,j].abs_upper()for j in range(self.n)),arb(0))for i in range(self.n)]
                if all(v<1 for v in norms):
                    contraction=max(float(v.upper())for v in norms)
                    # Earlier intersections retained every zero of the input
                    # box; uniqueness in the contracted box proves uniqueness
                    # in that input box as well.
                    return dict(excluded=False,box=new,unique_in_input=True,contraction=contraction,rows=selected,iterations=iteration+1)
            old_width=sum(float(v.rad())for v in x);new_width=sum(float(v.rad())for v in new)
            if new_width<old_width*.95:changed=True;x=new
            else:x=new;break
        return dict(excluded=False,box=x,contracted=changed,iterations=iteration+1,rows=selected)
