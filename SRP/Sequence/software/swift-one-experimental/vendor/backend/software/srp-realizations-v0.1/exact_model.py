"""Exact affine and Gram equations over a specified real number field."""
from functools import lru_cache
from itertools import combinations,combinations_with_replacement
from pathlib import Path
import time,json,hashlib
import sympy as sp
from flint import fmpq,fmpq_poly

class Field:
    def __init__(self,sizes):
        sizes=tuple(sorted(set(sizes)))
        roots=[2*sp.cos(2*sp.pi/n) for n in sizes if n not in (3,4,6)]
        self.K=sp.QQ.algebraic_field(*roots) if roots else None
        self.mod=fmpq_poly([fmpq(str(x)) for x in reversed(self.K.mod.to_list())]) if self.K else None
        self.degree=self.mod.degree() if self.mod is not None else 1
        self.zero=fmpq_poly([]);self.one=fmpq_poly([1]);self.u={}
        for n in sizes:
            expr=2*sp.cos(2*sp.pi/n)
            self.u[n]=fmpq_poly([fmpq(str(x)) for x in reversed(self.K.from_sympy(expr).to_list())]) if self.K else fmpq_poly([fmpq(str(expr))])
        self.sizes=sizes
    def reduce(self,p):return p%self.mod if self.mod is not None and p.degree()>=self.degree else p
    def mul(self,a,b):return self.reduce(a*b)
    def inv(self,a):
        if not a:raise ZeroDivisionError
        if a.degree()==0:return fmpq_poly([1/a[0]])
        g,s,_=a.xgcd(self.mod)
        assert g==1
        return self.reduce(s)
    def div(self,a,b):return self.mul(a,self.inv(b))
    def serial(self,a):return [str(x) for x in a.coeffs()]
    @lru_cache(None)
    def chord(self,n,k):
        k=min(k%n,(-k)%n)
        if k==0:return self.zero
        if k==1:return self.one
        prev,current=self.one*2,self.u[n]
        for _ in range(2,k+1):prev,current=current,self.mul(self.u[n],current)-prev
        return self.div(self.one*2-current,self.one*2-self.u[n])
    def descriptor(self):
        return dict(sizes=self.sizes,degree=self.degree,primitive=str(self.K.ext.as_expr()) if self.K else 'rational',
                    polynomial=self.serial(self.mod) if self.mod is not None else None,
                    embedding=float(self.K.ext.as_expr().evalf()) if self.K else None,
                    embedding_definition='primitive is the displayed sum of real cosine constants, each with its usual real value')

@lru_cache(None)
def get_field(sizes):return Field(sizes)

def echelon(rows,F,deadline=float('inf')):
    pivots={}
    for raw in rows:
        if time.monotonic()>deadline:raise TimeoutError('exact elimination budget')
        row={k:v for k,v in raw.items() if v}
        for p,r in sorted(pivots.items()):
            if p not in row:continue
            scale=row.pop(p)
            for k,value in r.items():
                if k==p:continue
                v=row.get(k,F.zero)-F.mul(scale,value)
                if v:row[k]=v
                else:row.pop(k,None)
        if row:
            p=min(row);inv=F.inv(row[p]);pivots[p]={k:F.mul(v,inv) for k,v in row.items()}
    return pivots

def build(faces,seconds=60):
    started=time.monotonic();deadline=started+seconds
    sizes=tuple(sorted(set(map(len,faces))));F=get_field(sizes);n=1+max(v for f in faces for v in f)
    affine=[]
    for face in faces:
        a=F.one+F.u[len(face)]
        for i in range(len(face)-3):
            row={}
            for v,c in zip(face[i:i+4],(-F.one,a,-a,F.one)):
                if v:row[v-1]=c
            affine.append(row)
    pivots=echelon(affine,F,deadline);free=[v for v in range(n-1) if v not in pivots];d=len(free)
    basis=[[F.zero]*d for _ in range(n)]
    for j,v in enumerate(free):basis[v+1][j]=F.one
    for v,row in sorted(pivots.items(),reverse=True):
        for j in range(d):basis[v+1][j]=-sum((F.mul(c,basis[u+1][j]) for u,c in row.items() if u!=v),F.zero)
    pairs=list(combinations_with_replacement(range(d),2));metric=[]
    seen=set()
    for face in faces:
        for i,j in combinations(range(len(face)),2):
            u,v=sorted((face[i],face[j]));value=F.chord(len(face),j-i)
            signature=(u,v,tuple(value.coeffs()))
            if signature in seen:continue
            seen.add(signature)
            delta=[a-b for a,b in zip(basis[u],basis[v])]
            row={k:F.mul(delta[a],delta[b])*(1 if a==b else 2) for k,(a,b) in enumerate(pairs)}
            row[len(pairs)]=-value;metric.append(row)
    equations=echelon(metric,F,deadline)
    inconsistent=len(pairs) in equations
    rank=len(equations)-int(inconsistent)
    result=dict(schema='srp-exact-reduced-metric-v1',field=F.descriptor(),vertex_count=n,affine_dimension=d,
                gram_variable_count=len(pairs),metric_linear_rank=rank,gram_free_parameters=len(pairs)-rank,
                linear_inconsistent=inconsistent,affine_free_vertices=[v+1 for v in free],gram_pairs=pairs,
                basis=[[F.serial(x) for x in row] for row in basis],
                metric_echelon={str(p):{str(k):F.serial(v) for k,v in row.items()} for p,row in equations.items()},
                seconds=time.monotonic()-started,
                scope='exact linear metric equations; free parameters are NOT the dimension of the rank-three realization space')
    return result

if __name__=='__main__':
    import argparse
    p=argparse.ArgumentParser();p.add_argument('input');p.add_argument('--count',type=int,default=10);a=p.parse_args()
    rows=[json.loads(s) for s in open(a.input)]
    for i in sorted(set(k*(len(rows)-1)//max(1,a.count-1) for k in range(a.count))):
        r=build(rows[i]['faces']);print(i,{k:r[k] for k in ('affine_dimension','gram_variable_count','metric_linear_rank','gram_free_parameters','seconds')},flush=True)
