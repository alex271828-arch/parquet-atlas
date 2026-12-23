"""Exact one-sided witness that the two-fold domain lies on a proper algebraic curve."""
import math
from pathlib import Path
from time import monotonic
import json

import sympy as sp
from fold_circuit import compile_circuit


class Tower:
    """The commutative algebra obtained by adjoining h_i with h_i^2 = d_i."""
    def __init__(self,p):
        self.p = p
        self.rad = {}

    def degree(self,x):
        return 0 if isinstance(x,int) else x[0]

    def parts(self,x,k):
        return x[1:] if self.degree(x)==k else (x,0)

    def pack(self,k,a,b):
        return (k,a,b) if b else a

    def plus(self,x,y):
        if not x: return y
        if not y: return x
        k=max(self.degree(x),self.degree(y))
        if not k: return (x+y)%self.p
        a,b=self.parts(x,k); c,d=self.parts(y,k)
        return self.pack(k,self.plus(a,c),self.plus(b,d))

    def neg(self,x):
        if isinstance(x,int): return (-x)%self.p
        return self.pack(x[0],self.neg(x[1]),self.neg(x[2]))

    def minus(self,x,y):
        return self.plus(x,self.neg(y))

    def mul(self,x,y):
        if not x or not y: return 0
        if x==1: return y
        if y==1: return x
        k=max(self.degree(x),self.degree(y))
        if not k: return (x*y)%self.p
        a,b=self.parts(x,k); c,d=self.parts(y,k)
        return self.pack(k,self.plus(self.mul(a,c),self.mul(self.rad[k],self.mul(b,d))),
                         self.plus(self.mul(a,d),self.mul(b,c)))

    def down(self,k,x):
        a,b=self.parts(x,k)
        return self.minus(self.mul(a,a),self.mul(self.rad[k],self.mul(b,b)))

    def inv(self,x):
        if not x: raise ZeroDivisionError
        if isinstance(x,int): return pow(x,-1,self.p)
        k,a,b=x
        scale=self.inv(self.down(k,x))
        return self.pack(k,self.mul(a,scale),self.neg(self.mul(b,scale)))

    def norm(self,k,x):
        for level in range(k,0,-1): x=self.down(level,x)
        return x


def constants(sizes,p):
    conductor=math.lcm(4,*(2*n for n in sizes))
    if (p-1)%conductor:
        raise ValueError('Prime must split in the joint polygon coefficient field')
    root=pow(int(sp.primitive_root(p)),(p-1)//conductor,p)
    def cosine(j):
        return ((pow(root,j,p)+pow(root,-j,p))*pow(2,-1,p))%p
    values={}
    for n in sizes:
        j=conductor//(2*n)
        values[f'corner_{n}'] = (cosine(j)*pow(cosine(conductor//4-j),-1,p))%p
    return conductor,root,values


def fiber(p_model,sizes,seed_values,prime, *, modulus=None):
    c=p_model.c
    conductor,root,field=constants(sizes,prime)
    mod=modulus or prime
    field.update({f'seed{i}':x%mod for i,x in enumerate(seed_values)})
    t=Tower(mod)
    lift_names={row['name']:i+1 for i,row in enumerate(p_model.lift_inputs)}
    # Find the defining square of each signed determinant variable.
    rad_for_node={}
    for op,a,b in c.assertions:
        na=c.nodes[a]
        if op=='=' and na[0]=='*' and na[1]==na[2]:
            source=c.nodes[na[1]]
            if source[0]=='var' and source[1] in lift_names:
                rad_for_node[a]=(lift_names[source[1]],b)
    values=[]
    for i,(op,*args) in enumerate(c.nodes):
        if i in rad_for_node:
            level,j=rad_for_node[i]
            t.rad[level]=values[j]
        if op=='int': x=args[0]%mod
        elif op=='var':
            name=args[0]
            x=(lift_names[name],0,1) if name in lift_names else field[name]
        else:
            a,b=(values[k] for k in args)
            if op=='+': x=t.plus(a,b)
            if op=='-': x=t.minus(a,b)
            if op=='*': x=t.mul(a,b)
            if op=='/': x=t.mul(a,t.inv(b))
        values.append(x)
    norms=[]
    for v,a,b in p_model.compatibility:
        # The residual of an earlier test is measured in its own algebra.
        # Lift variables are created before their first arithmetic operation.
        # Recover the prefix from the number of three-fan steps before vertex v.
        depth=sum(kk==3 for vv,kk in p_model.processed[:next(j for j,(vv,kk) in enumerate(p_model.processed) if vv==v)])
        norms.append(t.norm(depth,t.minus(values[a],values[b])))
    v=p_model.compatibility[0][0]
    return dict(prime=prime,seed_values=list(seed_values),conductor=conductor,root_of_unity=root,
                residue_of_compatibility_norm=norms[0],residues=norms,vertex=v,lift_count=len(lift_names),
                specialized_algebra_dimension=2**len(lift_names))



def prove_curve(faces):
    start=monotonic()
    model,summary=compile_circuit(faces,compatibility_limit=1)
    sizes=set(map(len,faces))
    if model is None or len(model.seed)!=2 or len(model.compatibility)!=1:
        return dict(proved=False,reason='no two-seed prefix terminating at a two-fan compatibility')
    conductor=math.lcm(4,*(2*n for n in sizes))
    p=65521
    while (p-1)%conductor: p=int(sp.nextprime(p))
    for seed in ((2,3),(3,4),(4,7),(5,11),(7,13)):
        try:
            result=fiber(model,sizes,seed,p)
        except ZeroDivisionError:
            continue
        if result['residue_of_compatibility_norm']:
            return dict(proved=True,seeds=model.seed,**result,seconds=monotonic()-start)
    return dict(proved=False,reason='these specializations gave no witness',seconds=monotonic()-start)

def prove_independence(faces, maximum_lifts=8):
    """Check at one modular specialization that two characteristic-zero norms have independent differentials."""
    start=monotonic()
    model,s=compile_circuit(faces,compatibility_limit=2)
    if (model is None or len(model.seed)!=2 or len(model.compatibility)!=2
            or len(model.lift_inputs)>maximum_lifts):
        return dict(proved=False,reason='two two-fan residuals within the configured lift budget are required')
    sizes=set(map(len,faces))
    p=65521
    conductor=math.lcm(4,*(2*n for n in sizes))
    while (p-1)%conductor:p=int(sp.nextprime(p))
    for a,b in ((2,3),(3,4),(4,7)):
        try:
            base=fiber(model,sizes,(a,b),p,modulus=p*p)['residues']
            dx=fiber(model,sizes,(a+p,b),p,modulus=p*p)['residues']
            dy=fiber(model,sizes,(a,b+p),p,modulus=p*p)['residues']
        except (ZeroDivisionError,ValueError):
            continue
        assert all((x-y)%p==0 for x,y in zip(base*2,dx+dy))
        gradient=[[((x-h)//p)%p,((y-h)//p)%p] for x,y,h in zip(dx,dy,base)]
        det=(gradient[0][0]*gradient[1][1]-gradient[1][0]*gradient[0][1])%p
        if det:
            return dict(proved=True,seed_edges=model.seed,seed_values=[a,b],prime=p,
                        vertices=[v for v,_,_ in model.compatibility],
                        compatibility_norms=[x%p for x in base],jacobian_mod_p=gradient,
                        determinant_mod_p=det,seconds=monotonic()-start,
                        implication='Independent rational norm equations. Their regular common zeros are isolated. Common components of the zero fiber can lie on the Jacobian and denominator locus.')
    return dict(proved=False,reason='no nonzero determinant in these specializations',seconds=monotonic()-start)



if __name__=='__main__':
    import argparse
    from fold_circuit import OUTPUTS
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--case',type=int,required=True)
    parser.add_argument('--independence',action='store_true')
    args=parser.parse_args()
    data=json.loads((OUTPUTS/'srp-census-realizer-v12/inputs/pass81-candidates.jsonl').read_text().splitlines()[args.case-1])
    print(json.dumps((prove_independence if args.independence else prove_curve)(data['faces']),indent=2))
