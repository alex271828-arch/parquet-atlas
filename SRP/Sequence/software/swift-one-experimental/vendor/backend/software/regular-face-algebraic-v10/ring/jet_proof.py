"""Characteristic-zero tangent tests at the two projective uniform rings."""
from itertools import combinations
import sympy as sp
from sympy.polys.matrices import DomainMatrix


def exact_jets():
    phi=(1+sp.sqrt(5))/2
    field=sp.QQ.algebraic_field(phi); p=field.from_sympy(phi); C=(p+2)/field.convert(4)
    zero=field.zero;one=field.one;half=field.convert(sp.Rational(1,2))
    def quat(A,B):
        w,x,y,z=A; W,X,Y,Z=B
        return (w*W-C*x*X-y*Y-C*z*Z,w*X+x*W+y*Z-z*Y,
                w*Y+y*W+C*(z*X-x*Z),w*Z+z*W+x*Y-y*X)
    def mul(A,B):
        a=quat(A[4:],B[:4]);b=quat(A[:4],B[4:])
        return quat(A[:4],B[:4])+tuple(x+y for x,y in zip(a,b))
    def conj(A):return tuple(v if j%4==0 else -v for j,v in enumerate(A))
    identity=(one,zero,zero,zero,zero,zero,zero,zero)
    G=(zero,-(p-1)*half,C,zero,zero,zero,zero,p*half)
    hs=[(one,zero,p,zero),(zero,zero,zero,2*one),(3*C,zero,-3*C*p,zero)]
    factors=[mul(G,n+(zero,)*4) for n in hs]
    def column(powers):
        cycle=[factors[j] for j in powers]; out=[]
        for _ in range(5):
            for k in range(1,5):
                A=B=identity
                for v in cycle[:k]:A=mul(A,v)
                for v in cycle[k:]:B=mul(B,v)
                B=conj(B)
                out.extend(A[i]*B[j]-A[j]*B[i] for i,j in combinations(range(8),2))
            cycle=cycle[1:]+cycle[:1]
        A=identity
        for v in cycle:A=mul(A,v)
        out.extend(A[j] for j in (1,2,3,5,6,7))
        return out
    result=[]
    for corner in (0,2):
        if any(column([corner]*5)):raise ArithmeticError('Uniform pose fails ring closure')
        derivatives=[]
        for i in range(5):
            powers=[corner]*5;powers[i]=1;derivatives.append(column(powers))
        rows=list(map(list,zip(*derivatives)))
        jac=DomainMatrix(rows,(len(rows),5),field)
        directions=jac.nullspace().to_list()
        if len(directions)!=2:raise ArithmeticError('Expected exactly two first-order tangent directions')
        if any(sum((a*b for a,b in zip(row,vec)),zero) for row in rows for vec in directions):
            raise ArithmeticError('Exact tangent vector fails a defining equation')
        result.append(dict(corner='s=0 for all joints' if corner else 't=0 for all joints',
                           defining_equations=len(rows),jacobian_rank=5-len(directions),
                           tangent_basis=[[str(field.to_sympy(x)) for x in vec] for vec in directions]))
    return result
