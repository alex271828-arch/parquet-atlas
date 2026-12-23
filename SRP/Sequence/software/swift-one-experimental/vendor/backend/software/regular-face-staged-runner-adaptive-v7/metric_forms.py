"""Generate alternative distance formulas using exact affine dependencies.

For sum(c_i)=0, |sum(c_i P_i)|² = -sum_{i<j} c_i c_j |P_i-P_j|².
Only established constructor metrics may replace the basis distances.
"""
import itertools
import sympy as s
from functools import lru_cache


SPECIALIZED_POLYGON_SIZES=frozenset((3,4,5,6,10))


def constant_interval(expr):
    """Outward enclosure of the exact constants used by polygon formulas."""
    from fractions import Fraction
    from runner import I,cosine,pi_interval
    def evaluate(x):
        if x.is_Rational:return I(Fraction(int(x.p),int(x.q)))
        if x.func in (s.cos,s.sin):
            angle=s.cancel(x.args[0]/s.pi)
            if not angle.is_Rational:raise ValueError('Expected a rational multiple of pi')
            q=Fraction(int(angle.p),int(angle.q))
            if x.func==s.sin:q=Fraction(1,2)-q
            # Period reduction is exact and keeps the Taylor enclosure short.
            q%=2
            if q>1:q=2-q
            if q==0:return I(1)
            if q==1:return I(-1)
            if q==Fraction(1,2):return I(0)
            return cosine(q*pi_interval())
        if x.func==s.Add:return sum((evaluate(a) for a in x.args),I(0))
        if x.func==s.Mul:
            result=I(1)
            for a in x.args:result=result*evaluate(a)
            return result
        if x.func==s.Pow:
            a,b=x.args
            if b==s.Rational(1,2):return evaluate(a).sqrt()
            if b.is_Integer and abs(b)<=16:
                result=I(1)
                for _ in range(abs(int(b))):result=result*evaluate(a)
                return I(1)/result if b<0 else result
        raise ValueError('Unsupported exact constant')
    return evaluate(s.sympify(expr))


@lru_cache(None)
def constant_cpp(expr):
    from reduced_compile import bound
    return 'J(I'+bound(constant_interval(expr))+')'


@lru_cache(None)
def algebraic_weights(n,positions):
    """Compute affine weights in the polygon's exact real number field.

    Expanding trigonometric quotients and asking simplify() to recognize their
    identities is unreliable for heptagons. Field arithmetic reduces by the
    minimal polynomial at every operation instead.
    """
    from sympy.polys.matrices import DomainMatrix
    generator=2*s.cos(2*s.pi/n)
    field=s.QQ.algebraic_field(generator);c=field.from_sympy(generator)
    recurrence=field.one+c
    # (1-cos(4*pi/n))/(1-cos(2*pi/n)) = 2+2*cos(2*pi/n).
    points=[[field.zero,field.zero,field.one],
            [field.one,field.zero,field.one],
            [(field(2)+c)/field(2),field.one,field.one]]
    for _ in range(3,n):
        points.append([recurrence*points[-1][j]-recurrence*points[-2][j]+points[-3][j]
                       for j in range(3)])
    matrix=DomainMatrix([[points[i][j] for i in positions] for j in range(3)],(3,3),field)
    inverse=matrix.inv().to_list()
    return tuple(tuple(field.to_sympy(sum((inverse[i][j]*point[j] for j in range(3)),field.zero))
                       for i in range(3)) for point in points)


def weights(face, refs):
    n=len(face)
    if n not in SPECIALIZED_POLYGON_SIZES:
        coefficients=algebraic_weights(n,tuple(face.index(v) for v in refs))
        return {v:list(coefficients[i]) for i,v in enumerate(face)}
    rec=1+2*s.cos(2*s.pi/n)
    ds=(1-s.cos(4*s.pi/n))/(1-s.cos(2*s.pi/n))
    points=[s.Matrix([0,0,1]),s.Matrix([1,0,1]),s.Matrix([ds/2,1,1])]
    for i in range(3,n):
        p=rec*points[-1]-rec*points[-2]+points[-3]
        points.append(s.simplify(p))
    inverse=s.Matrix.hstack(*(points[face.index(v)] for v in refs)).inv()
    return {v:[s.simplify(x) for x in inverse*points[i]] for i,v in enumerate(face)}


def generate(data,program,constant_fold=False,compact=False):
    known=[program['seed']['center']]+program['seed']['rays']
    reps={v:{v:s.Integer(1)} for v in known};taus={};audit=[]
    for i,op in enumerate(program['operations']):
        v=op['vertex'];cs=op['centers']
        if op['kind']==2:reps[v]={v:s.Integer(1)};continue
        if op['kind']==0:
            face=next(f for f in data['faces'] if set(cs+[v])<=set(f))
            coeff=weights(face,cs)[v]
        else:
            t=s.Symbol('t'+str(i));taus[t]=i
            coeff=[2-2*t,-1,t,t]
        rep={}
        for c,weight in zip(cs,coeff):
            for b,w in reps[c].items():rep[b]=rep.get(b,0)+weight*w
        rep={b:s.expand(w) for b,w in rep.items() if s.simplify(w)!=0}
        assert s.simplify(sum(rep.values())-1)==0
        reps[v]=rep
    requested=set()
    for op in program['operations']:
        cs=op['centers']
        if op['kind']==1:requested.add(tuple(sorted(cs[2:])))
        if op['kind']==2:requested.update(itertools.combinations(sorted(cs),2))
    for stage in program['stages']:
        requested.update(tuple(row[:2]) for row in stage['residuals'])
        for v,cs,rs in stage['four']:requested.update(itertools.combinations(sorted(cs),2))
    def cpp(x):
        if constant_fold and not x.free_symbols:return constant_cpp(x)
        if x.func in (s.cos,s.sin):return constant_cpp(x)
        if x in taus:return 'p.tau['+str(taus[x])+']'
        if x.is_Integer:return 'J(C('+str(x)+'))'
        if x.is_Rational:return '(J(C('+str(x.p)+'))/C('+str(x.q)+'))'
        if x.func==s.Add:return '('+'+'.join(cpp(a) for a in x.args)+')'
        if x.func==s.Mul:return '('+'*'.join(cpp(a) for a in x.args)+')'
        if x.func==s.Pow:
            a,b=x.args
            if b==s.Rational(1,2):return 'rootI('+cpp(a)+')'
            if b==2:return 'sq('+cpp(a)+')'
            if b.is_Integer and 0<=b<=8:return '('+'*'.join([cpp(a)]*int(b))+')'
        raise ValueError('Unsupported exact coefficient: '+str(x))
    out=['// Generated from exact affine identities; no candidate labels are built into the generator.',
         'J reduced_distance(const Points&p,int a,int b,const Stage&stage){',
         ' if(a>b)swap(a,b);J raw=norm(p[a]-p[b]);',
         ' switch(a*NV+b){']
    for a,b in sorted(requested):
        if a not in reps or b not in reps:continue
        if reps[a]=={a:1} and reps[b]=={b:1}:continue
        co={v:s.expand(reps[a].get(v,0)-reps[b].get(v,0)) for v in reps[a].keys()|reps[b].keys()}
        co={v:c for v,c in co.items() if c!=0}
        assert s.simplify(sum(co.values()))==0
        terms=[]
        for u,v in itertools.combinations(sorted(co),2):
            coef=s.factor(-co[u]*co[v])
            if coef!=0:terms.append(cpp(coef)+'*basis_distance(p,'+str(u)+','+str(v)+',stage)')
        out.append(' case '+str(a*program['nv']+b)+': return intersect_same(raw,'+('+'.join(terms) or 'J(C(0))')+');')
        audit.append({'pair':[a,b],'coefficients':{str(v):str(c) for v,c in co.items()}})
    out+=[' default:return raw;',' }','}',
          'void refine_affine_point(Points&p,int v){',' P refined;switch(v){']
    for v,rep in sorted(reps.items()):
        if rep=={v:1}:continue
        if compact:
            anchor=min(rep)
            terms=['p['+str(anchor)+']']
            for b,co in sorted(rep.items()):
                if b==anchor:continue
                variables=sorted(co.free_symbols,key=str)
                co=s.horner(co,*variables) if variables else co
                terms.append(cpp(co)+'*(p['+str(b)+']-p['+str(anchor)+'])')
        else:terms=[cpp(s.factor(co))+'*p['+str(b)+']' for b,co in sorted(rep.items())]
        out.append(' case '+str(v)+':refined='+'+'.join(terms)+';break;')
    out+=[' default:return;',' }',' for(int k=0;k<3;k++)p[v][k]=intersect_same(p[v][k],refined[k]);','}']
    return '\n'.join(out)+'\n',audit
