"""Exact pinned development in one primitive real number field, with rigorous geometry balls."""
from itertools import chain,combinations
from time import monotonic
from flint import arb,ctx,fmpq,fmpq_poly
import sympy as sp
from sympy.polys.numberfields import primitive_element

from develop import turn_angle,walk
from exact import ADMISSIBILITY,algebraic_value,face_digest,z
from radial import certify_geometry

def symbolic(value,x):
    if z.is_rational_value(value):return sp.Rational(str(value.as_fraction()))
    p=sum(sp.Rational(str(c))*x**i for i,c in enumerate(value.poly()))
    return sp.CRootOf(p,value.index()-1)


def pol(coeffs):
    return fmpq_poly([fmpq(str(c)) for c in reversed(coeffs)])


def exact_ball(x):
    if z.is_rational_value(x):
        q=x.as_fraction();return arb(q.numerator)/q.denominator
    def bound(f):
        q=z.RatNumRef(f(x.ctx_ref(),x.as_ast(),100),x.ctx).as_fraction()
        return arb(q.numerator)/q.denominator
    return bound(z.Z3_get_algebraic_number_lower).union(bound(z.Z3_get_algebraic_number_upper))


class PoseField:
    def __init__(self,faces,pins,extra=(),deadline=None):
        x=sp.Symbol('X')
        angles={n:turn_angle(n) for n in sorted(set(map(len,faces)))}
        tangents={s:algebraic_value(s) for a,b,s in pins}
        scalars={v.sexpr():v for v in chain(tangents.values(),extra,*(row for row in angles.values()))}
        algebraics=[v for v in scalars.values() if z.is_algebraic_value(v)]
        self.values={}
        self.mod=None
        self.alpha=z.RealVal(0)
        if algebraics:
            if deadline and monotonic()>deadline:raise TimeoutError
            signature,multipliers,reps=primitive_element([symbolic(v,sp.Symbol('Y')) for v in algebraics],x,ex=True)
            self.mod=pol(sp.Poly(signature,x).all_coeffs())
            self.alpha=z.simplify(sum(z.RealVal(str(k))*v for k,v in zip(multipliers,algebraics)))
            self.values.update((v.sexpr(),pol(rep)) for v,rep in zip(algebraics,reps))
        self.root=exact_ball(self.alpha)
        self.base=self.alpha.sexpr()
        self.zero=fmpq_poly([])
        self.one=fmpq_poly([1])
        for s,v in scalars.items():
            if z.is_rational_value(v):self.values[s]=fmpq_poly([fmpq(str(v.as_fraction()))])
        self.trig={n:[self.values[v.sexpr()] for v in cs] for n,cs in angles.items()}

    def clean(self,v):
        return v%self.mod if self.mod is not None and v.degree()>=self.mod.degree() else v

    def inv(self,v):
        if not v:raise ZeroDivisionError
        if v.degree()==0:return fmpq_poly([1/v[0]])
        g,s,_=v.xgcd(self.mod)
        if g!=1:raise ArithmeticError('Noninvertible field coefficient')
        return self.clean(s)

    def fold(self,s):
        t=self.values[s]
        sq=self.clean(t*t)
        scale=self.inv(self.one+sq)
        return self.clean((self.one-sq)*scale),self.clean(2*t*scale)

    def ball(self,v):
        value=arb(0)
        for c in reversed(v.coeffs()):value=value*self.root+arb(int(c.numerator))/int(c.denominator)
        return value

    def expr(self,v):
        t='0'
        for c in reversed(v.coeffs()):
            atom=z.RealVal(str(c)).sexpr()
            t=atom if t=='0' else f'(+ {atom} (* {self.base} {t}))'
        return t

    def sign(self,v):
        if not v:return 0
        enclosure=self.ball(v)
        if enclosure>0:return 1
        if enclosure<0:return -1
        test=z.simplify(algebraic_value(self.expr(v))>0)
        if z.is_true(test):return 1
        if z.is_false(test):return -1
        raise ArithmeticError('Undecided exact field sign')

    def unexposed(self,points,v):
        # A convex combination with nonnegative exact weights precludes exposure.
        import numpy as np
        from scipy.optimize import linprog
        labels=[w for w in points if w!=v]
        columns={w:[*(a-b for a,b in zip(points[w],points[v])),self.one] for w in labels}
        approx=np.array([[float(self.ball(q)) for q in columns[w]] for w in labels])
        lp=linprog(np.zeros(len(labels)),A_eq=approx.T,b_eq=[0,0,0,1],method='highs')
        if not lp.success:return None
        support=[w for w,u in zip(labels,lp.x) if u>1e-10]
        for k in range(1,min(4,len(support))+1):
            for ws in combinations(support,k):
                rows=[[columns[w][i] for w in ws]+[self.one if i==3 else self.zero] for i in range(4)]
                for j in range(k):
                    pivot=next((i for i in range(j,4) if rows[i][j]),None)
                    if pivot is None:break
                    rows[j],rows[pivot]=rows[pivot],rows[j]
                    inv=self.inv(rows[j][j])
                    rows[j]=[self.clean(q*inv) for q in rows[j]]
                    for i in range(4):
                        if i!=j and rows[i][j]:
                            a=rows[i][j]
                            rows[i]=[self.clean(q-a*r) for q,r in zip(rows[i],rows[j])]
                else:
                    weights=[rows[j][-1] for j in range(k)]
                    if all(self.sign(a)>=0 for a in weights) and all(not row[-1] for row in rows[k:]):
                        return dict(vertex=v,others=list(ws),weights=[self.expr(a) for a in weights])
        return None

    def pose(self,faces,folds,deadline):
        if any(self.clean(c*c+s*s)!=self.one for c,s in folds.values()):
            return 'inconsistent',None,dict(reason='nonunit_fold')
        points,detail=walk(faces,folds,self.trig,self.zero,self.one,self.clean,lambda a,b:a==b,deadline)
        if points is None:return 'inconsistent',None,detail
        seen={}
        for label,row in points.items():
            key=tuple(tuple(map(str,q.coeffs())) for q in row)
            if key in seen:return 'inconsistent',None,dict(detail,collision=[seen[key],label])
            seen[key]=label
        balls={v:[self.ball(q) for q in row] for v,row in points.items()}
        geometry=certify_geometry(faces,balls)
        if not geometry['geometry_certified']:
            if geometry.get('reason')=='vertex_exposure_undecided':
                witness=self.unexposed(points,geometry['vertex'])
                if witness:return 'inconsistent',None,dict(detail,unexposed=witness)
            return 'undecided',None,dict(detail,ball_result=geometry)
        item=dict(coordinates_exact={str(v):[self.expr(q) for q in row] for v,row in points.items()},
                  coordinates_approx={str(v):[float(q) for q in row] for v,row in balls.items()},
                  admissibility=ADMISSIBILITY,faces_sha256=face_digest(faces),geometry=geometry,
                  metric_construction=dict(proved=True,method='exact_number_field_development',**detail),
                  number_field=dict(primitive=self.base,degree=self.mod.degree() if self.mod is not None else 1))
        return 'admissible',item,detail


def field_pose(faces,pins,deadline=None):
    with ctx.workprec(256):
        field=PoseField(faces,pins,deadline=deadline)
        folds={tuple(sorted((a,b))):field.fold(t) for a,b,t in pins}
        return field.pose(faces,folds,deadline)
