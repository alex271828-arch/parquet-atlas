"""Experimental denominator-cleared execution of the existing local rule."""
import json,os
from pathlib import Path
from time import monotonic
import closure_local_next as old
from integral_tower_factored import IntegralTower
from one_parameter import metric


def candidates(faces,p,req,scalar,dot):
    radii,rows,points=old.candidates(faces,p,req,scalar,dot)
    for row in rows:row['_faces']=faces
    return radii,rows,points


def equation(row,radii,p,req,scalar,dot,cross,detmetric,T):
    if row.get('virtual'):return old.equation(row,radii,p,req,scalar,dot,cross,detmetric,T)
    # Candidate discovery may add virtual points for other rows. This row
    # uses only original input labels; preserve its own virtual fallback above.
    input_labels=set().union(*map(set,row['_faces']))
    p={label:point for label,point in p.items() if label in input_labels}
    start=monotonic()
    def event(phase,**metadata):print(json.dumps(dict(integral_phase=phase,seconds=monotonic()-start,**metadata)),flush=True)
    I=IntegralTower(T,p,T.deadline);event('import',common_denominator_degree=I.D.numer.degree(),relation_terms=list(map(len,I.relations)))
    cache={}
    def sc(a):
        key=a.text()
        if key not in cache:
            c=scalar(a)
            if any(c.c):raise ValueError('Expected a constant field scalar')
            cache[key]=I.element(c.c.get(0,T.F.zero))
        return cache[key]
    sc.from_sympy=lambda e:I.element(T.F(T.F.K.from_sympy(e)))
    basis=[tuple(T.element(int(i==j))for i in range(3))for j in range(3)]
    weights=[I.element(dot(e,e).c.get(0,T.F.zero))for e in basis]
    def inner(a,b):return sum(a[i]*b[i]*weights[i]for i in range(3))
    metric_known=old.KnownMetric(I.points,req,sc,inner)
    rs,why=old.derive(row['_faces'],I.points,req,sc,inner,metric_known)
    local={k:v for k,v in row.items()if not k.startswith('_')};local['_known_metric']=metric_known
    value=old.equation(local,rs,I.points,req,sc,inner,None,1,I)
    event('local_equation',terms=len(value.p)if value is not None else 0,denominator_power=value.exponent if value is not None else None)
    if value is None:return None
    value=I.norm(value);event('norm',terms=len(value.p),parameter_degree=int(value.p.degrees()[-1]),nonzero=bool(value))
    artifact=os.environ.get('PDE_INTEGRAL_PROJECTION_ARTIFACT')
    if artifact:
        def encode_polynomial(q):return [[m[0],[str(x)for x in (c.to_list()if not I.K.is_QQ else [c])]]for m,c in sorted(q.numer.items())]
        data=dict(field=str(I.K),field_modulus=list(map(str,I.K.mod.to_list()))if not I.K.is_QQ else None,
            variable_order=['h'+str(k)for k in reversed(range(I.count))]+['_theta','t'],
            numerator_terms=[[list(map(int,m)),str(c)]for m,c in value.p.terms()],
            denominator_exponents=list(value.exponent),denominator_factors=[encode_polynomial(q)for q in I.denfactors],
            exceptional_polynomials=[dict(kind=kind,index=index,terms=[[list(map(int,m)),str(c)]for m,c in q.terms()])for kind,index,q in I.poles],
            scope='Exact norm numerator in integral generators; zero denominators remain exceptional obligations.')
        Path(artifact).write_text(json.dumps(data));event('projection_artifact')
    from rational_projection import project,to_native
    polynomial,exceptional,projection=project(I,value,lambda phase,**metadata:event(phase,projection_seconds=metadata.pop('seconds'),**metadata))
    exported=T.element(to_native(polynomial,T.F));event('rational_export')
    for kind,index,pole in exceptional:T.pole(to_native(pole,T.F))
    row['projection_field']='QQ'
    row['rational_projection']=projection
    row.update({k:v for k,v in local.items()if not k.startswith('_')})
    row['integral_arithmetic']=dict(common_denominator_degree=I.D.numer.degree(),generator_scales=[s.numer.degree()for s in I.scales],retained_exceptional_factors=len(I.poles))
    return exported
