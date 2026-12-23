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


def descriptor(row):
    return {key:row[key] for key in ('kind','vertices','anchors','origin','derived','virtual') if key in row}


def evaluate(row,I,req,scalar,dot):
    """Rebuild the selected necessary equation in the same integral algebra."""
    if row.get('virtual'):
        radii,rows,points=old.candidates(row['_faces'],I.points,req,scalar,dot)
        selected=[candidate for candidate in rows if descriptor(candidate)==descriptor(row)]
        if len(selected)!=1:
            raise ValueError('Selected virtual local rule did not reproduce its exact input-derived descriptor')
        local=selected[0]
    else:
        points=I.points;known=old.KnownMetric(points,req,scalar,dot)
        radii,_=old.derive(row['_faces'],points,req,scalar,dot,known)
        local={k:v for k,v in row.items()if not k.startswith('_')};local['_known_metric']=known
    value=old.equation(local,radii,points,req,scalar,dot,None,1,I)
    return local,value


def equation(row,radii,p,req,scalar,dot,cross,detmetric,T,on_norm=None):
    # Candidate discovery may add virtual points for other rows. This row
    # starts from original labels; selected virtual data are rebuilt in the integral algebra.
    input_labels=set().union(*map(set,row['_faces']))
    p={label:point for label,point in p.items() if label in input_labels}
    initial_row=json.loads(json.dumps({k:v for k,v in row.items()if not k.startswith('_')}))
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
    local,value=evaluate(row,I,req,sc,inner)
    event('local_equation',terms=len(value.p)if value is not None else 0,denominator_power=value.exponent if value is not None else None)
    if value is None:return None
    value=I.norm(value);event('norm',terms=len(value.p),parameter_degree=int(value.p.degrees()[-1]),nonzero=bool(value))
    if on_norm is not None:
        from durable_projection import capture
        on_norm(capture(I,value,local,initial_row))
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
    # This is already a final QQ projection, not a quadratic intermediate.
    exported=to_native(polynomial,T.F);event('rational_export')
    for kind,index,pole in exceptional:T.pole(to_native(pole,T.F))
    row['projection_field']='QQ'
    row['rational_projection']=projection
    row.update({k:v for k,v in local.items()if not k.startswith('_')})
    row['integral_arithmetic']=dict(common_denominator_degree=I.D.numer.degree(),generator_scales=[s.numer.degree()for s in I.scales],retained_exceptional_factors=len(I.poles))
    return exported
