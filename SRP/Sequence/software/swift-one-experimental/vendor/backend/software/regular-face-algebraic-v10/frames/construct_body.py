"""Construct and certify the outward C41 body from oriented face incidences alone."""
import argparse
from fractions import Fraction
import json
from pathlib import Path
import sys
from time import monotonic

import sympy as sp
from flint import arb,ctx

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'ring'))
from ring import rings
from uniform_ring import construction
from pole_projection import sub,cross,dot
sys.path.insert(0,str(HERE.parent/'distances'))
from docking import read_belt
sys.path.insert(0,str(HERE.parents[1]/'regular-face-enumerator-v9'))
from radial import certify_geometry
from universal_exact.model import orient


def _arb_rational(value):
    q=Fraction(str(value))
    return arb(q.numerator)/q.denominator


def _radical(expr):
    if expr.is_Rational:return _arb_rational(expr)
    if expr.is_Add:return sum((_radical(t) for t in expr.args),arb(0))
    if expr.is_Mul:
        value=arb(1)
        for t in expr.args:value*=_radical(t)
        return value
    if expr.is_Pow:
        base,exponent=expr.args;power=Fraction(exponent);value=_radical(base)
        if power.denominator==1:return value**power.numerator
        if power.denominator==2 and value>0:return value.sqrt()**power.numerator
    raise ValueError(f'Unsupported field generator expression {expr}')


def _field_ball(poly, generator):
    value=arb(0)
    for c in reversed(poly.coeffs()):value=value*generator+_arb_rational(c)
    return value


def _avg(rows):return [sum(v)/len(rows) for v in zip(*rows)]
def _add(a,b):return [x+y for x,y in zip(a,b)]
def _scale(a,k):return [x*k for x in a]


def _frame(points,labels):
    a,b,c=[points[k] for k in labels]
    u=sub(b,a); v=sub(c,a)
    u2=dot(u,u)
    if not u2>0:raise ValueError('Boundary frame edge is unresolved')
    u=_scale(u,1/u2.sqrt()); v=sub(v,_scale(u,dot(v,u)));v2=dot(v,v)
    if not v2>0:raise ValueError('Boundary frame is degenerate')
    v=_scale(v,1/v2.sqrt())
    return a,[u,v,cross(u,v)]


def _aligned_image(row,source,target,reflection):
    origin,axes=source; anchor,images=target;delta=sub(row,origin)
    coordinates=[dot(delta,u) for u in axes];coordinates[2]*=reflection
    p=anchor[:]
    for value,axis in zip(coordinates,images):p=_add(p,_scale(axis,value))
    return p


def _transformed_ring(rows,target,outward,plane_height):
    F,P,_,outer,inner=construction(rows,1)
    if set(target)!=set(outer):raise ValueError('Outer cycle labels do not match docking')
    # Establish that the inner regular polygon plane is parallel to the outer
    # one. This permits a signed pole lift along the known global vertical axis.
    a,b,c=[P[v] for v in outer[:3]]; normal=cross(sub(b,a),sub(c,a))
    if any(F.reduce(dot(normal,sub(P[v],P[inner[0]]))) for v in inner):
        raise ArithmeticError('Uniform ring inner and outer planes are not parallel')
    if any(F.reduce(x) for x in cross(sub(_avg([P[v] for v in inner]),_avg([P[v] for v in outer])),normal)):
        raise ArithmeticError('Inner and outer circumcenters do not share an axis')
    generator=_radical(F.K.ext.as_expr())
    source_points={v:[_field_ball(t,generator) for t in row] for v,row in P.items()}
    ids=outer[:3]; src=_frame(source_points,ids); dst=_frame(target,ids)
    contact_labels=[row[2] for row in rows]
    for determinant_sign in (1,-1):
        transformed={v:_aligned_image(row,src,dst,determinant_sign) for v,row in source_points.items()}
        if all(outward*(transformed[v][2]-plane_height)>0 for v in contact_labels):
            break
    else:raise ArithmeticError('Outward ring branch not proved')
    # The congruent, simple, ordered planar polygons agree on every boundary
    # label when these three noncollinear labels agree. Check interval overlap
    # as a cheap consistency diagnostic and retain the direct boundary formula.
    if any(not all(x.overlaps(y) for x,y in zip(transformed[v],target[v])) for v in outer):
        raise ArithmeticError('Boundary order did not align')
    transformed.update(target)
    recipe=dict(panels=rows,uniform_sign=1,original_outer_order=outer,inner_order=inner,
                aligned_boundary_frame=ids,normal_sign=determinant_sign,outward_vertical_sign=outward,
                source_coordinates={str(v):[F.serial(q) for q in coords] for v,coords in P.items()})
    return transformed,recipe,F.descriptor()


def _face_partition(faces,rr,belt):
    by_set={frozenset(f):i for i,f in enumerate(faces)}
    if len(by_set)!=len(faces):raise ValueError('Duplicate face vertex sets')
    partition={'pentagons':[],'ring_triangles':[],'belt_triangles':list(belt['triangle_indices']),'polar_triangles':[]}
    present=set()
    for group in rr:
        rows=group['vertices'];partition['pentagons']+=group['panels']
        for row,nxt in zip(rows,rows[1:]+rows[:1]):
            for tri in ([row[2],row[1],nxt[1]],[row[2],row[3],nxt[4]]):
                partition['ring_triangles'].append(by_set[frozenset(tri)])
            present.update(row)
    remaining={v for f in faces for v in f}-present
    if len(remaining)!=2:raise ValueError('Expected one pole above each inner pentagon')
    poles=[]
    for group in rr:
        inner=[row[1] for row in group['vertices']]
        cand=[p for p in remaining if all(frozenset([p,a,b]) in by_set for a,b in zip(inner,inner[1:]+inner[:1]))]
        if len(cand)!=1:raise ValueError('Inner cycle does not have a unique polar star')
        pole=cand[0];poles.append(pole)
        partition['polar_triangles'] += [by_set[frozenset([pole,a,b])] for a,b in zip(inner,inner[1:]+inner[:1])]
    covered=sum(partition.values(),[])
    if len(set(poles))!=2 or sorted(covered)!=list(range(len(faces))):
        raise ValueError('Construction does not cover each face exactly once')
    return partition,poles


def build(faces,precision=256):
    """Return a newly constructed exact body definition and full positive certificate.

    The regular-band identifications are selected from the supplied labels. If
    any structural premise fails, this construction raises instead of accepting.
    The constructive metric existence and interval geometry proof are independent
    of the enumeration of all possible ring joint words.
    """
    began=monotonic();faces=orient(faces);parts=rings(faces)
    if len(parts)!=2:raise ValueError('Expected two five-pentagon rings')
    def outer(group):return [v for row in group['vertices'] for v in (row[4],row[3])]
    first=outer(parts[0]);second=outer(parts[1]);belt=read_belt(faces,first,set(second)); matched=belt['second_order']
    if not any(all(matched[j]==second[(k+s*j)%10] for j in range(10)) for k in range(10) for s in (1,-1)):
        raise ValueError('Docking and ring polygon have incompatible cyclic orders')
    partition,poles=_face_partition(faces,parts,belt)
    with ctx.workprec(precision):
        n=len(first);delta=arb.pi()/n;radius=1/(2*delta.sin());height2=1-(2*radius*(delta/2).sin())**2
        if not height2>0:raise ArithmeticError('Unresolved docking height')
        height=height2.sqrt(); points={}; cap_recipes=[]
        for k,(group,order,outward,z0) in enumerate(zip(parts,[first,matched],[-1,1],[arb(0),height])):
            rim={}
            for j,v in enumerate(order):
                angle=(2*j+k)*delta
                rim[v]=[radius*angle.cos(),radius*angle.sin(),z0]
            cap,recipe,field=_transformed_ring(group['vertices'],rim,outward,z0)
            if points.keys()&cap.keys():raise ValueError('Cap rings have overlapping labels')
            points.update(cap)
            inner=recipe['inner_order']; center=_avg([cap[v] for v in inner]);rho=1/(2*(arb.pi()/5).sin());lift2=1-rho*rho
            if not lift2>0:raise ArithmeticError('Unresolved polar height')
            points[poles[k]]=_add(center,[arb(0),arb(0),outward*lift2.sqrt()]); recipe.update(pole=poles[k],belt_order=order,phase_numerator=k)
            cap_recipes.append(recipe)
        if set(points)!={v for f in faces for v in f}:raise ArithmeticError('Missing spatial coordinates')
        geometry=certify_geometry(faces,points)
        if geometry.get('geometry_certified') is not True:raise ArithmeticError('Constructed geometry undecided: '+str(geometry.get('reason')))
        recipe=dict(schema='srp-v10-algebraic-regular-ring-construction-1',field={k:v for k,v in field.items() if k!='embedding'},
                    source_field_coefficients='ascending rational coefficients at the displayed real primitive generator',
                    belt='delta=pi/n; R=1/(2*sin(delta)); H=positive_sqrt(1-4*R^2*sin(delta/2)^2)',
                    rim='in listed belt_order, entry j is (R*cos((2*j+phase_numerator)*delta), R*sin((2*j+phase_numerator)*delta), phase_numerator*H)',
                    frame='from boundary labels a,b,c: origin a, u=normalized(b-a), v=normalized((c-a)-dot(c-a,u)*u), n=u cross v; send source coordinates (u,v,n) into target (u,v,normal_sign*n)',
                    pole='mean(inner_order coordinates)+(0,0,outward_vertical_sign*positive_sqrt(1-1/(4*sin(pi/5)^2)))',
                    n=n,caps=cap_recipes)
        return dict(status='admissible',positive_certified=True,metric_existence_proved=True,
                    metric_method='exact regular ring construction, labeled isometric docking and positive polar lifts',
                    global_search_complete=False,classification_status='provisional',independent_certificate_replay=False,
                    input_vertices=len(points),input_faces=len(faces),face_partition=partition,recipe=recipe,
                    coordinates_approx={str(v):[float(x.mid()) for x in row] for v,row in points.items()},
                    coordinate_balls={str(v):list(map(str,row)) for v,row in points.items()},geometry=geometry,
                    precision_bits=precision,seconds=monotonic()-began)

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('input',type=Path);p.add_argument('out',type=Path);args=p.parse_args()
    d=build(json.loads(args.input.read_text())['faces']);args.out.write_text(json.dumps(d,indent=2)+'\n')
    print(d['input_vertices'],d['input_faces'],d['geometry']['embedding_method'],d['seconds'])
