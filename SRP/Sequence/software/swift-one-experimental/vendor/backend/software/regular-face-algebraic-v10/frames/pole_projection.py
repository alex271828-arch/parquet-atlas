"""Eliminate two triangular crown apices by PSD rank-three rim Gram conditions."""
import argparse
from fractions import Fraction
from functools import lru_cache
from itertools import combinations
import json
from pathlib import Path
import sys
from time import monotonic

import numpy as np
import sympy as sp
from flint import arb, ctx, fmpq, fmpq_poly
from scipy.optimize import linprog

HERE = Path(__file__).resolve().parent
OUTPUTS = HERE.parents[1]
V9 = OUTPUTS/'regular-face-enumerator-v9'
sys.path.insert(0,str(V9))
from affine_reduction import ReducedProblem,z
from exact import face_digest


def require_reference(faces,pose):
    if not (pose.get('metric_existence_proved') is True and pose.get('positive_certified') is True and
            pose.get('geometry',{}).get('geometry_certified') is True and
            pose.get('faces_sha256') == face_digest(faces)):
        raise ValueError('Expected the trusted complete positive certificate for this face pattern')
    if set(pose['coordinate_balls']) != {str(v) for face in faces for v in face}:
        raise ValueError('Reference coordinates do not cover all labels')


def rim(faces,v):
    edges = []
    for face in faces:
        if v in face:
            if len(face)!=3: return None
            edges.append(tuple(w for w in face if w!=v))
    if len(edges)!=5:return None
    neighbors = sorted({w for e in edges for w in e})
    if len(neighbors)!=5:return None
    link = {w:[j for e in edges if w in e for j in e if j!=w] for w in neighbors}
    if any(len(row)!=2 for row in link.values()):return None
    order=[neighbors[0],min(link[neighbors[0]])]
    while len(order)<5:
        nxt=next(w for w in link[order[-1]] if w!=order[-2]);
        if nxt in order:return None
        order.append(nxt)
    if order[0] not in link[order[-1]]:return None
    return order


@lru_cache(None)
def symmetric_polynomials():
    x=sp.symbols('c0:5'); gram=sp.eye(5)
    for i in range(5):
        j=(i+1)%5; gram[i,j]=gram[j,i]=sp.Rational(1,2)
        j=(i+2)%5; gram[i,j]=gram[j,i]=x[i]
    return [sp.Poly((-1)**i*a,*x) for i,a in enumerate(gram.charpoly().all_coeffs()) if i>=2]


def exact_polynomial(exprs,poly):
    total=[]
    for exponents,coef in poly.terms():
        t=z.RealVal(str(coef))
        for x,power in zip(exprs,exponents):
            if power:t=t*x**power
        total.append(t)
    return z.Sum(total)


def project(faces):
    p = ReducedProblem(faces)
    poles = {v:rim(p.faces,v) for v in p.labels if rim(p.faces,v) and v not in p.anchor}
    if any(any(w in poles for w in ring) for ring in poles.values()):
        raise ValueError('Adjacent apices require a coupled elimination')
    rows=p.reduction['coordinates']
    for v in poles:
        own=rows[p.labels.index(v)]
        if any(len(form)!=1 or next(iter(form.values()))!=['1'] or int(next(iter(form)))<0 for form in own):
            raise ValueError('This implementation expects three free coordinates for each apex')
        variables={next(iter(form)) for form in own}
        if len(variables)!=3 or any(set(form)&variables for label,row in zip(p.labels,rows) if label!=v for form in row):
            raise ValueError('An apex coordinate also appears at another vertex')
    chords = p.reduction['chords']
    metrics = list(p.metric[:-len(chords)])
    removed=0
    for c,e in zip(chords,p.metric[-len(chords):]):
        u,v=map(p.labels.__getitem__,c['pair'])
        if u in poles or v in poles:removed+=1
        else: metrics.append(e)
    for v,ring in poles.items():
        pairs={v2 for c in chords for u,w in [tuple(p.labels[k] for k in c['pair'])] for v2 in ((w,) if u==v else (u,) if w==v else ())}
        if pairs!=set(ring):raise ValueError('Projection expects all pole constraints to be the five unit spokes')
        for c in chords:
            if v in [p.labels[k] for k in c['pair']] and c['target']!=['1']:
                raise ValueError('Nonunit pole constraint')
        products=[]
        for i in range(5):
            # Include the rim edges explicitly; an independent-equation basis
            # for the original system might have dropped some as redundant.
            a,b=p.oblique[ring[i]],p.oblique[ring[(i+1)%5]]
            dx,dy,dz=[s-t for s,t in zip(a,b)]
            metrics.append(dx*dx+dy*dy+dz*dz+p.turns[len(p.anchor)]*dx*dy==1)
            a,b=p.oblique[ring[i]],p.oblique[ring[(i+2)%5]]
            dx,dy,dz=[s-t for s,t in zip(a,b)]
            squared=dx*dx+dy*dy+dz*dz+p.turns[len(p.anchor)]*dx*dy
            products.append(1-squared/2)
        e2,e3,e4,e5=[exact_polynomial(products,poly) for poly in symmetric_polynomials()]
        metrics.extend((e2>=0,e3>=0,e4==0,e5==0))
    return p,poles,metrics,removed


def sub(a,b):return [x-y for x,y in zip(a,b)]
def cross(a,b):return [a[(j+1)%3]*b[(j+2)%3]-a[(j+2)%3]*b[(j+1)%3] for j in range(3)]
def dot(a,b):return sum(x*y for x,y in zip(a,b))
def determinant(a,b,c):return dot(a,cross(b,c))


def inside_core(vertex,points,core):
    rays={w:sub(points[w],vertex) for w in core}
    matrix=np.array([[float(x.mid()) for x in ray]+[1.] for ray in rays.values()])
    lp=linprog(np.zeros(len(core)),A_eq=matrix.T,b_eq=[0,0,0,1],bounds=(0,None),method='highs')
    if not lp.success:return None
    labels=[w for w,weight in zip(core,lp.x) if weight>1e-8]
    if len(labels)!=4:return None
    q=[rays[w] for w in labels]
    cofactors=[(-1)**i*determinant(*(q[:i]+q[i+1:])) for i in range(4)]
    if not(all(t>0 for t in cofactors) or all(t<0 for t in cofactors)):return None
    return dict(support=labels,cofactors=list(map(str,cofactors)))


def fiber(faces,pose):
    require_reference(faces,pose)
    model=pose['coordinate_model']; mod=fmpq_poly([fmpq(x) for x in model['field_polynomial']]);
    get=lambda c:fmpq_poly([fmpq(x) for x in c])%mod
    def reciprocal(c):
        g,s,_=c.xgcd(mod)
        if g!=1:raise ValueError('Singular coordinate frame')
        return s%mod
    ih=reciprocal(get(model['height_squared_coefficients'])); idet=reciprocal(get(model['frame_determinant_coefficients']))
    nums={int(w):[get(c) for c in row] for w,row in model['coordinate_numerators'].items()}
    pts={int(w):list(map(arb,row)) for w,row in pose['coordinate_balls'].items()}
    poles={v:rim(faces,v) for v in sorted(pts) if rim(faces,v)}; core=[w for w in pts if w not in poles]
    records=[]
    for v,ring in poles.items():
        a,b,c=(nums[w] for w in ring[:3]); u,w=sub(b,a),sub(c,a)
        planar=all(not determinant(u,w,sub(nums[j],a))%mod for j in ring[3:])
        lengths=[]
        for i in range(5):
            x,y,z=sub(nums[ring[i]],nums[ring[(i+2)%5]])
            q=(x*x+ih*y*y+idet*ih*z*z)%mod
            lengths.append(q)
        if not planar:raise ValueError('Expected known core to have planar polar rim')
        # Squares q=(3±sqrt(5))/2 distinguished by q>1 in actual root embedding.
        distances_positive=[dot(sub(pts[ring[i]],pts[ring[(i+2)%5]]),sub(pts[ring[i]],pts[ring[(i+2)%5]]))>1 for i in range(5)]
        regular=all(q==lengths[0] and not (q*q-3*q+1)%mod for q in lengths) and all(distances_positive)
        a,b,c=(pts[j] for j in ring[:3]); normal=cross(sub(b,a),sub(c,a)); d=dot(normal,normal)
        if not d>0:raise ValueError('Base triangle degeneracy')
        height=dot(normal,sub(pts[v],a));mirror=[x-2*height*e/d for x,e in zip(pts[v],normal)]
        obstruction=inside_core(mirror,pts,core)
        if not height*height>0 or not obstruction:raise ValueError('Mirror obstruction was not certified')
        records.append(dict(pole=v,rim=ring,exact_planarity=planar,exact_regular_pentagon=regular,
                            diagonal_square_coefficients=list(map(str,lengths[0].coeffs())),
                            height_squared=str(height*height/d),other_lift_inside_core=obstruction))
    return dict(rims=records,core_vertices=len(core),compatible_metric_full_bodies=2**len(poles),
                admissible_full_bodies_above_this_core=1,
                trace='Original body admissibility inherited from its trusted result; mirror rejections use only core vertices.')


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('input',type=Path);parser.add_argument('--pose',type=Path);parser.add_argument('--out',type=Path,required=True)
    parser.add_argument('--seconds',type=float,default=0,help='Optional bounded residual diagnostic; 0 only exports')
    args=parser.parse_args();t=monotonic(); data=json.loads(args.input.read_text());ctx.prec=256
    p,poles,metrics,removed=project(data['faces']);used=set()
    todo=list(metrics);seen=set()
    while todo:
        x=todo.pop();k=x.get_id()
        if k in seen:continue
        seen.add(k)
        if z.is_const(x) and x.decl().kind()==z.Z3_OP_UNINTERPRETED:used.add(str(x))
        else:todo.extend(x.children())
    solver=z.Tactic('qfnra-nlsat').solver();solver.add(*metrics);out=args.out;out.mkdir(parents=True,exist_ok=True)
    (out/'core.smt2').write_text(solver.to_smt2())
    result=dict(poles=poles,original_affine_coordinates=p.reduction['variables'],new_affine_coordinates=sum(v.startswith('v9_coord_') for v in used),
                total_used_variables=len(used),original_assertions=len(p.metric),new_assertions=len(metrics),removed_unit_spokes=removed,
                gram_polynomials=[dict(degree=int(q.total_degree()),terms=len(q.terms()),expression=str(q.as_expr())) for q in symmetric_polynomials()],
                build_seconds=monotonic()-t,global_search_complete=False)
    if args.pose:
        pose=json.loads(args.pose.read_text());result['known_core_fiber']=fiber(p.faces,pose)
    if args.seconds:
        start=monotonic();solver.set(timeout=max(1,int(args.seconds*1000)));answer=solver.check();result['sample_query']=dict(answer=str(answer),reason=solver.reason_unknown() if answer==z.unknown else None,seconds=monotonic()-start)
    (out/'result.json').write_text(json.dumps(result,indent=2)+'\n');print({k:result[k] for k in ('poles','new_affine_coordinates','total_used_variables','build_seconds','global_search_complete')})
if __name__=='__main__':main()
