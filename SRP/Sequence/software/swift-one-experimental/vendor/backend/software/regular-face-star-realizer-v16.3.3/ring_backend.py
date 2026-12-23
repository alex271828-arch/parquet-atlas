"""v15.1 projective ring solver with signed assembly and star-shaped admissibility."""
import json
from fractions import Fraction
from functools import reduce
from operator import mul
from pathlib import Path
from hashlib import sha256
import subprocess
import sys

OUTPUTS = Path(__file__).resolve().parents[1]
RING = OUTPUTS / 'regular-face-algebraic-v10'
sys.path.append(str(OUTPUTS / 'srp-realizations-v0.1'))
from algebraic import A, add, sub, scale, dot, cross, norm, cosine, sine, chord


def recognize_ring(faces):
    if len(faces) != 60 or sum(len(f) == 5 for f in faces) != 10:
        return None
    from star_geometry.ring_shape import recognize
    return recognize(faces)


def frame(points, ids):
    o,b,c = (points[v] for v in ids)
    u = sub(b,o)
    u = scale(u, A(1)/norm(u).sqrt())
    v = sub(c,o)
    v = sub(v,scale(u,dot(v,u)))
    v = scale(v,A(1)/norm(v).sqrt())
    return o,(u,v,cross(u,v))


def radical(expr):
    """Real embedding of the source number field, given as a radical expression."""
    if expr.is_Rational:
        return A(Fraction(int(expr.p),int(expr.q)))
    if expr.is_Add:
        return sum(map(radical,expr.args),A(0))
    if expr.is_Mul:
        return reduce(mul,map(radical,expr.args),A(1))
    if expr.is_Pow and 2*expr.exp==1:
        return radical(expr.base).sqrt()
    raise ValueError(f'Unsupported real generator: {expr}')


def exact_points(recipe):
    """Evaluate the precise same rigid frames and polar lifts as the v10 checker."""
    import sympy as sp
    alpha = radical(sp.sympify(recipe['field']['primitive']))
    def evaluate(coefficients):
        x=A(0)
        for c in reversed(coefficients):
            x=x*alpha+A(Fraction(c))
        return x
    if evaluate(recipe['field']['polynomial']) != 0:
        raise ValueError('Wrong embedding of the source ring field')

    n=recipe['n']
    radius=A(1)/(2*sine(1,n))
    step=2*radius*sine(1,2*n)
    height=(1-step*step).sqrt()
    inner_radius=A(1)/(2*sine(1,5))
    polar_lift=(1-inner_radius*inner_radius).sqrt()
    points={}
    for cap in recipe['caps']:
        k=cap['phase_numerator']
        rim={v:(radius*cosine(2*j+k,n),radius*sine(2*j+k,n),height*k)
             for j,v in enumerate(cap['belt_order'])}
        source={int(v):tuple(evaluate(c) for c in row) for v,row in cap['source_coordinates'].items()}
        ids=cap['aligned_boundary_frame']
        o,f=frame(source,ids); anchor,g=frame(rim,ids)
        target_axes=(g[0],g[1],scale(g[2],cap['normal_sign']))
        for v,p in source.items():
            x=anchor
            for a,b in zip(f,target_axes):
                x=add(x,scale(b,dot(sub(p,o),a)))
            if v in rim and x!=rim[v]:
                raise ArithmeticError('Exact labeled rim registration failed')
            points[v]=x
        inner=cap['inner_order']
        center=tuple(sum((points[v][a] for v in inner),A(0))/len(inner) for a in range(3))
        points[cap['pole']]=add(center,(A(0),A(0),polar_lift*cap['outward_vertical_sign']))
    return points


def exact_metric(body,faces):
    from flint import arb,ctx
    points=exact_points(body['recipe'])
    n=body['input_vertices']
    if set(points)!=set(range(n)):
        raise ValueError('Use dense integer vertex indices within the ring backend')
    # Recheck all algebraic points against the actual boxes on which the
    # star and embedding tests ran. Endpoints here are exact dyadics.
    with ctx.workprec(body['precision_bits']):
        for v,p in points.items():
            for x,b in zip(p,body['coordinate_balls'][str(v)]):
                b=arb(b)
                lo=A(Fraction(str(b.lower().fmpq())))
                hi=A(Fraction(str(b.upper().fmpq())))
                if (x-lo).sign()<0 or (hi-x).sign()<0:
                    raise ArithmeticError('Exact point outside its admissibility enclosure')
    D=[[A(0) for _ in range(n)] for _ in range(n)]
    for i in range(n):
        for j in range(i):
            D[i][j]=D[j][i]=norm(sub(points[i],points[j]))
    for f in faces:
        for i,v in enumerate(f):
            for j,w in enumerate(f[:i]):
                if D[v][w]!=chord(len(f),i-j):
                    raise ArithmeticError('A prescribed regular-panel chord failed')
    return points,D


def metric_from_points(points,coordinates,cache):
    """Reuse distances between identical exact endpoints in different assemblies."""
    n=len(points)
    keys=[tuple(coordinates[str(i)]) for i in range(n)]
    zero=A(0)
    matrix=[[zero]*n for _ in range(n)]
    for i in range(n):
        for j in range(i):
            key=(keys[i],keys[j])
            if key not in cache:
                cache[key]=norm(sub(points[i],points[j]))
            matrix[i][j]=matrix[j][i]=cache[key]
    return matrix


def store(path,obj):
    tmp=path.with_name(path.name+'.new')
    tmp.write_text(json.dumps(obj,indent=2)+'\n');tmp.replace(path)


def state_digest(data):
    return sha256(json.dumps(data,sort_keys=True,separators=(',',':')).encode()).hexdigest()


def load_checkpoint(path):
    if not path.is_file():return None
    saved=json.loads(path.read_bytes())
    if saved['sha256']!=state_digest(saved['data']):
        raise ValueError('Signed ring checkpoint digest mismatch')
    return saved['data']


def solve(faces,out,*,seconds=0,plan=None):
    """Return (coverage_complete, admissible bodies, exact labeled metrics), or None."""
    if plan is None:plan=recognize_ring(faces)
    if plan is None:return None
    out=Path(out).resolve();out.mkdir(parents=True,exist_ok=True)
    face_file=out/'ring-faces.json'
    text=json.dumps({'faces':faces},separators=(',',':'))+'\n'
    if face_file.exists() and face_file.read_text()!=text:
        raise ValueError('The ring run directory belongs to a different face list')
    face_file.write_text(text)
    # The isolated worker commits completed assemblies atomically. A wall limit
    # can interrupt an expensive construction or exact pose without losing the
    # earlier branches. The outer folder manifest binds the program and scope.
    target=out/'producer'
    cmd=[sys.executable,'-B',Path(__file__).resolve(),'--produce',face_file,target]
    try:
        subprocess.run(cmd,check=True,stdout=subprocess.PIPE,text=True,timeout=seconds or None)
    except subprocess.TimeoutExpired:
        pass
    saved=load_checkpoint(target/'assemblies.json')
    if saved is None:
        items=[];complete=False
        ledger=dict(global_search_complete=False,branches=[],signed_combinations=16,construction_count=0,
                    reason='time allowance reached before signed assembly checkpoint')
    else:
        items=saved['items']
        ledger={k:v for k,v in saved.items() if k!='items'}
        branches=ledger['branches']
        if len(branches)!=16:raise ValueError('Signed assembly ledger is incomplete')
        complete=all(r['status'] in ('admissible','excluded') for r in branches)
        ids=[r['labeled_body_index'] for r in branches if r['status']=='admissible']
        if sorted(ids)!=list(range(len(items))):raise ValueError('Signed branch and body records disagree')
        ledger.update(global_search_complete=complete,signed_combinations=len(branches),construction_count=len(items))
    target.mkdir(parents=True,exist_ok=True)
    store(target/'docking.json',ledger)
    store(target/'realizations.json',dict(count_is_complete=complete,realizations=items))
    store(target/'result.json',dict(status='complete' if complete else 'open',
          global_search_complete=complete,accepted_count=len(items),classification_status='provisional',
          independent_certificate_replay=False))
    if not items:return complete,[],[]
    from star_geometry.ring_docking import _cap_options
    recipe=ledger['reference_registration']
    options=_cap_options(exact_points(recipe),recipe)
    matrices=[];cache={}
    for body in items:
        if not (body['positive_certified'] and body['metric_existence_proved'] and body['geometry']['geometry_certified']):
            raise ArithmeticError('Missing complete-body admissibility proof')
        branch=body['branch']
        signs=list(zip(branch['ring_sides'],branch['pole_sides']))
        points={**options[0][signs[0]],**options[1][signs[1]]}
        coordinates={str(v):[x.text() for x in p] for v,p in points.items()}
        if body['coordinates_exact']!=coordinates:
            raise ArithmeticError('Labeled ring assembly differs from its geometry witness')
        matrices.append(metric_from_points(points,coordinates,cache))
    return complete,items,matrices


def produce(source,out):
    """Use the same v15.1 ring proof and retain every signed assembly."""
    sys.path.insert(0,str(OUTPUTS/'regular-face-panel-folder-v14'))
    from read_policy import ProjectInputs
    guard=ProjectInputs(OUTPUTS.parent,source,out)
    with guard:
        from star_geometry.ring_shape import exhaust
        from star_geometry.ring_docking import enumerate_docks
        faces=json.loads(source.read_text())['faces']
        plan=recognize_ring(faces)
        if plan is None:raise ValueError('Ring producer invoked on unsupported incidences')
        out.mkdir(parents=True,exist_ok=True)
        store(out/'incidence.json',plan)
        proof=out/'ring-proof.json'
        if proof.is_file():
            shape=json.loads(proof.read_bytes())
            if shape.get('input_plan_sha256')!=state_digest(plan):
                raise ValueError('Cached ring rank belongs to another plan')
            signature=shape.pop('proof_sha256',None)
            if signature!=state_digest(shape):raise ValueError('Cached ring rank digest mismatch')
        else:
            shape=exhaust(faces,plan)
            shape['input_plan_sha256']=state_digest(plan)
            store(proof,dict(shape,proof_sha256=state_digest(shape)))
        if not shape['ring_search_complete']:
            raise ArithmeticError('Ring rank did not exhaust its properly embedded realizations')
        enumerate_docks(faces,plan,checkpoint=out/'assemblies.json',need_metrics=False)
    store(out/'invocation-inputs.json',guard.record())


if __name__=='__main__':
    import argparse
    parser=argparse.ArgumentParser(description='Isolated ring producer for the v15 dispatcher')
    parser.add_argument('--produce',nargs=2,type=Path,required=True)
    args=parser.parse_args()
    produce(*(p.resolve() for p in args.produce))
