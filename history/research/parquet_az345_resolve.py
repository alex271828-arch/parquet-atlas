"""Realize fixed-metric PP candidates by an exact distance walk or real-algebraic feasibility."""
import argparse
import atexit
from collections import Counter
from functools import cache
import gzip
from itertools import combinations
import json
from pathlib import Path
import tempfile

import z3
from z3.z3num import Numeral
from pp_stratum.geometry import _add as add, _sub as sub, _cross as cross, _dot as dot, _scale


def scale(vector, scalar):
    return _scale(scalar, vector)


def edge(a, b):
    return (a, b) if a < b else (b, a)


@cache
def number(p, q, d):
    phi = (Numeral(1) + Numeral(5).root(2)) / 2 if q else 0
    return (Numeral(p) + q * phi) / d


# Release Z3-owned algebraic values while the Python Z3 context is still live.
atexit.register(number.cache_clear)


def squared(u):
    return dot(u, u)


def oriented_faces_hold(faces, pts):
    for vs in faces:
        placed = [x for x in vs if x in pts]
        if len(placed) < 3:
            continue
        a, b, c = (pts[x] for x in placed[:3])
        normal = cross(sub(b,a), sub(c,a))
        if squared(normal) == 0:
            return False
        for x, pos in pts.items():
            side = dot(normal, sub(pos,a))
            if x in vs and side != 0 or x not in vs and side >= 0:
                return False
    return True


def positions_from_three(x, centers, pts, ds):
    for a,b,c in combinations(centers,3):
        first,second = sub(pts[b],pts[a]),sub(pts[c],pts[a])
        normal = cross(first,second)
        determinant = squared(normal)
        if determinant == 0:
            continue
        u,v,w = squared(first),squared(second),dot(first,second)
        da,db,dc = [ds[edge(x,i)] for i in (a,b,c)]
        h,k = (da-db+u)/2,(da-dc+v)/2
        s,t = (v*h-w*k)/determinant,(u*k-w*h)/determinant
        height = (da-s*h-t*k)/determinant
        if height < 0:
            return []
        base = add(pts[a],add(scale(first,s),scale(second,t)))
        if height == 0:
            return [base]
        offset = scale(normal,height.root(2))
        return [add(base,offset),sub(base,offset)]
    return None


def walk(faces, vertices, ds, limit):
    """Try both sphere intersections. A missing three-center step stays unresolved."""
    a,b,c = max(faces,key=len)[:3]
    ab = ds[edge(a,b)].root(2)
    ac2,bc2 = ds[edge(a,c)],ds[edge(b,c)]
    cx = (ac2+ab*ab-bc2)/(2*ab)
    zero = Numeral(0)
    pts = {a:(zero,zero,zero), b:(ab,zero,zero), c:(cx,(ac2-cx*cx).root(2),zero)}
    stack = [pts]
    nodes = 0
    stuck = False
    while stack and nodes < limit:
        current = stack.pop()
        nodes += 1
        if not oriented_faces_hold(faces,current):
            continue
        if len(current) == len(vertices):
            return 'realized',current,nodes
        choices = [(x,[v for v in current if edge(v,x) in ds]) for x in vertices if x not in current]
        choices.sort(key=lambda row:-len(row[1]))
        for x,centers in choices:
            if len(centers)<3:
                break
            placements = positions_from_three(x,centers,current,ds)
            if placements is None:
                continue
            for point in placements:
                if all(squared(sub(point,current[v]))==ds[edge(v,x)] for v in centers):
                    stack.append({**current,x:point})
            break
        else:
            stuck = True
            continue
        if len(centers)<3:
            stuck = True
    return ('open' if stuck or stack else 'excluded'),None,nodes


def decide_polynomial(faces, vertices, metric, milliseconds):
    solver = z3.SolverFor('QF_NRA')
    if milliseconds:
        solver.set(timeout=milliseconds)
    xyz = {v:tuple(z3.Real(f'{axis}_{v}') for axis in 'xyz') for v in vertices}
    phi = z3.Real('phi')
    solver.add(phi*phi==phi+1, phi>1)
    a,b,c = max(faces,key=len)[:3]
    solver.add(*(t==0 for t in xyz[a]), xyz[b][1]==0,xyz[b][2]==0,xyz[b][0]>0,
               xyz[c][2]==0,xyz[c][1]>0)
    for u,v,p,q,d in metric['forced_squared_distances']:
        solver.add(d*squared(sub(xyz[u],xyz[v]))==p+q*phi)
    for vs in faces:
        a,b,c = (xyz[i] for i in vs[:3])
        normal = cross(sub(b,a),sub(c,a))
        for x in vertices:
            if x not in vs:
                solver.add(dot(normal,sub(xyz[x],a))<0)
    result = solver.check()
    if result==z3.unsat:
        return 'excluded',None,None
    if result==z3.unknown:
        return 'open',None,solver.reason_unknown()
    model=solver.model()
    return 'realized',{v:tuple(Numeral(model.eval(t,model_completion=True)) for t in xyz[v])
                       for v in vertices},None


def witness(faces, pts, ds, export):
    assert all(squared(sub(pts[a],pts[b]))==q for (a,b),q in ds.items())
    assert oriented_faces_hold(faces,pts)
    if not export:
        return {}
    adjacent={}
    normals=[]
    for i,vs in enumerate(faces):
        a,b,c=(pts[x] for x in vs[:3])
        normals.append(cross(sub(b,a),sub(c,a)))
        for x,y in zip(vs,vs[1:]+vs[:1]):
            adjacent.setdefault(edge(x,y),[]).append(i)
    cosines=[]
    for (x,y),(i,j) in sorted(adjacent.items()):
        u,v=normals[i],normals[j]
        cosine=(0-dot(u,v))/(squared(u)*squared(v)).root(2)
        cosines.append([x,y,cosine.sexpr()])
    return dict(coordinates={str(v):[t.sexpr() for t in point] for v,point in sorted(pts.items())},
                interior_dihedral_cosines=cosines)


def resolve(record, nodes, milliseconds, use_solver, export=True):
    faces=[v for v,w in record['faces']]
    vertices=sorted({v for face in faces for v in face})
    metric=record['metric']
    ds={edge(a,b):number(p,q,d) for a,b,p,q,d in metric['forced_squared_distances']}
    assert all(edge(a,b) in ds for vs in faces for a,b in combinations(vs,2))
    verdict,pts,visited=walk(faces, vertices, ds, nodes)
    out=dict(id=record['id'],method='exact distance walk',walk_nodes=visited)
    if verdict=='open' and use_solver:
        out['method']='real polynomial feasibility'
        verdict,pts,reason=decide_polynomial(faces,vertices,metric,milliseconds)
        if reason:out['reason']=reason
    out['status']=verdict
    if pts:out.update(witness(faces,pts,ds,export))
    return out


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('input',type=Path,help='filtered .jsonl or .jsonl.gz')
    parser.add_argument('output',type=Path,help='new verdict file, .jsonl.gz')
    parser.add_argument('--walk-nodes',type=int,default=128)
    parser.add_argument('--solver-ms',type=int,default=1000,help='per-map fallback time, zero for unlimited')
    parser.add_argument('--walk-only',action='store_true')
    args=parser.parse_args()
    if args.walk_nodes<0 or args.solver_ms<0:parser.error('limits must be nonnegative')
    if args.output.exists():parser.error('output already exists')
    if not args.output.name.endswith('.jsonl.gz'):parser.error('output must end in .jsonl.gz')
    args.output.parent.mkdir(parents=True,exist_ok=True)
    counts=Counter()
    source=gzip.open if args.input.suffix=='.gz' else open
    with tempfile.NamedTemporaryFile(dir=args.output.parent,delete=False) as temp:
        partial=Path(temp.name)
    try:
        with source(args.input,'rt') as rows,gzip.open(partial,'wt') as dest:
            for line in rows:
                r=json.loads(line)
                if r['status']!='advance':
                    continue
                rec=resolve(r,args.walk_nodes,args.solver_ms,not args.walk_only)
                counts[rec['status']]+=1
                dest.write(json.dumps(rec,separators=(',',':'))+'\n')
        partial.rename(args.output)
    finally:
        partial.unlink(missing_ok=True)
    print(json.dumps(counts,sort_keys=True))


if __name__=='__main__':
    main()
