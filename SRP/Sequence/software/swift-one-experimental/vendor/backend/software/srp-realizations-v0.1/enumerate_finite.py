#!/usr/bin/env python3
"""Exact exhaustive finite reconstruction, modulo full Euclidean congruence."""
from pathlib import Path
import argparse,json,time,hashlib,os
from fractions import Fraction
from itertools import combinations
from collections import Counter
import sympy as sp
from algebraic import A,cosine,sine,chord,add,sub,scale,dot,cross,norm
from exact_model import get_field,build
from coverage import analyze
from admissibility import check as admissible,sphere_topology
from symmetry import automorphisms,canonical,chiral
from provenance import fingerprint


def from_expr(x):
    if x.is_Rational:return A(Fraction(int(x.p),int(x.q)))
    if x.func==sp.Add:return sum((from_expr(v) for v in x.args),A())
    if x.func==sp.Mul:
        out=A(1)
        for v in x.args:out=out*from_expr(v)
        return out
    if x.func==sp.Pow:
        a,b=x.args
        if b==sp.Rational(1,2):return from_expr(a).sqrt()
        if b.is_Integer:
            out=A(1);v=from_expr(a)
            for _ in range(abs(int(b))):out=out*v
            return out if b>=0 else 1/out
    if x.func==sp.cos:
        r=sp.cancel(x.args[0]/sp.pi)
        if r.is_Rational:return cosine(int(r.p),int(r.q))
    raise ValueError('unsupported exact expression '+str(x))


def atomic(path,value):
    tmp=path.with_suffix('.tmp');tmp.write_text(json.dumps(value,separators=(',',':')));os.replace(tmp,path)


def enumerate_model(record,seconds=120,output=None):
    start=time.monotonic();deadline=start+seconds
    candidate=record['candidate'];faces=candidate['faces'];model=record['model'];plan=record['plan'];cid=candidate['candidate_id']
    # Verify the saved equations/ordering from the original faces before using it.
    rebuilt=build(faces)
    for key in ('basis','metric_echelon','field','affine_free_vertices','gram_pairs'):
        assert json.dumps(rebuilt[key],sort_keys=True)==json.dumps(model[key],sort_keys=True)
    fresh=analyze(faces,model)
    assert json.dumps(plan,sort_keys=True)==json.dumps(fresh,sort_keys=True)
    assert plan['finite_order_proved'] and sphere_topology(faces)
    n=model['vertex_count'];perms=automorphisms(faces);solutions={};events=[];stats=Counter();unresolved=0
    version=fingerprint('solver')
    F=get_field(tuple(sorted(set(map(len,faces)))));alpha=from_expr(F.K.ext.as_expr()) if F.K else A(0)
    cache={}
    def coefficient(raw):
        key=tuple(raw)
        if key not in cache:
            v=A()
            for q in reversed(raw):v=v*alpha+A(Fraction(q))
            cache[key]=v
        return cache[key]
    M={}
    for f in faces:
        for i,j in combinations(range(len(f)),2):M[tuple(sorted((f[i],f[j])))]=chord(len(f),j-i)
    seed=faces[plan['seed_face']];zero=A(0);one=A(1)
    points={seed[0]:(zero,zero,zero),seed[1]:(one,zero,zero),seed[2]:(one+cosine(2,len(seed)),sine(2,len(seed)),zero)}
    a=one+2*cosine(2,len(seed))
    for k in range(3,len(seed)):points[seed[k]]=add(points[seed[k-3]],scale(sub(points[seed[k-1]],points[seed[k-2]]),a))
    def snapshot(complete=False,reason=None):
        return dict(schema='srp-realization-result-v1',candidate_id=cid,input_faces_sha256=hashlib.sha256(json.dumps(faces,separators=(',',':')).encode()).hexdigest(),
                    search_complete=complete,certified_realization_count=len(solutions),count_is_exact=complete,
                    solver_fingerprint=version,
                    count_including_mirror_images=sum(2 if v['chiral'] else 1 for v in solutions.values()),
                    equivalence='Euclidean isometries including reflections, and face-complex automorphisms',
                    arithmetic='FLINT qqbar exact real algebraic numbers',reason=reason,seconds=time.monotonic()-start,
                    stats=dict(stats),automorphism_count=len(perms),unresolved_leaves=unresolved,
                    realizations=list(solutions.values()),branch_events=events)
    def save():
        if output is not None:atomic(output,snapshot())
    def leaf(path,step,reason,**extra):
        stats[reason]+=1;events.append(dict(path=path,step=step,reason=reason,**extra));save()
    def bad_new(P,v):
        for u in P:
            if u==v:continue
            value=norm(sub(P[u],P[v]))
            if not value:return 'coincident_vertices'
            pair=tuple(sorted((u,v)))
            if pair in M and value!=M[pair]:return 'inconsistent_distance'
        return None
    def recurse(P,index,path):
        nonlocal unresolved
        if time.monotonic()>=deadline:raise TimeoutError
        stats['nodes']+=1
        if index==len(plan['order']):
            assert len(P)==n
            for (a,b),value in M.items():assert norm(sub(P[a],P[b]))==value
            ps=[P[v] for v in range(n)];verdict=admissible(faces,ps)
            if not verdict['complete']:
                unresolved+=1;leaf(path,index,'admissibility_unresolved');return
            if not verdict['admissible']:
                leaf(path,index,verdict['reason'],certificate=verdict);return
            D=[[norm(sub(x,y)) for y in ps] for x in ps];code=canonical(D,perms)
            rid=hashlib.sha256(json.dumps(code,separators=(',',':')).encode()).hexdigest()
            if rid not in solutions:
                solutions[rid]=dict(realization_id=rid,branch_path=path,chiral=chiral(ps,D,perms),
                    coordinates_exact=[[x.text() for x in p] for p in ps],coordinates_approx=[[float(x) for x in p] for p in ps],
                    squared_distances=[[x.text() for x in row] for row in D],admissibility=verdict)
            leaf(path,index,'admissible',realization_id=rid);return
        step=plan['order'][index];v=step['vertex']
        if step['kind']=='affine':
            point=(zero,zero,zero)
            for u,raw in step['weights'].items():point=add(point,scale(P[int(u)],coefficient(raw)))
            child=dict(P);child[v]=point;bad=bad_new(child,v)
            if bad:leaf(path,index,bad);return
            recurse(child,index+1,path);return
        x,y,z=step['anchors'];U=sub(P[y],P[x]);V=sub(P[z],P[x]);N=cross(U,V);delta=norm(N)
        if not delta:
            # Guaranteed support cannot be collinear in an injective extension.
            leaf(path,index,'impossible_collinear_support');return
        uu,vv,uv=norm(U),norm(V),dot(U,V)
        rx,ry,rz=[M[tuple(sorted((v,u)))] for u in (x,y,z)]
        b1=(rx+uu-ry)/2;b2=(rx+vv-rz)/2
        p=(vv*b1-uv*b2)/delta;q=(uu*b2-uv*b1)/delta
        foot=add(scale(U,p),scale(V,q));height=rx-norm(foot)
        if height.sign()<0:leaf(path,index,'negative_height');return
        origin=add(P[x],foot)
        signs=(0,) if not height else (-1,1)
        offset=scale(N,(height/delta).sqrt())
        for sign in signs:
            child=dict(P);child[v]=add(origin,scale(offset,sign));newpath=path+[sign];bad=bad_new(child,v)
            if bad:leaf(newpath,index,bad);continue
            recurse(child,index+1,newpath)
    try:
        save();recurse(points,0,[]);result=snapshot(unresolved==0,'finite_tree_exhausted' if not unresolved else 'admissibility_unresolved')
    except TimeoutError:result=snapshot(False,'time_limit')
    if output is not None:atomic(output,result)
    return result

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('model',type=Path);p.add_argument('--seconds',type=float,default=120);p.add_argument('--output',type=Path,required=True);a=p.parse_args()
    result=enumerate_model(json.loads(a.model.read_text()),a.seconds,a.output)
    print(json.dumps({k:result[k] for k in ['candidate_id','search_complete','certified_realization_count','reason','seconds','stats']}),flush=True)
