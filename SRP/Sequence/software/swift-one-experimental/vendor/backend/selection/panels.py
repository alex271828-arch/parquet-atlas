"""Two one-parameter stars sharing a pinned regular face. No terminal pattern is assumed."""
from collections import defaultdict
from itertools import combinations
from pathlib import Path
import sys
from flint import arb,ctx

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'crosschart'))
from tail import affine,compiler,constant,expr,key,template

SPHERE_LIMIT = 10


def seeds(faces):
    """Return two contacts admitting independent complete-circle rotations on one panel."""
    incident=defaultdict(list)
    for i,f in enumerate(faces):
        for v in f:incident[v].append(i)
    def star(base,o):
        f=faces[base];members=incident[o]
        if len(members)!=4:return None
        adjacent=lambda face,v:[face[(face.index(v)+d)%len(face)] for d in (-1,1)]
        e,b=adjacent(f,o)
        def by_edge(u):
            return next((i for i in members if i!=base and u in adjacent(faces[i],o)),None)
        left,right=by_edge(e),by_edge(b)
        if left is None or right is None or left==right:return None
        opposite,=set(members)-{base,left,right}
        n,m=len(f),len(faces[left])
        if len(faces[right])!=m or len(faces[opposite])!=n or {n,m} not in ({3,4},{3,5}):return None
        x,=set(adjacent(faces[left],o))-{e};y,=set(adjacent(faces[right],o))-{b}
        if set(adjacent(faces[opposite],o))!={x,y}:return None
        if len(set([o,e,b,x,y]))!=5:return None
        return dict(o=o,e=e,f=b,x=x,y=y,side=left,other_side=right,opposite=opposite)
    for base,f in enumerate(faces):
        choices=[s for v in f if (s:=star(base,v)) is not None]
        for a,b in combinations(choices,2):
            sa=set().union(*(set(faces[a[i]]) for i in ('side','other_side','opposite')))
            sb=set().union(*(set(faces[b[i]]) for i in ('side','other_side','opposite')))
            if (sa & sb)-set(f): continue
            yield dict(base=base,stars=[a,b])


def prepare(faces,seed):
    base=seed['base'];f=faces[base]
    known=set(f);verts=set().union(*map(set,faces))
    lines=[f'p[{v}]=P{{{expr(x)},{expr(y)},0}};' for v,(x,y) in zip(f,template(len(f)))]
    seed_faces={base};nb=len(f);beta=-(arb.pi()*2/nb).cos();sb=(arb.pi()*2/nb).sin()
    for idx,w in enumerate(seed['stars']):
        o,e,b,x,y=[w[k] for k in ['o','e','f','x','y']]
        ni=len(faces[w['side']]);al=-(arb.pi()*2/ni).cos();si=(arb.pi()*2/ni).sin()
        bound=(1+al*beta-si*sb).union(1+al*beta+si*sb)
        if not bound>0:raise ValueError('No uniform contact inverse')
        lines += ['{',f'P e=neg(p[{e}],p[{o}]),f=neg(p[{b}],p[{o}]);',
                  f'P tan=times({expr(1/sb)},neg(f,times({expr(beta)},e)));',
                  f'P x=sum(times({expr(al)},e),times({expr(si)},sum(times(rot[{idx}].c,tan),times(rot[{idx}].s,cp(e,tan)))));',
                  f'A den=A(1)+dp(x,f);if(!clip(den,{constant(bound)}))return false;',
                  f'P y=neg(times({expr(al+beta)}/den,sum(x,f)),e);',
                  f'p[{x}]=sum(p[{o}],x);p[{y}]=sum(p[{o}],y);','}']
        known.update([x,y])
        for fi,abc in [(w['side'],[o,e,x]),(w['other_side'],[o,b,y]),(w['opposite'],[o,x,y])]:
            face=faces[fi];seed_faces.add(fi)
            for v in face:
                if v in known:continue
                l,r=affine(face,abc,v);a,c,d=abc
                lines.append(f'p[{v}]=sum(p[{a}],sum(times({expr(l)},neg(p[{c}],p[{a}])),times({expr(r)},neg(p[{d}],p[{a}]))));')
                known.add(v)
    used=set()
    for fi in seed_faces:used.update(key(i,j) for i,j in combinations(faces[fi],2))
    initial=[]
    for face in faces:
        for i,v in enumerate(face):
            for j,u in enumerate(face[:i]):
                ij=key(u,v)
                if u not in known or v not in known or ij in used:continue
                used.add(ij);g=min(i-j,len(face)-(i-j))
                length=arb(1) if g==1 else (arb.pi()*g/len(face)).sin()/(arb.pi()/len(face)).sin()
                lines.append(f'if(nonzero((distance(p[{u}],p[{v}])-{expr(length*length)}).range))return false;');initial.append(list(ij))
    incoming=[]
    tail,steps,reached=compiler(faces,known,limit=SPHERE_LIMIT,incoming=incoming,seed_faces=seed_faces)
    source=tail+'\nstatic bool keep(I t,I v,int c,int d){Positions p{};AC rot[]={trig_a(independent(t,0),c),trig_a(independent(v,1),d)};\n'
    source+='\n'.join(lines)+'\nreturn initial_geometry(p) && '+('step_0(p)' if steps else 'true')+';}\n'
    count=0;closures=[];geometry=[dict(row,prior_spheres=0) for row in incoming]
    for term in initial:closures.append(dict(bar=term,prior_spheres=0))
    for step in steps:
        if step['op']=='sphere':count+=1
        for pair in step['closure_bars']:closures.append(dict(bar=pair,prior_spheres=count))
        geometry.extend(dict(row,prior_spheres=count) for row in step['geometric_closures'])
    # A corner and the corresponding tip chord are the same physical condition.
    # A constructed chord is not promoted to an independent row by changing form.
    candidates=[dict(row,kind='bar') for row in closures]
    by_bar={tuple(sorted(row['bar'])):row for row in candidates}
    for row in geometry:
        if row['kind']=='four_anchor':candidates.append(row)
        elif (chord:=by_bar.get(tuple(row['equivalent_bar']))) is not None:
            chord['corner_form']=row
    candidates.sort(key=lambda row:row['prior_spheres'])
    return source,dict(coordinates=seed,seed_vertices=sorted(known),steps=steps,closing_equations=closures,
                       incoming_geometric_closures=incoming,geometric_closures=geometry,constraint_candidates=candidates,
                       selected_equations=closures[:2],reached_vertices=reached,vertices=len(verts),
                       whole_body_constructed=len(reached)==len(verts),signed_spheres=count,
                       reached_lift_limit=count>=SPHERE_LIMIT and len(reached)<len(verts),
                       independence='Not inferred from two distinct bars.')

def plans(faces):
    with ctx.workprec(192):
        return [prepare(faces,s)[1] for s in seeds(faces)]
