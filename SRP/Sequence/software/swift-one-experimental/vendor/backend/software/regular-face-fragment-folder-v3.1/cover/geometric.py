"""Compile face-list construction steps into direct panel and sphere interval operations."""
from collections import defaultdict
from functools import lru_cache
from itertools import combinations
from pathlib import Path
from fractions import Fraction
from hashlib import sha256
import argparse
import json
import math
import subprocess
import sys
import os
import tempfile

from flint import arb, ctx

HERE=Path(__file__).resolve().parent
OUT=HERE.parents[1]
V1=OUT/'regular-face-fold-compiler-v1'
sys.path.insert(0,str(V1))
from planner import compile_faces, normalize
from pivots import safe_pivot
from transfers import alternating
from pentagon import supports as pentagon_supports, sign_call
NATIVE=OUT/'regular-face-staged-runner-adaptive-v7/native'
CENSUS=OUT/'srp-census-realizer-v12/inputs/pass81-candidates.jsonl'


def edge(a,b):
    return tuple(sorted((a,b)))


def outward_endpoints(a):
    a=arb(a)
    if not a.is_finite():raise ValueError('Nonfinite algebraic interval coefficient')
    lo=float(a.lower());hi=float(a.upper())
    while not arb(lo)<=a: lo=math.nextafter(lo,-math.inf)
    while not arb(hi)>=a:hi=math.nextafter(hi,math.inf)
    return lo,hi


def literal(a):
    lo,hi=outward_endpoints(a)
    return f'I{{{lo:.17g},{hi:.17g}}}'


@lru_cache(None)
def polygon(n):
    a=arb.pi()/n; co=(2*a).cos();si=(2*a).sin()
    x,y,dx,dy=map(arb,(0,0,1,0));vertices=[]
    for _ in range(n):
        vertices.append((x,y));x,y=x+dx,y+dy;dx,dy=dx*co-dy*si,dx*si+dy*co
    return vertices


def affine(f,abc,v):
    coords=polygon(len(f));A,B,C,X=[coords[f.index(i)] for i in (*abc,v)]
    x,y=B[0]-A[0],B[1]-A[1];u,w=C[0]-A[0],C[1]-A[1]
    h,k=X[0]-A[0],X[1]-A[1];det=x*w-y*u
    return (h*w-k*u)/det,(x*k-y*h)/det


def whole_body_disk_map(faces,plan):
    """Validate original disk labels and cycles against the supplied whole body."""
    labels,body,_=normalize(plan['whole_body_faces'])
    local_labels=plan['disk_to_input_labels']; ids=plan['face_ids']
    if len(local_labels)!=len(set(local_labels)) or len(ids)!=len(faces) or len(ids)!=len(set(ids)):
        raise ValueError('Invalid disk map for whole-body bounds')
    original={v:i for i,v in enumerate(labels)}
    if any(v not in original for v in local_labels) or set().union(*faces)!=set(range(len(local_labels))):
        raise ValueError('Disk labels do not match whole-body labels')
    vertices=[original[v] for v in local_labels]
    local={v:i for i,v in enumerate(vertices)}
    for i,f in zip(ids,faces):
        if not 0<=i<len(body) or len(f)!=len(body[i]):
            raise ValueError('Disk face does not match whole-body face')
        cycle=[vertices[v] for v in f]
        if not any(cycle==(side+side)[j:j+len(side)] for side in (body[i],body[i][::-1]) for j in range(len(side))):
            raise ValueError('Disk boundary order does not match whole-body face')
    return body,local


def whole_body_tip_ranges(faces,plan):
    """Necessary squared tip distances across a unit hinge, including folds of 0 and pi.

    In each regular face, use the SAME directed edge as x-axis. Its tip has
    fixed axial coordinate x and distance h from that axis. Rotating the
    panels about the hinge gives (x1-x2)^2+h1^2+h2^2-2*h1*h2*cos(theta).
    Neither hinge vertex has to belong to the disk.
    """
    body,local=whole_body_disk_map(faces,plan)
    incident=defaultdict(list)
    for i,f in enumerate(body):
        for a,b in zip(f,f[1:]+f[:1]):
            incident[edge(a,b)].append(i)
    disk_ids=set(plan['face_ids'])
    fixed={edge(a,b) for f in faces for a,b in combinations(f,2)}
    rows=[]
    for (a,b),adjacent in sorted(incident.items()):
        i,j=adjacent
        if i in disk_ids and j in disk_ids:continue
        tips=[]
        for fi in (i,j):
            f=body[fi]; n=len(f); origin=f.index(a)
            sign=1 if f[(origin+1)%n]==b else -1
            tips.append([(local[v],polygon(n)[(sign*(k-origin))%n])
                         for k,v in enumerate(f) if v in local and v not in (a,b)])
        for u,(x,h) in tips[0]:
            for v,(y,k) in tips[1]:
                pair=edge(u,v)
                if u==v or pair in fixed:continue
                dx=x-y; d=abs(h)-abs(k); s=abs(h)+abs(k)
                low=outward_endpoints(dx*dx+d*d)[0]
                high=outward_endpoints(dx*dx+s*s)[1]
                rows.append(dict(pair=pair,faces=(i,j),hinge=(a,b),lo=max(0.,low),hi=high))
    return rows


def generate(faces, plan, *, height_limit=7,end=None,crossings=True,stars=True,signature_pairs=(),fold_dimensions=2,pentagons=True,project_terminal=False):
    # The v1 compiler's normalization includes orientation, not just names.
    labels=sorted(set().union(*faces))
    if labels!=list(range(len(labels))): raise ValueError('Expected consecutive disk labels')
    half=defaultdict(list); stars0=defaultdict(dict)
    for fi,f in enumerate(faces):
        for j,v in enumerate(f):
            u,w=f[(j+1)%len(f)],f[j-1];stars0[v][u]=(w,fi);half[edge(v,u)].append((v,u))
    if any(len(h)>2 or len(h)==2 and h[0]!=h[1][::-1] for h in half.values()):raise ValueError('Expected coherently oriented faces')
    links={}
    for v,star in stars0.items():
        h=min(star);todo=[]
        while h in star and all(i!=h for i,_,_ in todo):
            t,fi=star[h];todo.append((h,t,fi));h=t
        if h==todo[0][0] and len(todo)==len(star):links[v]=todo

    schedule=plan['schedule'];steps=schedule['witness']['steps']
    distance={}; edges=set();neighbors=defaultdict(set)
    for f in faces:
        for j,k in combinations(range(len(f)),2):
            gap=min(k-j,len(f)+j-k)
            distance.setdefault(edge(f[j],f[k]), (len(f),gap) if gap>1 else (3,1))
            if gap==1:
                edges.add(edge(f[j],f[k]));neighbors[f[j]].add(f[k]);neighbors[f[k]].add(f[j])
    def lensq(i,j):
        n,g=distance[edge(i,j)]
        if g==1:return arb(1)
        return ((arb.pi()*g/n).sin()/(arb.pi()/n).sin())**2
    def L(i,j):
        if edge(i,j) not in distance:return 'I{-1,-1}'
        if distance[edge(i,j)][1]==1:return 'C(1)'
        return literal(lensq(i,j))
    n=len(labels);folds=len(schedule['seed_folds'])
    if folds!=fold_dimensions:raise ValueError('Fold count differs from declared chart dimension')
    origin=faces[schedule['face']];placed=set(origin);height=0;fold=0
    lines=['#include "geometric.hpp"','#include "words.hpp"',f'static const int nvertices={n};',
           f'static const int nf={len(faces)}, foldcount={folds};',f'static const int face[{len(faces)}][{max(map(len,faces))}]= {{'+','.join('{'+','.join(map(str,f))+'}' for f in faces)+'};',
           'template<class S> struct Eval { Vec<S> p[nvertices]; S co[foldcount],si[foldcount]; S d[nvertices][nvertices]; Words input,output; int word; I heights[7];\n S get(int i,int j){return i<j?d[i][j]:d[j][i];}\n S &at(int i,int j){return i<j?d[i][j]:d[j][i];}',
           'bool run(){']
    for i,(x,y) in zip(origin,polygon(len(origin))):
        lines.append(f'p[{i}]={{S({literal(x)}),S({literal(y)}),S(C(0))}};')
    for a,b in combinations(origin,2):lines.append(f'at({a},{b})=S({L(a,b)});')
    lines.append('return s0();}')
    checks=[];considered=set();height_list=[];pentagon_rules=[]
    tip_bounds={}
    tip_witnesses=whole_body_tip_ranges(faces,plan) if 'whole_body_faces' in plan else []
    for row in tip_witnesses:
        key=row['pair']
        lo,hi=tip_bounds.get(key,(0.,math.inf))
        tip_bounds[key]=(max(lo,row['lo']),min(hi,row['hi']))
    curvature={v:v in links and sum((Fraction(len(f)-2,len(f)) for f in faces if v in f),Fraction(0))<2 for v in neighbors}
    def emit_checks(new,used,stage):
        nonlocal considered
        for (i,j),(lo,hi) in sorted(tip_bounds.items()):
            if i not in placed or j not in placed or (i not in new and j not in new):continue
            if lo>hi:
                lines.append('return false;  // incompatible necessary whole-body hinge ranges')
            else:
                bound=f'I{{{lo:.17g},{hi:.17g}}}'
                lines.append(f'if(misses(get({i},{j}),{bound}))return false;')
            checks.append((stage,'whole_body_tip',i,j))
        for i in new:
            for j in sorted(placed):
                key=edge(i,j)
                if i==j or key not in distance or key in considered:continue
                considered.add(key)
                if key in used:continue
                lines.append(f'if(misses(get({i},{j}),{L(i,j)}))return false;')

                lines.append(f'if(chord_miss(p[{i}],p[{j}],{L(i,j)}))return false;')
                checks.append((stage,'chord',i,j))
        if stars:
            for v in sorted(placed):
                if not curvature[v]:continue
                for tet in combinations(sorted(neighbors[v]&placed),4):
                    if not (set((v,*tet))&new):continue
                    args=','.join(f'p[{k}]' for k in (v,*tet))
                    lines.append(f'if(interior({args}))return false;')
        if crossings:
            for v in sorted(placed):
                rays=[(u,w) for u,(w,fi) in stars0[v].items() if u in placed and w in placed]
                for (a,b),(c,d) in combinations(rays,2):
                    support={v,a,b,c,d}
                    if len(support)!=5 or not new&support:continue
                    args=','.join(f'p[{i}]' for i in (v,a,b,c,d))
                    lines.append(f'if(sectors_cross({args}))return false;')
            for fi,f in enumerate(faces):
                group=set(f)
                if not group<=placed:continue
                tested=[f'{{{a},{b}}}' for a,b in sorted(edges) if a in placed and b in placed
                        and not {a,b}&group and new.intersection(group|{a,b})]
                if tested:
                    pairs=','.join(tested)
                    lines.append(f'if(crosses_face(p,face[{fi}],{len(f)},{{{pairs}}}))return false;')
    affines={}
    def panel(fi,anchors):
        f=faces[fi]
        for v in f:
            if v in placed:continue
            a,b,c=anchors; w1,w2=affine(f,anchors,v)
            affines[v]=([a,b,c],[f'S({literal(1-w1-w2)})',f'S({literal(w1)})',f'S({literal(w2)})'])
            lines.append(f'p[{v}]=p[{a}]+S({literal(w1)})*(p[{b}]-p[{a}])+S({literal(w2)})*(p[{c}]-p[{a}]);')
        placed.update(f)
    count=0
    projected=False
    for stage,s in enumerate(steps):
        if end is not None and stage>end: break
        op=s['op']
        if op=='three_spheres' and height>=height_limit:break
        count+=1;lines.append(f'bool s{stage}(){{')
        old=placed.copy();used=set();affines={}
        if op=='fold':
            parent,child=faces[s['from_face']],faces[s['to_face']]
            if not set(parent)<=placed:raise ValueError('Unplaced parent hinge face')
            if len(set(child)&placed)!=2:raise ValueError('A fold requires just its two known hinge endpoints')
            a,b=s['edge']
            if parent[(parent.index(a)+1)%len(parent)]!=b:a,b=b,a
            q=child.index(b);cy=child[q:]+child[:q]
            if cy[1]!=a:raise ValueError('Hinge orientation')
            u,v,w=parent[:3];din=literal((2*arb.pi()/len(parent)).sin())
            # Written as actual child cyclic coordinates relative to b->a.
            lines+= [f'auto E=p[{b}]-p[{a}]; auto N=(S(C(1))/S({din}))*cross(p[{v}]-p[{u}],p[{w}]-p[{v}]);',
                     f'auto M=co[{fold}]*N-si[{fold}]*cross(E,N); auto Y=cross(M,p[{a}]-p[{b}]);']
            for k,(x,y) in zip(cy,polygon(len(cy))):
                if k in placed:continue
                lines.append(f'p[{k}]=p[{b}]+S({literal(x)})*(p[{a}]-p[{b}])+S({literal(y)})*Y;')
            placed.update(child);fold+=1
            used.update(edge(i,j) for i,j in combinations(child,2))
        elif op=='panel':
            f=faces[s['face']]
            if len(set(s['anchors']))!=3 or not set(s['anchors'])<=placed.intersection(f):raise ValueError('Invalid panel anchors')
            panel(s['face'],s['anchors'])
            used.update(edge(v,j) for v in set(f)-old for j in (*s['anchors'],*(set(f)-old)) if v!=j)
        elif op=='contact':
            v=s['vertex'];star=links[v];given=set(s['faces'])
            if not alternating([len(faces[j]) for _,_,j in star]) or not all(set(faces[j])<=placed for j in given):
                raise ValueError('The four-sector transfer is not justified')
            j=next(j for j in range(4) if {star[j][2],star[(j+1)%4][2]}==given)
            a,b,c,d=[star[(j+k)%4][0] for k in range(4)]
            ns=[len(faces[star[(j+k)%4][2]]) for k in range(2)]
            aaa,bbb=((-2*arb.pi()/m).cos()*(-1) for m in ns)
            # Only the half-turn is applied when valid in the input's star; its
            # numerator uses AB,BC prescribed sector dot products.
            lines.append(f'auto axis=p[{a}]-p[{v}]+(p[{c}]-p[{v}]);')
            lines.append(f'auto point=p[{v}]+(S({literal(2*(aaa+bbb))})/norm(axis))*axis-(p[{b}]-p[{v}]);')
            if d in placed:lines.append(f'if(misses(norm(point-p[{d}]),C(0)))return false;')
            else:
                lines.append(f'p[{d}]=point;');placed.add(d)
                lines.append(f'S alpha=S({literal(2*(aaa+bbb))})/(S(C(4))-get({a},{c}));')
                affines[d]=([a,c,v,b],['alpha','alpha','S(C(2))-S(C(2))*alpha','S(C(-1))'])

            for u,w,fi in star:
                f=faces[fi]
                if set(f)-placed:panel(fi,[v,u,w])
            used.add(edge(v,d))
        elif op=='three_spheres':
            v=s['vertex'];a,b,c=s['anchors']
            if v in placed or not {a,b,c}<=placed or not safe_pivot((a,b,c),v,distance):
                raise ValueError('Unverified three-sphere lift')
            for _ in range(3):
                if distance.get(edge(a,b)) is not None and distance.get(edge(a,b))==distance.get(edge(a,c)):break
                a,b,c=b,c,a
            args=[L(i,j) for i,j in ((a,b),(a,c),(b,c),(v,a),(v,b),(v,c))]
            same01=distance.get(edge(a,b)) is not None and distance.get(edge(a,b))==distance.get(edge(a,c))
            same12=distance[edge(v,b)]==distance[edge(v,c)]
            ctr=[]
            for i,j in ((a,b),(a,c),(b,c)):
                ctr.append('S('+L(i,j)+')' if edge(i,j) in distance else f'strongest(norm(p[{i}]-p[{j}]),get({i},{j}))')
            bounds=''
            if same01:
                L2,ra,rb,rc=[lensq(i,j) for i,j in ((a,b),(v,a),(v,b),(v,c))]
                me=(L2+ra-rb)/(2*ra.sqrt());mf=(L2+ra-rc)/(2*ra.sqrt())
                swing=((L2-me**2)*(L2-mf**2)).sqrt()
                if swing.is_finite():
                    lo=arb(0) if same12 else 2*(L2-me*mf-swing)
                    hi=2*(L2-me*mf+swing)
                    bounds=','+literal(lo)+','+literal(hi)
            lines.append(f'auto q=lift(p[{a}],p[{b}],p[{c}],'+','.join(ctr+args[3:])+','+str(same01).lower()+','+str(same12).lower()+bounds+');')
            lines+=['if(!q.possible)return false;', 'if(++branches%256==0 && chrono::steady_clock::now()>=deadline){expired=true;return true;}']
            rules=pentagon_supports(faces,edges,placed,v,(a,b,c)) if pentagons else []
            if rules:
                lines.append('unsigned allowed=3;')
                for rule in rules:
                    lines.append(f'allowed&={sign_call(rule,a)};if(!allowed)return false;')
                pentagon_rules.extend(dict(stage=stage,prefix_heights=height,**rule) for rule in rules)
            tail=steps[stage+1:]
            terminal=(len(tail)==2 and tail[0]['op']=='three_spheres' and tail[1]['op']=='panel' and
                      any(set(rule['pentagon'])==set(faces[tail[1]['face']]) and
                          rule['pentagon'][2]==tail[0]['vertex'] for rule in rules))
            if terminal and project_terminal:
                lines.append('output.put(word);return true;}')
                projected=True
                break
            lines.append(f'int oldword=word;for(int i=0;i<2;++i){{word=(oldword&((1<<{height})-1))|(i<<{height});if(!input.compatible(word,{height+1}))continue;')
            if rules:
                lines.append('if(!(allowed&(1u<<i)))continue;')
            if terminal:
                # A coarse cell needs only a necessary test. The driver carries
                # every incoming sign into its children on subdivision.
                lines.append('if(use_projected_parent){output=input;word=oldword;return true;}')
            lines.append(f'p[{v}]=physical_point(q.base+(i?S(C(-1)):S(C(1)))*q.offset,p[{a}],{L(v,a)});')
            height_list.append(v);height+=1;placed.add(v);used.update(edge(v,j) for j in (a,b,c))
        else: raise ValueError(op)
        new=placed-old
        if op=='three_spheres':lines.append('auto valid=[&](){')
        sequence=list(affines)+sorted(new-set(affines))
        available=set(old)
        for w in sequence:
            for j in sorted(available):
                lines.append(f'at({w},{j})=norm(p[{w}]-p[{j}]);')
                if edge(w,j) in distance:
                    lines.append(f'if(misses(get({w},{j}),{L(w,j)}))return false;at({w},{j})=S({L(w,j)});')
                if w in affines:
                    refs,coeff=affines[w]
                    def dv(i,j):return 'S(C(0))' if i==j else f'get({i},{j})'
                    terms=' + '.join(f'({k})*{dv(u,j)}' for u,k in zip(refs,coeff))
                    correction=' + '.join(f'({coeff[i]})*({coeff[k]})*{dv(refs[i],refs[k])}' for i,k in combinations(range(len(refs)),2))
                    lines.append(f'if(!meet(at({w},{j}),({terms})-({correction})))return false;')
            if op=='three_spheres':
                lines.append(f'DistanceLift<S> dl(get({a},{b}),get({a},{c}),get({b},{c}),{L(w,a)},{L(w,b)},{L(w,c)},{str(same01).lower()},{str(same12).lower()});')
                lines.append(f'if(finite(dl.h2)&&dl.h2.u<0)return false;auto N=cross(p[{b}]-p[{a}],p[{c}]-p[{a}]);')
                lines.append(f'bad=false;if(export_fiber)heights[{height-1}]=C(i?-1.:1.)*rootI(value(dl.h2)*value(dl.n2));')
                for j in sorted(available-set((a,b,c))):
                    lines.append(f'if(!dl.extension(get({a},{j}),get({b},{j}),get({c},{j}),{L(w,a)},dot(p[{j}]-p[{a}],N),i,at({w},{j})))return false;')
            available.add(w)
        emit_checks(new,used,stage)
        lines.append(f'return s{stage+1}();')
        if op=='three_spheres':
            lines.append(f'}}; valid(); if(expired)break; if(first_sign_only){{if(output.any())break; input.exclude_prefix(word,{height});}}}}word=oldword;return false;')
        lines.append('}')
    if project_terminal and not projected:raise ValueError('No supported terminal pentagon on this schedule')
    if height>7:raise ValueError('Signed-word cover currently supports up to seven heights')
    curves=plan.get('priority_closures',{}).get('conditions',[])
    if len(curves)==2 and all(set(row['pair'])<=placed for row in curves):
        fs=','.join(f'norm(p[{a}]-p[{b}])-S({L(a,b)})' for a,b in (r['pair'] for r in curves))
        pair=f'if(pair_test({fs},word))return false;'
    else: pair=''
    outside=''
    outside_info=None
    if 'whole_body_faces' in plan and len(placed)==n:
        from extension_prefix import compile_prefix
        helper,outside_info=compile_prefix(plan,plan['whole_body_faces'])
        lines.insert(2,helper)
        outside='if(!prefix_possible(p))return false;'
    extra=''
    for a,b in signature_pairs:
        if a not in placed or b not in placed:raise ValueError('Signature outside constructed fragment')
        extra+=f"*exported<<' '<<get({a},{b}).l<<' '<<get({a},{b}).u;"
    lines.append(f"""bool s{count}(){{{pair}{outside}output.put(word);if(export_fiber){{*exported<<export_id<<' '<<word;for(int h=0;h<{height};++h)*exported<<' '<<heights[h].l<<' '<<heights[h].u;{extra}*exported<<'\\n';}}return true;}}"""+'};')
    lines.append(f'static const int heightcount={height};')
    lines.append('#include "driver.hpp"')
    if pentagon_rules:
        lines.insert(2,'static const I pentagon_cos72='+literal((arb(5).sqrt()-1)/4)+';\n'+(HERE/'pentagon.hpp').read_text())
    info=dict(stages=count,sign_vertices=height_list,checks=checks,placed=sorted(placed),faces=faces,
              supported_pentagons=pentagon_rules)
    if 'whole_body_faces' in plan:
        info.update(scope='disk placements extendible to the whole body must satisfy these necessary bounds',
                    whole_body_faces_sha256=sha256(json.dumps(plan['whole_body_faces'],separators=(',',':')).encode()).hexdigest(),
                    whole_body_tip_witnesses=tip_witnesses)
        if outside_info is not None:info['outside_spheres']=outside_info
    if projected:info['scope']='Conservative projection onto the earlier sphere signs; every surviving terminal orientation still needs reconstruction.'
    return '\n'.join(lines)+'\n',info

def build(faces,plan,directory,*,height_limit=7,end=None,stars=True,crossings=True,signature_pairs=(),pentagons=True):
    directory=Path(directory);directory.mkdir(parents=True,exist_ok=True)
    with ctx.workprec(160):cpp,info=generate(faces,plan,height_limit=height_limit,end=end,stars=stars,crossings=crossings,signature_pairs=signature_pairs,pentagons=pentagons)
    if end is None and 'disk_faces' in plan and 'whole_body_faces' in plan and len(info['placed'])==len(plan['disk_vertices']):
        from early_arm import inject
        cpp,info['early_arm']=inject(cpp,plan)
    key=sha256((cpp+(HERE/'quadratic.hpp').read_text()+(HERE/'affine.hpp').read_text()+(HERE/'words.hpp').read_text()+(HERE/'geometric.hpp').read_text()+(HERE/'driver.hpp').read_text()+(NATIVE/'interval_kernel.hpp').read_text()+(NATIVE/'jet_kernel.hpp').read_text()).encode()).hexdigest()
    cache=Path(tempfile.gettempdir())/'srp-fragment-geometric'/key;cache.mkdir(parents=True,exist_ok=True)
    exe=cache/'cover'
    if not exe.exists():
        src=cache/'model.cpp';src.write_text(cpp);tmp=cache/f'build-{os.getpid()}'
        # Disable floating-point contraction and optimizations that assume no NaN.
        subprocess.run(['c++','-O3','-std=c++17','-ffp-contract=off','-fno-fast-math','-I'+str(HERE),'-I'+str(NATIVE),str(src),'-o',str(tmp)],check=True)
        tmp.replace(exe)
    (directory/'model.cpp').write_text(cpp);(directory/'model.json').write_text(json.dumps(dict(key=key,**info),indent=2))
    return exe,key


if __name__=='__main__':
    cli=argparse.ArgumentParser();cli.add_argument('--case',default='C50');cli.add_argument('--plan',type=Path)
    cli.add_argument('--out',type=Path,required=True);cli.add_argument('--end',type=int)
    cli.add_argument('--depth',type=int,default=10);cli.add_argument('--seconds',type=float,default=30)
    cli.add_argument('--heights',type=int,default=7);cli.add_argument('--jets',type=int,default=10)
    cli.add_argument('--no-stars',action='store_true');cli.add_argument('--no-crossing',action='store_true')
    a=cli.parse_args();p=json.loads(a.plan.read_text()) if a.plan else compile_faces(json.loads(CENSUS.read_text().splitlines()[int(a.case[1:])-1])['faces'])[0]
    exe,key=build(p.get('disk_faces',p.get('normalized_faces')),p,a.out,height_limit=a.heights,end=a.end,stars=not a.no_stars,crossings=not a.no_crossing)
    cp=a.out/'state.json'; inp='root'; prior=None
    if cp.exists():
        prior=json.loads(cp.read_text())
        if key!=prior['key']:raise ValueError('Different circuit')
        inp=a.out/prior['frontier']
        if prior['complete'] or (a.depth<=prior['depth'] and not prior['interrupted']): print(prior);sys.exit()
    from uuid import uuid4
    fresh=a.out/(uuid4().hex+'.cells')
    proc=subprocess.run([exe,inp,fresh,str(a.depth),str(a.seconds),str(a.jets)],check=True,stdout=subprocess.PIPE,text=True)
    rec=json.loads(proc.stdout);rec.update(key=key,frontier=fresh.name,depth=a.depth)
    if rec['initial']!=(prior['pending'] if prior else 4):raise ValueError('frontier length')
    temp=cp.with_suffix('.tmp');temp.write_text(json.dumps(rec,indent=2));temp.replace(cp)
    print(rec)
