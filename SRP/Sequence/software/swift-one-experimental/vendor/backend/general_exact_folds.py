"""Exact two-hinge equations and finite metric blocking on fully reached face lists."""
import hashlib
from itertools import combinations
import json
from time import monotonic
from general_routes import exact_modules,fixed_geometry,save,summary
from general_folds import incidences,pair

def expression(x):return x.sexpr()
def read_value(z,s):
    return z.simplify(z.parse_smt2_string('(declare-const metric_value Real)(assert (= metric_value '+s+'))')[0].arg(1))

def midpoint_relations(vertices,lengths):
    """Two apices with identical distances to a four-unit-cycle force a parallelogram."""
    rows=[]
    for a,b,c,d in combinations(vertices,4):
        for x,y,u,v in ((a,b,c,d),(a,c,b,d),(a,d,b,c)):
            sides=[lengths.get(pair(i,j)) for i in (x,y) for j in (u,v)]
            if any(s is None for s in sides) or len({s.sexpr() for s in sides})!=1:continue
            anchors=(x,y,u,v);groups={}
            for p in sorted(set(vertices)-set(anchors)):
                profile=[lengths.get(pair(p,i)) for i in anchors]
                if any(r is None for r in profile):continue
                key=tuple(r.sexpr() for r in profile)
                if key in groups:
                    rows.append(dict(positive=[x,y],negative=[u,v],apices=[groups[key],p]));break
                groups[key]=p
    return rows

def regular_rims(faces,lengths):
    # We need any verified cycles, not all of them. A cycle basis in each
    # equal-radii component provides a small deterministic collection.
    import networkx as nx
    vertices=sorted(set().union(*map(set,faces)))
    edges={pair(v,f[(i+1)%len(f)]) for f in faces for i,v in enumerate(f)}
    answer={}
    for a,b in combinations(vertices,2):
        groups={}
        for v in vertices:
            if v in (a,b):continue
            x=lengths.get(pair(v,a));y=lengths.get(pair(v,b))
            if x is not None and y is not None:groups.setdefault((x.sexpr(),y.sexpr()),set()).add(v)
        for group in groups.values():
            if len(group)<5:continue
            graph=nx.Graph();graph.add_edges_from(sorted(e for e in edges if set(e)<=group))
            for cycle in nx.cycle_basis(graph):
                if len(cycle)<5:continue
                canonical=min(tuple(g[i:]+g[:i]) for g in (cycle,cycle[::-1]) for i in range(len(g)))
                answer.setdefault(canonical,dict(cycle=list(canonical),apices=[a,b]))
    return list(answer.values())

def local_sphere_rows(ray,offsets,r0,other_radii):
    """Three sphere equations valid at tangency and for collinear or repeated centers."""
    _,_,g=exact_modules()
    return [g.dot(ray,ray)==r0,*[2*g.dot(ray,u)==r0+g.dot(u,u)-r for u,r in zip(offsets,other_radii)]]

def exact_chart(faces,plan):
    z,m,g=exact_modules()
    simplify=z.simplify
    def add(x,y):return tuple(simplify(a+b) for a,b in zip(x,y))
    def scale(k,x):return tuple(simplify(k*a) for a in x)
    def sub(x,y):return add(x,scale(-1,y))
    def dot(x,y):return g.dot(x,y)
    def cross(x,y):return tuple(g.cross(x,y))
    shapes={};turns={}
    def template(n):
        if n in shapes:return
        equations=[];u=m.turn(n,equations)
        if equations:
            s=z.Tactic('qfnra-nlsat').solver();s.add(*equations)
            if s.check()!=z.sat:raise ArithmeticError('Unresolved exact regular-panel constant')
            u=s.model().eval(u)
        co=simplify(u/2);si=simplify(z.Sqrt(1-co**2));turns[n]=(-co,si)
        xy=[(g.Q(0),g.Q(0))];v=(g.Q(1),g.Q(0))
        for j in range(n-1):
            xy.append(add(xy[-1],v));v=(simplify(co*v[0]-si*v[1]),simplify(si*v[0]+co*v[1]))
        shapes[n]=xy
    for n in set(map(len,faces)):template(n)
    lengths={}
    for f in faces:
        for i,j in combinations(range(len(f)),2):
            r=sub(shapes[len(f)][i],shapes[len(f)][j]);k=pair(f[i],f[j]);q=dot(r,r)
            if k in lengths and not g.zero(q-lengths[k]):return {'impossible':'conflicting prescribed face chords', 'labels':k}
            lengths[k]=q
    vertices=sorted(set().union(*map(set,faces)))
    rims=regular_rims(faces,lengths)
    for item in rims:
        cycle=item['cycle'];n=len(cycle);template(n)
        for i,j in combinations(range(n),2):
            k=pair(cycle[i],cycle[j]);w=sub(shapes[n][i],shapes[n][j]);q=dot(w,w)
            if k in lengths and not g.zero(q-lengths[k]):
                return dict(impossible='conflicting measured chord on a derived regular rim',labels=k,rim=item)
            lengths[k]=q
        # Both apex projections are the circumcenter. If both squared
        # heights coincide, the distinctness of the two labels fixes opposite
        # signs. A zero height pins that apex to the center.
        a,b=item['apices'];R2=simplify(1/(2+2*turns[n][0]))
        h=[simplify(lengths[pair(p,cycle[0])]-R2) for p in (a,b)]
        item.update(radius_squared=R2.sexpr(),height_squared=[x.sexpr() for x in h])
        if any(g.positive(-x) for x in h):return dict(impossible='negative apex height at a derived regular rim',rim=item)
        if all(g.zero(x) for x in h):return dict(impossible='distinct apices both equal the rim center',rim=item)
        if g.zero(h[0]-h[1]) or any(g.zero(x) for x in h):
            k=pair(a,b);q=simplify(4*h[0] if g.zero(h[0]-h[1]) else h[0]+h[1])
            if k in lengths and not g.zero(q-lengths[k]):return dict(impossible='impossible apex separation at a derived regular rim',rim=item)
            lengths[k]=q
    identities=midpoint_relations(vertices,lengths)
    P={};constraints=[];variables=[];lifts=[];fold=0
    def fill(face,anc):
        f=shapes[len(face)];a,b,c=(f[face.index(i)] for i in anc);A,B,C=(P[i] for i in anc)
        u=sub(b,a);v=sub(c,a);den=simplify(u[0]*v[1]-u[1]*v[0])
        if g.zero(den):raise ArithmeticError('Collinear regular face template')
        for i,X in zip(face,f):
            if i in P:continue
            w=sub(X,a);k=simplify((w[0]*v[1]-w[1]*v[0])/den);l=simplify((u[0]*w[1]-u[1]*w[0])/den)
            P[i]=add(A,add(scale(k,sub(B,A)),scale(l,sub(C,A))))
    for kind,*args in plan['steps']+plan['extension_steps']:
        if kind=='base':
            f=faces[args[0]];P.update((v,(*xy,g.Q(0))) for v,xy in zip(f,shapes[len(f)]))
        elif kind=='fold':
            u,v,(a,b)=args;f,h=faces[u],faces[v]
            def corner(face):
                j=face.index(a);return next(k for k in (face[j-1],face[(j+1)%len(face)]) if k!=b)
            origin=P[a];axis=sub(P[b],origin);cf,sf=turns[len(f)];ch,sh=turns[len(h)]
            old=scale(simplify(1/sf),sub(sub(P[corner(f)],origin),scale(cf,axis)))
            co,si=z.Reals('fold_cos_%d fold_sin_%d'%(fold,fold));fold+=1;variables.extend([co,si])
            constraints.append(co*co+si*si==1)
            n=add(scale(co,old),scale(si,cross(axis,old)));t=corner(h)
            P[t]=add(origin,add(scale(ch,axis),scale(sh,n)));fill(h,(a,b,t))
        elif kind=='panel':fill(faces[args[0]],args[1])
        else:
            v,(a,b,c)=args
            if v in P:
                lifts.append(dict(target=v,kind='already determined by a previous panel'));continue
            found=False
            for row in identities:
                pos,neg=row['positive'],row['negative'];other=(set(pos)|set(neg))-{v}
                if v not in pos+neg or not other<=P.keys():continue
                if v in neg:pos,neg=neg,pos
                w=next(j for j in pos if j!=v)
                P[v]=sub(add(P[neg[0]],P[neg[1]]),P[w]);found=True
                lifts.append(dict(target=v,kind='midpoint',identity=row));break
            if not found:
                for item in rims:
                    cycle=item['cycle'];anchors=[j for j in cycle if j in P]
                    if v in cycle and len(anchors)>=3:
                        fill(cycle,anchors[:3]);found=True
                        lifts.append(dict(target=v,kind='regular rim',cycle=cycle,anchors=anchors[:3]));break
            if not found:
                # No minimum altitude or inverse pivot. These three coordinates
                # represent only the ray from this lift's first anchor, letting
                # an exceptional anchor triple leave a circle of possible rays.
                ray=z.Reals(' '.join('lift_%d_%d'%(len(lifts),j) for j in range(3)))
                variables.extend(ray)
                constraints.extend(local_sphere_rows(ray,[sub(P[i],P[a]) for i in (b,c)],lengths[pair(v,a)],[lengths[pair(v,i)] for i in (b,c)]))
                P[v]=add(P[a],ray);lifts.append(dict(target=v,kind='three-sphere ray',anchors=[a,b,c]))
    if set(P)!=set(vertices):raise ValueError('Incomplete chart cannot list whole bodies by exact blocking')
    for row in identities:
        a,b=row['positive'];c,d=row['negative']
        constraints.extend(x==y for x,y in zip(add(P[a],P[b]),add(P[c],P[d])))
    metric={}
    for a,b in combinations(vertices,2):
        w=sub(P[a],P[b]);r=dot(w,w);k=pair(a,b);metric[k]=r
        constraints.append(r==lengths[k] if k in lengths else r>0)
    return dict(points=P,metric=metric,unmeasured=[k for k in metric if k not in lengths],variables=variables,
                constraints=constraints,lengths=lengths,midpoints=identities,regular_rims=rims,lifts=lifts,vertices=vertices)

def full_matrix_pose(faces,vertices,lengths):
    """A complete labeled metric admits at most one congruence class; realize it exactly."""
    z,_,g=exact_modules()
    a,b,c=faces[0][:3]
    def length(i,j):return g.Q(0) if i==j else lengths[pair(i,j)]
    width=g.S(z.Sqrt(length(a,b)))
    X={i:g.S((length(a,i)+length(a,b)-length(b,i))/(2*width)) for i in vertices}
    cy2=g.S(length(a,c)-X[c]**2)
    if not g.positive(cy2):raise ArithmeticError('Degenerate seed face in a regular metric')
    cy=g.S(z.Sqrt(cy2))
    Y={i:g.S((length(a,i)+length(a,c)-length(c,i)-2*X[c]*X[i])/(2*cy)) for i in vertices}
    H={i:g.S(length(a,i)-X[i]**2-Y[i]**2) for i in vertices}
    if any(g.positive(-x) for x in H.values()):return None
    tip=next((i for i in vertices if g.positive(H[i])),None)
    if tip is None:return None # A coplanar metric has zero body volume.
    z0=g.S(z.Sqrt(H[tip]))
    P={}
    for i in vertices:
        h=g.S((length(a,i)+length(a,tip)-length(i,tip)-2*X[i]*X[tip]-2*Y[i]*Y[tip])/(2*z0))
        if not g.zero(h**2-H[i]):return None
        P[i]=[X[i],Y[i],h]
    for (i,j),r in lengths.items():
        d=g.sub(P[i],P[j])
        if not g.zero(g.dot(d,d)-r):return None
    return P

def exact_solve(faces,selection,out,deadline,max_candidates,require_exposure,old=None):
    z,m,g=exact_modules();faces=m.orient(faces)
    data=exact_chart(faces,selection)
    if 'impossible' in data:
        ledger=out/'fold-exact.json';save(ledger,dict(chart=selection,contradiction=data))
        return dict(summary('absent',[],[]),contradiction=data,evidence=['fold-exact.json'],
                    exact_ledger_sha256=hashlib.sha256(ledger.read_bytes()).hexdigest())
    solver=z.Tactic('qfnra-nlsat').solver()
    solver.add(*(z.simplify(c) for c in data['constraints']))
    smt=solver.sexpr().encode();formula=out/'fold-equations.smt2';formula.write_bytes(smt)
    sig=hashlib.sha256(smt).hexdigest();log=[];poses=[];pending=[];problem_blocks=0
    if not data['unmeasured']:
        P=full_matrix_pose(faces,data['vertices'],data['lengths'])
        if P is None:status,certificate='excluded',dict(reason='the required full metric has no positive-volume realization in three dimensions')
        else:status,certificate=fixed_geometry(faces,P,deadline,require_exposure)
        if status=='admissible':
            poses.append(dict(id=1,vertex_order=data['vertices'],coordinates_exact=[[expression(x) for x in P[i]] for i in data['vertices']],
                              squared_distances_exact=[data['lengths'][pair(i,j)].sexpr() for i,j in combinations(data['vertices'],2)],geometry=certificate))
        if status=='open':pending=[certificate]
        ledger=out/'fold-exact.json';save(ledger,dict(formula_sha256=sig,chart=selection,regular_rims=data['regular_rims'],
            midpoint_rules=data['midpoints'],method='complete labeled distance matrix, exact reconstruction modulo reflection',
            distances=[[i,j,q.sexpr()] for (i,j),q in data['lengths'].items()],decision=status,certificate=certificate))
        return dict(summary('open' if pending else 'enumerated' if poses else 'absent',poses,pending),evidence=['fold-exact.json','fold-equations.smt2'],
                    exact_ledger_sha256=hashlib.sha256(ledger.read_bytes()).hexdigest())

    def block(values):
        solver.add(z.Or([data['metric'][k]!=v for k,v in zip(data['unmeasured'],values)]))
    checkpoint=out/'fold-checkpoint.json';prior=None
    if checkpoint.exists():
        prior=json.loads(checkpoint.read_bytes())
        if old and old.get('exact_ledger_sha256'):
            ledger=out/'fold-exact.json'
            if hashlib.sha256(ledger.read_bytes()).hexdigest()!=old['exact_ledger_sha256']:raise ValueError('Changed exact fold ledger')
    elif old and old.get('exact_ledger_sha256'):
        ledger=out/'fold-exact.json'
        if hashlib.sha256(ledger.read_bytes()).hexdigest()!=old['exact_ledger_sha256']:raise ValueError('Changed exact fold ledger')
        prior=dict(json.loads(ledger.read_bytes()),poses=old['realizations'])
    if prior is not None:
        if prior['formula_sha256']!=sig:raise ValueError('Exact fold equations differ on resume')
        poses=prior['poses'][:]
        for row in prior['decided']:
            block([read_value(z,s) for s in row['blocking_values']]);log.append(row)
    while True:
        if deadline is not None:
            remaining=deadline-monotonic()
            if remaining<=0:pending=['Exact fold search allowance exhausted.'];break
            solver.set(timeout=max(1,int(1000*remaining)))
        if problem_blocks>=max_candidates:
            pending=['Exact fold metric-block allowance exhausted.'];break
        check=solver.check()
        if check==z.unsat:break
        if check==z.unknown:pending=['Exact fold solver returned '+solver.reason_unknown()];break
        model=solver.model();P={i:[z.simplify(model.eval(x,model_completion=True)) for x in data['points'][i]] for i in data['vertices']}
        # Independently verify every substituted equality and inequality in the
        # metric model before recording or blocking its labeled distance metric.
        if not all(z.is_true(z.simplify(model.eval(c,model_completion=True))) for c in data['constraints']):
            raise ArithmeticError('Returned fold point fails its exact constraints')
        status,evidence=fixed_geometry(faces,P,deadline,require_exposure)
        if status=='open':pending=[evidence];break
        metrics={k:z.simplify(model.eval(v,model_completion=True)) for k,v in data['metric'].items()}
        values=[metrics[k] for k in data['unmeasured']]
        row=dict(status=status,blocking_values=[expression(x) for x in values],
                 fold_witness={str(x):expression(z.simplify(model.eval(x,model_completion=True))) for x in data['variables']})
        if status=='admissible':
            poses.append(dict(id=len(poses)+1,vertex_order=data['vertices'],coordinates_exact=[[expression(x) for x in P[i]] for i in data['vertices']],
                              squared_distances_exact=[expression(x) for x in metrics.values()],geometry=evidence));row['pose']=len(poses)
        else:row['exclusion']=evidence
        log.append(row);block(values);problem_blocks+=1
        save(checkpoint,dict(formula_sha256=sig,decided=log,poses=poses))
    ledger=out/'fold-exact.json'
    save(ledger,dict(formula_sha256=sig,chart=selection,strict_distinct_labels=True,midpoint_rules=data['midpoints'],regular_rims=data['regular_rims'],lifts=data['lifts'],
        decided=log,unmeasured_pairs=data['unmeasured'],remaining_metric_system='open' if pending else 'unsatisfiable',open=pending))
    return dict(summary('open' if pending else 'enumerated' if poses else 'absent',poses,pending),
                evidence=['fold-exact.json','fold-equations.smt2'],exact_ledger_sha256=hashlib.sha256(ledger.read_bytes()).hexdigest())
