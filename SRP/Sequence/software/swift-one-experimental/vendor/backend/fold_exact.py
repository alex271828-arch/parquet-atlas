"""Enumerate intrinsic dual-tree folds in exact real arithmetic."""
from collections import defaultdict, deque
from pathlib import Path
from time import monotonic
import argparse
import fcntl
import hashlib
import json
import sys

SOFTWARE = Path(__file__).resolve().parent/'software'
sys.path.insert(0, str(SOFTWARE/'regular-face-star-realizer-v16.3.3'))
sys.path.insert(0, str(SOFTWARE/'regular-face-enumerator-v8'))
from exact import z, algebraic_value, atomic_json
from universal_exact.model import orient, turn
from star_geometry.closed_kernel import ClosedStar


def add(a,b):
    return tuple(z.simplify(x+y) for x,y in zip(a,b))


def scale(k,a):
    return tuple(z.simplify(k*x) for x in a)


class FoldTree:
    def __init__(self, faces, frame_span=3):
        if not isinstance(frame_span,int) or frame_span<0:
            raise ValueError('Frame span must be a nonnegative integer')
        self.frame_span=frame_span
        self.max_depth=0
        self.lifted_faces=[]
        self.faces = orient(faces)
        self.metric = []
        self.points = {}
        self.hinges = []
        adj = defaultdict(list)
        for i,f in enumerate(self.faces):
            for j,v in enumerate(f):
                adj[tuple(sorted((v,f[j-1])))].append(i)
        turns = {}
        for n in sorted({len(f) for f in self.faces}):
            isolate=[]
            c=z.simplify(turn(n,isolate)/2)
            if isolate:
                coeff=z.Tactic('qfnra-nlsat').solver()
                coeff.add(*isolate)
                if coeff.check()!=z.sat:raise ArithmeticError('Invalid regular polygon constant')
                c=exact_eval(coeff.model(),c)
            turns[n]=c,z.simplify(z.Sqrt(1-c*c))

        # A breadth-first unfolding from a large regular face keeps the
        # expression depth small. The optional periodic frame definitions
        # split long products without introducing vertex unknowns.
        root=max(range(len(self.faces)),key=lambda i:len(self.faces[i]))
        self.root=root
        seen={root}
        k0,k1=z.RealVal(0),z.RealVal(1)
        q=deque([(root,0,self.faces[root][0],(k0,k0,k0),(k1,k0,k0),(k0,k1,k0),(k0,k0,k1))])
        while q:
            i,depth,first,x,u,v,normal=q.popleft()
            self.max_depth=max(self.max_depth,depth)
            if depth and frame_span and depth%frame_span==0:
                # These nine direction cosines are auxiliary symbols, uniquely
                # fixed by their nine definitions. Vertex positions remain
                # expressions. Products now span only a bounded number of folds.
                framed=[]
                for name,vector in zip(('u','v','n'),(u,v,normal)):
                    axes=tuple(z.Real(f'tree_frame_{i}_{name}_{j}') for j in range(3))
                    self.metric.extend(xi==value for xi,value in zip(axes,vector))
                    framed.append(axes)
                u,v,normal=framed
                self.lifted_faces.append(i)
            f=self.faces[i]
            start=f.index(first)
            cycle=f[start:]+f[:start]
            cf,sf=turns[len(f)]
            for j,a in enumerate(cycle):
                b=cycle[(j+1)%len(cycle)]
                if a in self.points:
                    for value,known in zip(x,self.points[a]):
                        eq=z.simplify(value==known)
                        if not z.is_true(eq):
                            self.metric.append(eq)
                else:
                    self.points[a]=x
                end=add(x,u)
                other,=set(adj[tuple(sorted((a,b)))])-{i}
                if other not in seen:
                    seen.add(other)
                    c,s=z.Reals(f'tree_c_{other} tree_s_{other}')
                    self.metric.append(c*c+s*s==1)
                    self.hinges.append((i,other,a,b,c,s))
                    # Child cycle starts b->a. Rotate the parent normal about
                    # a->b and use the child's cyclic inward unit tangent.
                    q.append((other,depth+1,b,end,scale(-1,u),
                              add(scale(-c,v),scale(s,normal)),
                              add(scale(c,normal),scale(s,v))))
                x=end
                u,v=add(scale(cf,u),scale(sf,v)),add(scale(-sf,u),scale(cf,v))

    def block(self,folds):
        values=[(algebraic_value(c),algebraic_value(s)) for c,s in folds]
        if len(values)!=len(self.hinges):
            raise ValueError('Exact fold vector does not match its tree')
        constraints=[]
        for sign in (1,-1):
            differences=[]
            for (_,_,_,_,c,s),(cv,sv) in zip(self.hinges,values):
                differences.extend([c!=cv,s!=sign*sv])
            constraints.append(z.Or(*differences))
        return constraints


def exact_eval(model, expr):
    value=z.simplify(model.eval(expr,model_completion=True))
    if not (z.is_rational_value(value) or z.is_algebraic_value(value)):
        raise ArithmeticError('Expected an exact algebraic value')
    return value


def checked(solver,deadline):
    if deadline is not None:
        remaining=deadline-monotonic()
        if remaining<=0:
            return z.unknown,'time slice exhausted'
        solver.set(timeout=max(1,int(1000*remaining)))
    answer=solver.check()
    return answer,solver.reason_unknown() if answer==z.unknown else ''


def fixed_geometry(faces,points,deadline):
    shape=ClosedStar(faces,points)
    # In the pinned base gauge z -> -z is the second representative.
    if z.is_true(z.simplify(shape.volume6<0)):
        points={v:(x,y,z.simplify(-h)) for v,(x,y,h) in points.items()}
        shape=ClosedStar(faces,points)
    constraints=[z.simplify(t) for t in shape.constraints]
    if any(z.is_false(t) for t in constraints):
        return z.unsat,points,'fixed geometry contradiction'
    # Center and pair separators share no witness variables at a fixed pose.
    # Solve each group independently and verify their union against ClosedStar.
    full=z.Model()
    center=tuple(z.simplify(sum(p[i] for p in points.values())/len(points)) for i in range(3))
    center_end=1+len(shape.margins)
    substitutions=list(zip(shape.center,center))
    if all(z.is_true(z.simplify(z.substitute(t,*substitutions))) for t in constraints[:center_end]):
        for var,value in substitutions:full.update_value(var,value)
        groups=[]
    else:
        groups=[constraints[:center_end]]
    start=center_end
    for i,j,_,_ in shape.planes:
        f,g=faces[i],faces[j];common=set(f)&set(g)
        size=max(0,len(common)-1)+len(f)+len(g)-2*len(common)
        groups.append(constraints[start:start+size]);start+=size
    if start!=len(constraints):raise ArithmeticError('Incomplete fixed geometry decomposition')
    for group in groups:
        solver=z.Tactic('qfnra-nlsat').solver();solver.add(*group)
        answer,reason=checked(solver,deadline)
        if answer!=z.sat:return answer,points,reason
        model=solver.model()
        for decl in model.decls():full.update_value(decl(),model[decl])
    return z.sat,points,shape.evidence(full)


def solve(faces,out,seconds=0,frame_span=3):
    """A zero seconds budget permits the backend's unlimited exact query."""
    if seconds<0:raise ValueError('A time slice must be nonnegative')
    out=Path(out);out.mkdir(parents=True,exist_ok=True)
    first=monotonic()
    deadline=first+seconds if seconds else None
    with (out/'.lock').open('a') as lock:
        try:fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        except BlockingIOError:raise ValueError('Exact fold search already active')
        signature=hashlib.sha256(json.dumps(faces,separators=(',',':')).encode()).hexdigest()
        path=out/'state.json'
        code=hashlib.sha256()
        for src in (Path(__file__),SOFTWARE/'regular-face-enumerator-v8/exact.py',
                    SOFTWARE/'regular-face-enumerator-v8/runtime.py',
                    SOFTWARE/'regular-face-enumerator-v8/universal_exact/model.py',
                    SOFTWARE/'regular-face-star-realizer-v16.3.3/star_geometry/closed_kernel.py'):
            code.update(src.read_bytes())
        def state_digest(d):
            return hashlib.sha256(json.dumps(d,sort_keys=True,separators=(',',':')).encode()).hexdigest()
        if path.is_file():
            state=json.loads(path.read_bytes())
            checksum=state.pop('sha256',None)
            if checksum!=state_digest(state):raise ValueError('Damaged exact fold checkpoint')
        else:
            state=dict(schema=1,faces_sha256=signature,program_sha256=code.hexdigest(),frame_span=frame_span,
                       records=[],full_geometry=False,complete=False,elapsed=0.)
        if (state.get('faces_sha256'),state.get('program_sha256'),state.get('schema'),state.get('frame_span'))!=(signature,code.hexdigest(),1,frame_span):
            raise ValueError('Different exact fold input, program or schema')
        def result():
            return dict(route='exact dual-tree folds',complete=state['complete'],
                        global_search_complete=state['complete'],
                        realizations=[r['body'] for r in state['records']],
                        reason=state.get('reason'),evidence=['state.json'])
        def publish():
            atomic_json(path,{**state,'sha256':state_digest(state)})
            answer=result()
            atomic_json(out/'result.json',answer)
            return answer
        if state['complete']:return publish()
        state['reason']='exact fold query in progress'
        publish()
        tree=FoldTree(faces,frame_span)
        state['model']=dict(max_dual_depth=tree.max_depth,frame_span=tree.frame_span,
                            hinge_variables=2*len(tree.hinges),frame_directions=9*len(tree.lifted_faces),
                            lifted_faces=tree.lifted_faces,vertex_coordinate_variables=0,
                            metric_equations=len(tree.metric),
                            metric_degree_upper_bound=max(2,min(tree.max_depth,frame_span+1)
                                                          if frame_span else tree.max_depth))
        state['root_face']=tree.root
        state['hinges']=[list(h[:4]) for h in tree.hinges]
        publish()
        solver=z.Tactic('qfnra-nlsat').solver()
        solver.add(*tree.metric)
        for r in state['records']:solver.add(*tree.block(r['folds']))
        shape=None
        while True:
            if state['full_geometry'] and shape is None:
                shape=ClosedStar(tree.faces,tree.points)
                solver.add(*shape.constraints)
            answer,reason=checked(solver,deadline)
            if answer==z.unknown:
                state['reason']=reason;break
            if answer==z.unsat:
                state.update(complete=True,reason='Exact tree-fold residual system exhausted');break
            model=solver.model()
            if not all(z.is_true(z.simplify(model.eval(t,model_completion=True))) for t in tree.metric):
                raise ArithmeticError('Fold assignment fails a defining equation')
            points={v:tuple(exact_eval(model,e) for e in xyz) for v,xyz in tree.points.items()}
            folds=[[exact_eval(model,e).sexpr() for e in h[-2:]] for h in tree.hinges]
            if shape is None:
                verdict,points,witness=fixed_geometry(tree.faces,points,deadline)
                if verdict==z.unknown:
                    state['reason']=witness;break
                if verdict==z.unsat:
                    # A family of inadmissible metric embeddings may be
                    # infinite. Enforce admissibility inside the next query.
                    state['full_geometry']=True
                    publish()
                    continue
            else:
                witness=shape.evidence(model)
            labels=sorted(points)
            distances=[[z.simplify(sum((x-y)**2 for x,y in zip(points[i],points[j]))).sexpr()
                        for j in labels] for i in labels]
            body=dict(id=len(state['records'])+1,source_vertex_indices=labels,
                      coordinates_exact=[[x.sexpr() for x in points[i]] for i in labels],
                      squared_distances_exact=distances,geometry=witness)
            state['records'].append(dict(folds=folds,body=body))
            publish()
            solver.add(*tree.block(folds))
        state['elapsed']+=monotonic()-first
        return publish()


if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--input',required=True,type=Path)
    ap.add_argument('--out',required=True,type=Path)
    ap.add_argument('--seconds',type=float,default=0)
    ap.add_argument('--frame-span',type=int,default=3,
                    help='insert auxiliary directions every N tree levels; zero fully expands')
    args=ap.parse_args();data=json.loads(args.input.read_bytes())
    r=solve(data['faces'] if isinstance(data,dict) else data,args.out,args.seconds,args.frame_span)
    print(r['reason'],len(r['realizations']),flush=True)
    raise SystemExit(0 if r['complete'] else 3)
