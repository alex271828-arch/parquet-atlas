"""Enumerate all admissible bodies over certified fold-pair enclosures."""
import argparse
import fcntl
from fractions import Fraction
from hashlib import sha256
import json
from math import isfinite, prod
from pathlib import Path
import sys
from time import monotonic

HERE = Path(__file__).resolve().parent
OUTPUTS = HERE.parents[1]
V9 = OUTPUTS / 'regular-face-enumerator-v9'
V8 = OUTPUTS / 'regular-face-enumerator-v8'
sys.dont_write_bytecode = True
sys.path.insert(0,str(V9))
sys.path.append(str(V8))
from affine_reduction import ReducedProblem as AffineProblem
from sympy.polys.polyerrors import CoercionFailed, IsomorphismFailed, NotAlgebraic, PolynomialError
from radial import classify, symbolic_groups
from shared import source_digest
from exact import ADMISSIBILITY, algebraic_value, approximate, atomic_json, block_pose, concrete_points, face_digest, finite_point, payload_digest, z
from universal_exact.geometry import construction, cross, decide, dot, sub, zero
from universal_exact.model import Problem as CartesianProblem, orient, turn

SCHEMA='srp-v12-root-assembly-1'


def cartesian_problem(faces,reason):
    # Separate isolators for each 2*cos(2*pi/n) avoid a primitive-element field.
    problem=CartesianProblem(faces)
    problem.turns={n:turn(n,problem.metric) for n in sorted(set(map(len,faces)))}
    problem.reduction=dict(inconsistent=False,method='direct_cartesian',reason=reason)
    problem.geometry=symbolic_groups(problem.points,problem.faces)
    return problem


def ReducedProblem(faces):
    try:
        return AffineProblem(faces)
    except (NotAlgebraic,IsomorphismFailed,CoercionFailed,PolynomialError,NotImplementedError) as err:
        return cartesian_problem(faces,type(err).__name__+': '+str(err))


def implementation_hash():
    v11=OUTPUTS/'regular-face-structural-v11'
    paths=[Path(__file__), HERE/'continue_folds.py', HERE/'rim_chords.py', HERE/'develop.py', HERE/'field_pose.py', HERE/'last_height.py', HERE.parent/'planner/plan.py',
           v11/'algebra/fold_circuit.py', v11/'signs.py', v11/'algebra/obstruction.py',
           OUTPUTS/'regular-face-algebraic-v10/frames/holonomy.py']
    digest=sha256(source_digest().encode())
    for path in paths:
        digest.update(str(path.relative_to(OUTPUTS)).encode())
        digest.update(path.read_bytes())
    return digest.hexdigest()


def faces_hash(faces):
    return sha256(json.dumps(faces,ensure_ascii=True,separators=(',',':')).encode()).hexdigest()


def normal_boxes(raw_boxes):
    boxes=[]
    for raw in raw_boxes:
        intervals=raw['seed_intervals'] if isinstance(raw,dict) else raw
        if not isinstance(intervals,(tuple,list)) or len(intervals)!=2:
            raise ValueError('Expected a rectangle of two rational fold intervals')
        box=[]
        for interval in intervals:
            if len(interval)!=2:raise ValueError('Expected two interval endpoints')
            lo,hi=interval
            lower=None if lo is None or str(lo)=='-inf' else str(Fraction(lo))
            upper=None if hi is None or str(hi) in ('+inf','inf') else str(Fraction(hi))
            if lower is not None and upper is not None and Fraction(lower)>Fraction(upper):
                raise ValueError('Reversed fold interval')
            box.append([lower,upper])
        if box not in boxes:boxes.append(box)
    return boxes


def hinge_stars(faces,edges):
    if len({tuple(sorted(e)) for e in edges})!=len(edges):
        raise ValueError('Expected distinct hinge edges')
    stars=[]
    for e in edges:
        a,b=sorted(e)
        adjacent={}
        for face in faces:
            for i,v in enumerate(face):
                if v==a and face[i-1]==b:
                    adjacent['left']=(face[(i+1)%len(face)],len(face))
                if v==a and face[(i+1)%len(face)]==b:
                    adjacent['right']=(face[i-1],len(face))
        if set(adjacent)!={'left','right'}:raise ValueError('Seed must be a panel edge')
        c,n=adjacent['left'];d,m=adjacent['right']
        stars.append((a,b,c,d,n,m))
    return stars


def fold_rows(points,stars,turns,heights):
    """t = S/D, with D positive on every proper embedding."""
    out=[]
    for a,b,c,d,n,m in stars:
        e=sub(points[b],points[a])
        left=sub(points[c],points[a])
        right=sub(points[d],points[a])
        # The adjacent oriented face normals are -e×left and +e×right.
        S=dot(e,cross(right,left))
        D=z.simplify(heights[n]*heights[m]+turns[n]*turns[m]/4-dot(left,right))
        out.append((S,D))
    return out


def cell_condition(folds,box):
    orientations=[]
    for sign in (1,-1):
        rows=[]
        for (S,D),(lo,hi) in zip(folds,box):
            rows.append(D>0)
            if lo is not None:rows.append(sign*S>=z.RealVal(lo)*D)
            if hi is not None:rows.append(sign*S<=z.RealVal(hi)*D)
        orientations.append(z.And(*rows))
    return z.Or(*orientations)


def pose_record(points,faces,proof):
    return dict(coordinates_exact={str(v):[q.sexpr() for q in row] for v,row in points.items()},
                coordinates_approx={str(v):[approximate(q) for q in row] for v,row in points.items()},
                admissibility=ADMISSIBILITY, faces_sha256=face_digest(faces),geometry=proof)


def assemble(faces, seed_edges, seed_boxes, out, *, cover_complete, seconds=0,
             finite_limit=4096, interval_prefilter=True, cover_manifest=None):
    """Count labeled poses modulo all isometries, including a global reflection."""
    if type(cover_complete) is not bool:raise ValueError('Expected a Boolean coverage status')
    if not isfinite(seconds) or seconds<0 or finite_limit<0:raise ValueError('Invalid search budget')
    boxes=normal_boxes(seed_boxes)
    oriented=orient(faces)
    if len(seed_edges)!=2:raise ValueError('Expected two seed edges')
    stars=hinge_stars(oriented,seed_edges)
    out=Path(out);out.mkdir(parents=True,exist_ok=True)
    with (out/'.writer.lock').open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        return _assemble(oriented,seed_edges,stars,boxes,out,cover_complete,seconds,finite_limit,interval_prefilter,cover_manifest)


def _assemble(faces,edges,stars,boxes,out,cover_complete,seconds,finite_limit,prefilter,manifest):
    start=monotonic()
    checkpoint=out/'checkpoint.json'
    identity=dict(schema=SCHEMA,faces_sha256=faces_hash(faces),boxes_sha256=payload_digest(boxes),
                  seed_edges=[list(e) for e in edges],finite_limit=finite_limit,interval_prefilter=prefilter,
                  # Completion of the patch may change without changing its root enclosures.
                  source_sha256=implementation_hash())
    pinned=(manifest or {}).get('pinned_folds')
    necessary=(manifest or {}).get('necessary_pins',[])
    if necessary:identity['pins_sha256']=payload_digest(necessary)
    state=json.loads(checkpoint.read_text()) if checkpoint.is_file() else dict(
        identity=identity,phase='new',word=0,cell=0,active_geometry=[0],
        realizations=[],cell_dispositions=[],checks=0,elapsed_seconds=0.,exhausted=False)
    if state.get('identity')!=identity:raise ValueError('Assembly checkpoint inputs or implementation changed')
    atomic_json(out/'domain.json',dict(oriented_faces=faces,edges=edges,seed_intervals=boxes,
                                      coverage_asserted=cover_complete,upstream=manifest))
    initial_seconds=state['elapsed_seconds']
    def publish(reason):
        state['elapsed_seconds']=initial_seconds+monotonic()-start
        atomic_json(checkpoint,state)
        complete=state['exhausted'] and cover_complete
        listing=dict(count_is_complete=complete,realizations=state['realizations'],
                     equivalence='fixed vertex labels modulo Euclidean isometries and reflection')
        atomic_json(out/'realizations.json',listing)
        result=dict(schema=SCHEMA,global_search_complete=complete,root_regions_exhausted=state['exhausted'],
                    cover_complete=cover_complete,fold_domain_exhausted=state['exhausted'],
                    pair_cover_complete=(manifest or {}).get('pair_cover_complete'),
                    pending_rectangles_used=(manifest or {}).get('pending_rectangles_used',0),
                    accepted_count=len(state['realizations']),domain_file=str(out/'domain.json'),
                    realizations_file=str(out/'realizations.json'),status=reason,method=state['phase'],
                    distinct_seed_rectangles=len(boxes),cell_dispositions=state['cell_dispositions'],
                    cumulative_seconds=state['elapsed_seconds'],classification_status='provisional',independent_certificate_replay=False)
        atomic_json(out/'result.json',result)
        return result
    def left():return seconds-(monotonic()-start)
    def expired():return bool(seconds and left()<=0)
    if state['exhausted']:return publish('complete' if cover_complete else 'partial_patch_cover')
    if not boxes:
        state['exhausted']=True;state['phase']='empty_fold_pairs'
        return publish('complete' if cover_complete else 'partial_patch_cover')
    try:
        pin_stars=hinge_stars(faces,[p[:2] for p in necessary])
        pin_t=[algebraic_value(t) for a,b,t in necessary]
        if pinned:
            from develop import develop
            state['phase']='exact_pinned_development'
            if not checkpoint.exists():publish('developing_pinned_faces')
            by_edge={tuple(sorted((a,b))):t for a,b,t in pinned}
            fold_values=[(algebraic_value(by_edge[tuple(sorted(e))]),z.RealVal(1)) for e in edges]
            matching=[i for i,box in enumerate(boxes) if decide(cell_condition(fold_values,box))]
            if not matching:
                state['cell_dispositions'].append(dict(status='pinned_seeds_outside_domain'))
                state['exhausted']=True
                return publish('complete' if cover_complete else 'partial_patch_cover')
            if state['word']==0:
                from field_pose import field_pose
                try:
                    disposition,item,detail=field_pose(faces,pinned,start+seconds if seconds else None)
                except (NotAlgebraic,IsomorphismFailed,CoercionFailed,PolynomialError,NotImplementedError) as err:
                    disposition,item,detail='undecided',None,dict(field_fallback=type(err).__name__)
                if disposition!='undecided':
                    if item:item.update(id=1,seed_regions=matching);state['realizations'].append(item)
                    state['cell_dispositions'].append(dict(status=disposition,method='common_number_field',**detail))
                    state['exhausted']=True
                    return publish('complete' if cover_complete else 'partial_patch_cover')
                state['field_attempt']=detail
            for polarity in (-1,1)[state['word']:]:
                if expired():return publish('time_limit')
                points,detail=develop(faces,pinned,polarity,start+seconds if seconds else None)
                if points is not None:
                    failure,geometry=classify(points,faces)
                    if failure is None:
                        item=pose_record(points,faces,geometry)
                        item.update(id=len(state['realizations'])+1,polarity=polarity,seed_regions=matching)
                        state['realizations'].append(item)
                    else:detail['rejection']=geometry
                state['cell_dispositions'].append(dict(polarity=polarity,**detail))
                state['word']+=1;publish('searching')
            state['exhausted']=True
            return publish('complete' if cover_complete else 'partial_patch_cover')
        if state['phase']=='new':
            finite=construction(faces,turn) if finite_limit else None
            if finite is None and finite_limit:
                from rim_chords import regular_rims
                state['regular_rims']=regular_rims(faces)
                if state['regular_rims']:
                    augmented=faces+[r['vertices'] for r in state['regular_rims']]
                    finite=construction(augmented,turn)
            if isinstance(finite,dict):
                state['exhausted']=True;state['phase']='conflicting_metric';state['obstruction']=finite
                return publish('complete' if cover_complete else 'partial_patch_cover')
            if finite and prod(1 if zero(op[-1]) else 2 for op in finite[1])<=finite_limit:
                state['phase']='exact_distance_lifts'
            else:
                finite=None;state['phase']='root_restricted_real_algebra'
            publish('initializing')
        elif state['phase']=='exact_distance_lifts':
            augmented=faces+[r['vertices'] for r in state.get('regular_rims',[])]
            finite=construction(augmented,turn)
        if state['phase']=='exact_distance_lifts':
            anchor,plan,lengths=finite
            size=prod(1 if zero(op[-1]) else 2 for op in plan)
            turns={}
            for n in {n for *_,n,m in stars}|{m for *_,n,m in stars}:
                eq=[];t=turn(n,eq)
                if eq:
                    solver=z.Tactic('qfnra-nlsat').solver();solver.add(*eq)
                    if solver.check()!=z.sat:raise ArithmeticError('Cannot identify a polygon constant')
                    t=solver.model().eval(t)
                turns[n]=t
            heights={n:z.simplify(z.Sqrt(1-t*t/4)) for n,t in turns.items()}
            while state['word']<size:
                if expired():return publish('time_limit')
                points=finite_point(anchor,plan,state['word'])
                if not any(not zero(dot(sub(points[a],points[b]),sub(points[a],points[b]))-t) for (a,b),t in lengths.items()):
                    folds=fold_rows(points,stars,turns,heights)
                    matching=[i for i,box in enumerate(boxes) if decide(cell_condition(folds,box))]
                    if matching:
                        failure,proof=classify(points,faces)
                        if failure is None:
                            item=pose_record(points,faces,proof)
                            item['finite_word']=state['word'];item['seed_regions']=matching
                            item['id']=len(state['realizations'])+1
                            state['realizations'].append(item)
                state['word']+=1
                if state['word']%32==0:publish('searching')
            state['cell_dispositions']=[dict(box=i,status='exact_distance_words_exhausted',
                poses=[r['id'] for r in state['realizations'] if i in r['seed_regions']]) for i in range(len(boxes))]
            state['exhausted']=True
            return publish('complete' if cover_complete else 'partial_patch_cover')
        if expired():return publish('time_limit')
        if prefilter and 'prefilter' not in state:
            from continue_folds import precheck
            try:
                state['prefilter']=precheck(faces,edges,boxes,deadline=start+seconds if seconds else None,pins=necessary)
            except (ArithmeticError,ValueError) as err:
                state['prefilter']=dict(excluded_indices=[],status='screen_unavailable',detail=str(err))
            publish('screened_fold_continuations')
        excluded=set(state.get('prefilter',{}).get('excluded_indices',[]))
        if len(excluded)==len(boxes):
            state['cell_dispositions']=[dict(box=i,status='impossible_fold_continuations') for i in range(len(boxes))]
            state['exhausted']=True;return publish('complete' if cover_complete else 'partial_patch_cover')
        if expired():return publish('time_limit')
        if necessary and not state.get('height_attempted') and not state['realizations']:
            tangent_by_edge={tuple(sorted((a,b))):t for a,b,t in necessary}
            if all(tuple(sorted(e)) in tangent_by_edge for e in edges):
                values=[(algebraic_value(tangent_by_edge[tuple(sorted(e))]),z.RealVal(1)) for e in edges]
                matching=[i for i,box in enumerate(boxes) if decide(cell_condition(values,box))]
                from last_height import enumerate_last_height
                try:
                    enumeration=enumerate_last_height(faces,edges,necessary,start+seconds if seconds else None) if matching else ([],[])
                except (ZeroDivisionError,NotAlgebraic,IsomorphismFailed,CoercionFailed,PolynomialError,NotImplementedError):
                    enumeration=None
                if enumeration is not None:
                    items,logs=enumeration
                    for i,item in enumerate(items):item.update(id=i+1,seed_regions=matching)
                    state.update(phase='exact_pinned_continuations',realizations=items,
                                 cell_dispositions=logs,exhausted=True)
                    return publish('complete' if cover_complete else 'partial_patch_cover')
            state['height_attempted']=True
            publish('searching')
        problem=ReducedProblem(faces)
        if problem.reduction['inconsistent']:
            state['exhausted']=True;return publish('complete' if cover_complete else 'partial_patch_cover')
        atomic_json(out/'reduction.json', problem.reduction)
        heights={n:z.Real(f'v12_panel_area_{n}') for n in set(q for row in stars+pin_stars for q in row[-2:])}
        metric=list(problem.metric)
        for n,h in heights.items():
            metric.extend([h>0,4*h*h==4-problem.turns[n]*problem.turns[n]])
        folds=fold_rows(problem.points,stars,problem.turns,heights)
        if necessary:
            pin_rows=fold_rows(problem.points,pin_stars,problem.turns,heights)
            metric.extend(D>0 for _,D in pin_rows)
            # Reflection acts on *all* signed folds simultaneously.
            metric.append(z.Or(*[z.And(*[S==p*t*D for (S,D),t in zip(pin_rows,pin_t)]) for p in (1,-1)]))
        groups=problem.geometry
        while state['cell']<len(boxes):
            i=state['cell']
            if i in excluded:
                state['cell_dispositions'].append(dict(box=i,status='impossible_fold_continuations'))
                state['cell']+=1;publish('searching');continue
            if expired():return publish('time_limit')
            solver=z.Tactic('qfnra-nlsat').solver()
            solver.add(*metric,cell_condition(folds,boxes[i]))
            for j in state['active_geometry']:solver.add(*groups[j][1])
            for item in state['realizations']:
                solver.add(block_pose(problem,concrete_points(problem,item['coordinates_exact'])))
            while True:
                if expired():return publish('time_limit')
                solver.set(timeout=max(1,int(1000*left())) if seconds else 0)
                temp=out/'current.smt2.tmp';temp.write_text(solver.to_smt2());temp.replace(out/'current.smt2')
                answer=solver.check();state['checks']+=1
                if answer==z.unsat:
                    state['cell_dispositions'].append(dict(box=i,status='exactly_exhausted',
                        new_poses=[r['id'] for r in state['realizations'] if r.get('seed_region')==i]))
                    state['cell']+=1;publish('searching');break
                if answer!=z.sat:return publish('solver_'+solver.reason_unknown())
                model=solver.model()
                if not all(z.is_true(model.eval(eq,model_completion=True)) for eq in solver.assertions()):
                    raise ArithmeticError('Exact model violates an asserted condition')
                points={v:[model.eval(x,model_completion=True) for x in row] for v,row in problem.points.items()}
                failure,proof=classify(points,problem.faces)
                if failure is not None:
                    if failure in state['active_geometry']:raise ArithmeticError('Geometry predicate mismatch')
                    state['active_geometry'].append(failure);solver.add(*groups[failure][1]);publish('searching')
                    continue
                item=pose_record(points,problem.faces,proof);item['id']=len(state['realizations'])+1;item['seed_region']=i
                state['realizations'].append(item);solver.add(block_pose(problem,points))
                publish('searching')
        state['exhausted']=True
        return publish('complete' if cover_complete else 'partial_patch_cover')
    except TimeoutError:
        return publish('time_limit')
    except KeyboardInterrupt:
        return publish('interrupted')


def assemble_unconditioned(faces,out,*,seconds=0,finite_limit=4096):
    """Exact whole-body search when a pair is unavailable or its cover has stalled.

    Two arbitrary *unrestricted* folds impose only proper-edge denominators.
    This does not need a chart, a successful fold plan, or finite patch roots.
    """
    faces=orient(faces)
    edges=sorted({tuple(sorted((v,f[i-1]))) for f in faces for i,v in enumerate(f)})[:2]
    return assemble(faces,edges,[[[None,None],[None,None]]],out,cover_complete=True,
                    seconds=seconds,finite_limit=finite_limit,interval_prefilter=False,
                    cover_manifest=dict(method='unrestricted_whole_body'))


def assemble_cover(faces,cover,out,*,seconds=0,finite_limit=4096,interval_prefilter=True,finish_pending=False):
    if cover.get('faces_sha256')!=faces_hash(faces):
        raise ValueError('The fold cover does not bind the supplied face cycles')
    labels=cover['labels']
    if len(labels)!=len(set(labels)) or set(labels)!={v for f in faces for v in f}:
        raise ValueError('Cover label map does not match the body')
    indices=cover['seed_edges']
    if any(len(e)!=2 or any(type(i) is not int or not 0<=i<len(labels) for i in e) for e in indices):
        raise ValueError('Invalid vertex index in a seed edge')
    edges=[[labels[i] for i in e] for e in indices]
    manifest={k:cover.get(k) for k in ('faces_sha256','model_sha256','kernel_sha256','compact_chart',
                                        'root_enclosures','pending_cells','scope')}
    manifest['cover_sha256']=payload_digest(cover)
    pins=cover.get('pinned_folds',[])
    edge_set={tuple(sorted((v,f[i-1]))) for f in faces for i,v in enumerate(f)}
    if pins:
        if any(len(row)!=3 or any(type(i) is not int or not 0<=i<len(labels) for i in row[:2])
               for row in pins):raise ValueError('Invalid pinned fold')
        actual_pins=[[labels[i],labels[j],t] for i,j,t in pins]
        pin_edges={tuple(sorted((a,b))) for a,b,_ in actual_pins}
        if len(pin_edges)!=len(pins) or not pin_edges<=edge_set:raise ValueError('Invalid pin support')
        manifest['necessary_pins']=actual_pins
        if pin_edges==edge_set:
            manifest['pinned_folds']=actual_pins
    if type(cover['complete']) is not bool:
        raise ValueError('Expected Boolean pair-cover completeness')
    boxes=list(cover['roots'])
    pending=[]
    if finish_pending and not cover['complete']:
        if cover.get('pending_rectangles_cover_all') is not True:
            raise ValueError('The supplied cover has no exhaustive pending-region projection')
        pending=cover['pending_seed_rectangles']
        if not pending or not cover.get('pending_cells'):
            raise ValueError('The incomplete cover has no pending rectangles')
        boxes.extend(pending)
    manifest.update(pair_cover_complete=cover['complete'],pending_rectangles_used=len(pending),
                    checkpoint_generation=cover.get('checkpoint_generation'))
    return assemble(faces,edges,boxes,out,cover_complete=cover['complete'] or bool(pending),
                    seconds=seconds,finite_limit=finite_limit,interval_prefilter=interval_prefilter,
                    cover_manifest=manifest)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--input',required=True,type=Path)
    mode=p.add_mutually_exclusive_group(required=True)
    mode.add_argument('--cover',type=Path)
    mode.add_argument('--unconditioned',action='store_true')
    p.add_argument('--include-pending',action='store_true',help='Also search a recorded outer cover of all pending cells')
    p.add_argument('--out',required=True,type=Path);p.add_argument('--seconds',type=float,default=0)
    opt=p.parse_args()
    faces=json.loads(opt.input.read_text())['faces']
    if opt.include_pending and not opt.cover:p.error('--include-pending needs --cover')
    if opt.unconditioned:
        result=assemble_unconditioned(faces,opt.out,seconds=opt.seconds)
    else:
        result=assemble_cover(faces,json.loads(opt.cover.read_text()),opt.out,seconds=opt.seconds,finish_pending=opt.include_pending)
    print(json.dumps(result,indent=2))
    return 0 if result['global_search_complete'] else 3

if __name__=='__main__':raise SystemExit(main())
