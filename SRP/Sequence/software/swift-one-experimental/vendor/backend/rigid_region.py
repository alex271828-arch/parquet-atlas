"""Finite trivalent regions followed by a complete circle of an exterior hinge.

This is a necessary filter: an unexcluded circle cell remains OPEN. It never
turns an approximate placement into a positive body or a uniqueness claim.
"""
import argparse
from copy import deepcopy
from hashlib import sha256
from itertools import combinations, product
import json
from pathlib import Path
import sys
from time import monotonic

from reference import read, save, software_identity
from trivalent_plan import hinge_data

ROUTE = 'finite rigid region and exterior fold'
CIRCLE_WORK = {'chunk_rows': 32, 'checkpoint_seconds': 2.0}


def plan(faces):
    data = hinge_data(faces)
    if data is None or not data[1] or len(data[0])>64:
        return None
    incident, members, hinges = data
    chords = {v:set().union(*(faces[i] for i in corners))-{v} for v,corners in incident.items()}
    trials = []
    for base in sorted({i for component in members for v in component for i in incident[v]}):
        known=set(faces[base]); steps=[]; groups=[]; signs=0
        while True:
            active={i for i,f in enumerate(faces) if set(f)<=known}
            panels=[i for i,f in enumerate(faces) if i not in active and len(set(f)&known)>=3]
            choices=[(g not in groups,-len(set(faces[c])-known),c,p,e,v,g)
                     for c in hinges if c not in active for p,e,v,g in hinges[c] if p in active]
            if panels:
                c=min(panels,key=lambda i:(-len(set(faces[i])-known),i))
                steps.append(dict(kind='panel',child=c,anchors=[v for v in faces[c] if v in known][:3]))
                known.update(faces[c])
            elif choices:
                _,_,c,p,e,v,g=min(choices)
                if g not in groups:groups.append(g)
                steps.append(dict(kind='hinge',parent=p,child=c,edge=list(e),vertex=v,component=groups.index(g)))
                known.update(faces[c])
            else:
                available=[v for v in incident if v not in known and len(chords[v]&known)>=3]
                if not available:break
                v=min(available,key=lambda v:(-len(chords[v]&known),v))
                steps.append(dict(kind='sphere',vertex=v,anchors=sorted(chords[v]&known),sphere=signs))
                known.add(v);signs+=1
            if signs+len(groups)>7:break
        if not groups or signs+len(groups)>7 or len(known)==len(incident):continue
        trials.append(dict(base_face=base,steps=steps,known=sorted(known),hinge_signs=len(groups),sphere_signs=signs))
    if not trials:return None
    return min(trials,key=lambda p:(-len(p['known']),p['hinge_signs']+p['sphere_signs'],p['base_face']))


def seeds(faces,chart):
    from trivalent_metric import A,panel,hinged_face,anchored_face,sphere_vertex,norm,sub,chord,Excluded,Unresolved
    decisions=[]; poses=[]; seen={}
    n=chart['hinge_signs']+chart['sphere_signs']
    # Fix one global reflection; the final proper quotient restores chirality.
    for bits in product((-1,1),repeat=n-1):
        word=(1,*bits)
        points={v:(x,y,A()) for v,(x,y) in zip(faces[chart['base_face']],panel(len(faces[chart['base_face']])))}
        row=dict(word=list(word))
        try:
            for step in chart['steps']:
                if step['kind']=='panel':more=anchored_face(faces[step['child']],step['anchors'],points)
                elif step['kind']=='hinge':more=hinged_face(faces,points,step,word[step['component']])
                else:more=sphere_vertex(faces,points,step,word[chart['hinge_signs']+step['sphere']])
                for v,xyz in more.items():
                    if v in points and points[v]!=xyz:raise Excluded('Inconsistent panel placement')
                    points[v]=xyz
                for f in faces:
                    for a,b in combinations([v for v in f if v in points],2):
                        if norm(sub(points[a],points[b]))!=chord(len(f),f.index(a)-f.index(b)):
                            raise Excluded('Incorrect prescribed face chord')
                if any(points[a]==points[b] for a,b in combinations(points,2)):
                    raise Excluded('Distinct labels coincide')
            key=tuple(norm(sub(points[a],points[b])).text() for a,b in combinations(sorted(points),2))
            if key in seen:row.update(status='duplicate',seed=seen[key])
            else:
                seen[key]=len(poses);row.update(status='seed',seed=len(poses));poses.append(points)
        except Excluded as exc:row.update(status='excluded',reason=str(exc))
        except Unresolved as exc:row.update(status='open',reason=str(exc))
        decisions.append(row)
    return poses,decisions


def commit_seed_evidence(out, seed_state, cache_receipt):
    """Keep published geometric evidence stable; cache events are telemetry."""
    path = out / 'seeds.json'
    if path.exists():
        previous = {k: v for k, v in read(path).items() if k != 'cache'}
        if previous != seed_state:
            raise ValueError('Changed rigid-region seeds')
    else:
        save(path, seed_state)
    save(out / 'seed-cache-event.json', cache_receipt)



def native_source_identity():
    """Actual ordered native source key, independent of a saved domain stamp.

    A needed native load must return this key before any cell is screened.
    Historical checkpoint keys are accepted only by the explicit source contract.
    """
    root=Path(__file__).resolve().parent;software=root/'software';disk=root/'disk'
    paths=[software/'c50-closure-search/contact/arms.cpp',disk/'kernel.cpp',disk/'third_fold.hpp',
           software/'c50-pyramid-global/algebra/linear.cpp',software/'c50-pyramid-global/algebra/slice.cpp',
           software/'c50-pyramid-global/algebra/grid.hpp',software/'c50-pyramid-global/cover/contract.cpp',
           software/'c50-pyramid-global/cover/native.cpp']
    return sha256(b''.join(p.read_bytes() for p in paths)).hexdigest()


def pending_circle(state):
    work=state.get('work') if state else None
    if work is None:return False
    if not isinstance(work,dict) or work.get('phase') not in ('screen','repair','ready'):
        raise ValueError('Unknown exterior-fold continuation phase')
    return work['phase']!='ready'


def begin_circle(state,rows,depth,policy,*,recheck=False):
    """Start work on retained cells, or a new complete dyadic level."""
    history=state.setdefault('history',[])
    work=dict(phase='screen',program=0,cursor=0,offered=len(rows),seconds=0.,policy=policy)
    if recheck:
        previous=deepcopy(history[-1])
        checks=history[-1].setdefault('fallback_rechecks',[])
        work.update(recheck_index=len(checks),base_seconds=previous['seconds'])
        checks.append(dict(offered=len(rows),remaining=len(rows),seconds=0.,policy=policy,complete=False,
                           source_frontier=state['frontier'],source_frontier_sha256=state['frontier_sha256'],source_level=previous))
    else:
        history.append(dict(depth=depth,offered=len(rows),remaining=len(rows),seconds=0.))
        work['base_seconds']=0.
    state.update(depth=depth,work=work,complete=False,remaining=len(rows))


def save_circle(directory,state,rows):
    """Commit masks including the untouched suffix before publishing its cursor."""
    import numpy as np
    work=state['work'];ready=work['phase']=='ready'
    remaining=int(np.count_nonzero(rows[:,4]));last=state['history'][-1]
    last.update(remaining=remaining,seconds=work['base_seconds']+work['seconds'])
    if 'recheck_index' in work:
        last['fallback_rechecks'][work['recheck_index']].update(
            remaining=remaining,seconds=work['seconds'],complete=ready)
    state.update(remaining=remaining,complete=ready and not remaining,
                 pending_rows=0 if ready else len(rows)-work['cursor'])
    if ready:state['fallback_policy']=work['policy']
    generation=state.get('frontier_generation',0)+1
    name=f"depth-{state['depth']}-v237-{generation}.npy";target=directory/name
    with target.with_suffix('.tmp').open('wb') as stream:np.save(stream,rows,allow_pickle=False)
    target.with_suffix('.tmp').replace(target)
    state.update(frontier=name,frontier_sha256=sha256(target.read_bytes()).hexdigest(),frontier_generation=generation)
    save(directory/'coverage.json',state)


def advance_circle(directory,state,rows,lib,programs,workers,deadline,*,screen,repair,needs_repair):
    """Bounded resumable screening. Neither a partial screen nor repair is a cap.

    Rows keep their angular coordinates and masks throughout a phase. A cursor
    identifies the tested prefix; compaction occurs only at a phase boundary.
    Work controls use the whole phase's offered count, never the chunk size.
    """
    work=state['work'];depth=state['depth'];last_saved=monotonic()
    while work['phase']!='ready':
        if work['cursor']==len(rows):
            rows=rows[rows[:,4]!=0].copy()
            if work['phase']=='screen' and needs_repair(depth,len(rows),dimensions=1):
                work.update(phase='repair',cursor=0)
            else:
                work.update(program=work['program']+1,cursor=0,offered=len(rows))
                work['phase']='ready' if work['program']==len(programs) or not len(rows) else 'screen'
            continue
        if monotonic()>=deadline:break
        begin=work['cursor'];end=min(len(rows),begin+CIRCLE_WORK['chunk_rows'])
        tick=monotonic();chunk=rows[begin:end]
        if work['phase']=='screen':
            screen(lib,programs[work['program']],chunk,depth,workers,dimensions=1,offered=work['offered'])
        else:repair(lib,programs[work['program']],chunk,depth,workers,dimensions=1)
        work['seconds']+=monotonic()-tick;work['cursor']=end
        if monotonic()-last_saved>=CIRCLE_WORK['checkpoint_seconds']:
            save_circle(directory,state,rows);last_saved=monotonic()
    save_circle(directory,state,rows)
    return rows


def run(source,out,workers=1,max_depth=24,seconds=120,max_cells=65536):
    if type(max_cells) is not int or max_cells < 1:
        raise ValueError('Choose a positive rigid-region cell limit')
    import numpy as np
    from flint import ctx
    from trivalent_geometry import coordinate_boxes
    start=monotonic();deadline=start+seconds;faces=read(source)['faces'];chosen=plan(faces)
    if chosen is None:raise ValueError('No supported finite partial region')
    out.mkdir(parents=True,exist_ok=True)
    sys.path.insert(0,str(Path(__file__).resolve().parent/'disk'))
    from plans import api
    from compile import register,library,Unsupported
    from fallback_policy import screen, repair, identity as fallback_identity, needs_repair
    policy=fallback_identity()
    labels,fs,stars=api.normalize(faces)
    if labels!=list(range(len(labels))) or fs!=faces:raise ValueError('Expected normalized oriented faces')
    g=api.Geometry(fs,stars,True)
    known=api.mask_of(chosen['known']);extensions=[]
    for hinge in g.choices(known):
        reached,tail=g.grow(known|g.panels[hinge['to_face']])
        if reached==g.full:extensions.append([hinge,*tail])
    from shared_cache import region
    def produce():
        poses,decisions=seeds(faces,chosen)
        data=[{str(v):[x.text() for x in point] for v,point in pts.items()} for pts in poses]
        boxes=[]
        for pts in poses:
            bounds=coordinate_boxes(pts)
            boxes.append(None if bounds is None else dict(scale=bounds[0],bounds=bounds[1]))
        return dict(seeds=data,decisions=decisions,boxes=boxes)
    payload,cache_receipt=region(faces,chosen,produce)
    seed_data=payload['seeds'];decisions=payload['decisions']
    identity=dict(program_sha256=software_identity(),input_sha256=sha256(source.read_bytes()).hexdigest(),plan=chosen,seeds=seed_data)
    commit_seed_evidence(out,dict(identity,decisions=decisions,extensions=extensions),cache_receipt)
    implementation_key=native_source_identity();lib=None;evidence=['seeds.json'];remaining=0
    from checkpoint_compatibility import default_native_keys
    allowed=default_native_keys(implementation_key)
    # A previous interruption can leave a coverage file before result.json.
    # Match its full identity against each reviewed key instead of guessing
    # from the last publication or rewriting the old coverage evidence.
    saved_keys=set()
    for index in range(len(payload['boxes'])):
        record=out/f'seed-{index}/coverage.json'
        if not record.exists():continue
        saved=read(record)
        matches=[candidate for candidate in allowed
                 if saved['identity']==sha256(json.dumps(dict(identity,kernel=candidate,index=index),sort_keys=True).encode()).hexdigest()]
        if len(matches)!=1:raise ValueError('Changed rigid-region checkpoint')
        saved_keys.add(matches[0])
    if len(saved_keys)>1:raise ValueError('Mixed rigid-region native checkpoint identities')
    key=next(iter(saved_keys),implementation_key)
    from continuation_policy import continuation
    unfinished=any(r['status']=='open' for r in decisions)
    stops=['unsupported'] if unfinished else []
    for index,box in enumerate(payload['boxes']):
        directory=out/f'seed-{index}';directory.mkdir(exist_ok=True)
        record=directory/'coverage.json'; old=read(record) if record.exists() else None
        stamp=sha256(json.dumps(dict(identity,kernel=key,index=index),sort_keys=True).encode()).hexdigest()
        if old and old['identity']!=stamp:raise ValueError('Changed rigid-region checkpoint')
        partial=pending_circle(old)
        continue_work=partial and old['work']['policy']==policy
        fallback_due=bool(old and not old['complete'] and old.get('fallback_policy')!=policy and not continue_work)
        if old and (old['complete'] or not partial and not fallback_due and (old['depth']>=max_depth
                    or old['history'][-1]['remaining']>=max_cells)):
            remaining+=old['history'][-1]['remaining']
            if not old['complete']:stops.append('depth_limit' if old['depth']>=max_depth else 'row_limit')
            evidence.append(f'seed-{index}/coverage.json');continue
        if monotonic()>=deadline:
            remaining+=old['history'][-1]['remaining'] if old else 1
            if partial and not old['history'][-1]['remaining']:unfinished=True
            if old:evidence.append(f'seed-{index}/coverage.json')
            stops.append('time_slice');continue
        if box is None or not extensions:
            unfinished=True;remaining+=1;stops.append('unsupported');continue
        if lib is None:
            lib,loaded_key=library(out/'native')
            if loaded_key!=implementation_key:raise ValueError('Changed native source identity')
        scale,integer_bounds=box['scale'],box['bounds']
        fixed={str(v):[[a/scale,b/scale] for a,b in xyz] for v,xyz in integer_bounds.items()}
        programs=[];proposals=[]
        with ctx.workprec(160):
            for steps in extensions:
                proposal=dict(face_ids=list(range(len(fs))),disk_vertices=list(range(g.n)),disk_faces=fs,
                              disk_to_input_labels=labels,whole_body_faces=fs,fixed_points=fixed,
                              schedule=dict(face=chosen['base_face'],witness=dict(steps=steps)),extension=[])
                try:program,tracked=register(lib,proposal,tracked=0)
                except Unsupported:continue
                programs.append(program);proposals.append(proposal)
                if len(programs)>=1:break
        if not programs:
            unfinished=True;remaining+=1;stops.append('unsupported');continue
        if old:
            frontier=directory/old['frontier']
            if sha256(frontier.read_bytes()).hexdigest()!=old['frontier_sha256']:raise ValueError('Changed exterior-fold frontier')
            rows=np.load(frontier,allow_pickle=False);depth=old['depth'];state=deepcopy(old)
            if rows.dtype!=np.uint64 or rows.ndim!=2 or rows.shape[1]!=5 or np.any(rows[:,4]>1):
                raise ValueError('Invalid exterior-fold masks')
            if continue_work:
                work=state['work']
                if not 0<=work['cursor']<=len(rows) or not 0<=work['program']<len(programs):
                    raise ValueError('Invalid exterior-fold continuation cursor')
            elif fallback_due or partial:
                rows=rows[rows[:,4]!=0].copy()
                begin_circle(state,rows,depth,policy,recheck=True)
            elif len(rows):
                left=rows.copy();right=rows.copy();left[:,2]*=2;right[:,2]=2*right[:,2]+1
                rows=np.concatenate((left,right));depth+=1
                begin_circle(state,rows,depth,policy)
        else:
            rows=np.array([[0,0,0,0,1],[1,0,0,0,1]],dtype=np.uint64);depth=0
            state=dict(identity=stamp,history=[])
            begin_circle(state,rows,depth,policy)
        state['programs']=proposals
        while True:
            rows=advance_circle(directory,state,rows,lib,programs,workers,deadline,
                                screen=screen,repair=repair,needs_repair=needs_repair)
            print(f"Rigid seed {index+1}/{len(seed_data)}, exterior fold depth {depth}: {state['remaining']} cells ({state['work']['phase']})",flush=True)
            if pending_circle(state) or not len(rows) or depth>=max_depth or len(rows)>=max_cells or monotonic()>=deadline:break
            left=rows.copy();right=rows.copy();left[:,2]*=2;right[:,2]=2*right[:,2]+1
            rows=np.concatenate((left,right));depth+=1
            begin_circle(state,rows,depth,policy)
        remaining+=state['remaining'];evidence.append(f'seed-{index}/coverage.json')
        if pending_circle(state):
            if not state['remaining']:unfinished=True
            stops.append('time_slice')
        elif len(rows):stops.append('depth_limit' if depth>=max_depth else
                                   'row_limit' if len(rows)>=max_cells else 'time_slice')
    complete=remaining==0 and not unfinished
    result=dict(route=ROUTE,complete=complete,realizations=[],input_sha256=identity['input_sha256'],
                reason='All exterior fold circles excluded' if complete else 'Exterior-fold branches remain open',
                pending=remaining+int(unfinished),evidence=evidence,seconds=monotonic()-start,
                program_sha256=identity['program_sha256'],kernel_sha256=key,
                implementation_kernel_sha256=implementation_key,continuation=continuation(stops))
    result['evidence_sha256']={f:sha256((out/f).read_bytes()).hexdigest() for f in evidence}
    save(out/'result.json',result)
    return result


def validate_receipt(base,result,manifest):
    """Check bindings and the finite/interval partitions, without geometric replay."""
    import numpy as np
    from receipts import require,bound_file,local
    require(result['input_sha256']==manifest['input_sha256'] and
            result['program_sha256']==manifest['program_sha256'],'different rigid-region input or software')
    require(result['realizations']==[],'unexpected positive from the necessary filter')
    # An OPEN result may lag its producer's newer atomic evidence commit.
    # It then supplies no conclusion; the earned frontier remains resumable.
    for name,digest in result['evidence_sha256'].items():
        path=local(base,name)
        if not result['complete'] and sha256(path.read_bytes()).hexdigest()!=digest:
            return False
        bound_file(path,digest)
    state=read(base/'seeds.json');chart=state['plan'];n=chart['hinge_signs']+chart['sphere_signs']
    expected=[[1,*bits] for bits in product((-1,1),repeat=n-1)]
    require([r['word'] for r in state['decisions']]==expected,'incomplete finite sign partition')
    if not result['complete']:return True
    require(result['pending']==0,'unsettled rigid-region branch')
    ids=set()
    for row in state['decisions']:
        if row['status']=='seed':
            require(row['seed']==len(ids),'repeated or skipped rigid seed');ids.add(row['seed'])
        elif row['status']=='duplicate':require(row['seed'] in ids,'unknown duplicate seed')
        else:require(row['status']=='excluded' and row.get('reason'),'unsettled finite branch')
    require(ids==set(range(len(state['seeds']))),'missing seed placements')
    identity={k:state[k] for k in ('input_sha256','program_sha256','plan','seeds')}
    for index in ids:
        name=f'seed-{index}/coverage.json'
        require(name in result['evidence_sha256'],'missing circle coverage')
        record=read(base/name)
        stamp=sha256(json.dumps(dict(identity,kernel=result['kernel_sha256'],index=index),sort_keys=True).encode()).hexdigest()
        require(record['identity']==stamp and record['complete'] and not pending_circle(record)
                and record.get('pending_rows',0)==0,'different or unfinished circle')
        previous=1
        for depth,row in enumerate(record['history']):
            require(row['depth']==depth and row['offered']==2*previous and
                    0<=row['remaining']<=row['offered'],'broken dyadic circle partition')
            previous=row['remaining']
        require(previous==0 and record['depth']==len(record['history'])-1,'unexhausted exterior circle')
        frontier=local(base/f'seed-{index}',record['frontier'])
        bound_file(frontier,record['frontier_sha256'])
        require(np.load(frontier,allow_pickle=False).shape==(0,5),'nonempty final exterior frontier')
    return True


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('input',type=Path);parser.add_argument('out',type=Path)
    parser.add_argument('--workers',type=int,default=1)
    parser.add_argument('--max-cells',type=int,default=65536,
                        help='Retained-cell limit; raise explicitly to continue a capped frontier')
    args=parser.parse_args()
    if args.max_cells<1:parser.error('Choose a positive cell limit')
    run(args.input,args.out,args.workers,max_cells=args.max_cells)
