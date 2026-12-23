"""Independent absence-only covers after exact proper-reflection reduction.

No resulting chart is supplied to reconstruction or to an older frontier.
Every surviving point remains the responsibility of the original full listing.
"""
import argparse
import copy
import hashlib
import importlib.util
import json
import os
from pathlib import Path
import signal
import sys
from itertools import product
from time import monotonic

import numpy as np
from flint import ctx

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent))
from canonical import canonicalize
from compile import Unsupported,library,register
from nomination import nominate,save
from reflection_support import implementation_identity as identity
from fallback_policy import configure as configure_fallback, identity as fallback_identity, needs_repair
from checkpoint_compatibility import reflection_implementation_compatible, reflection_native_checkpoint_key
from continuation_policy import continuation

ROUTE='proper-reflection necessary covers'
SCHEMA='proper-reflection-cover-v1'
MAX_DEPTH=28
MAX_ROWS=250000
QUANTUM=15.
stopping=False


def digest(path):return hashlib.sha256(path.read_bytes()).hexdigest()
def read(path):return json.loads(path.read_bytes())
def result(out,complete,reason,**extra):
    extra['continuation']=continuation([] if complete else ['exhausted' if extra.get('exhausted') else 'time_slice'])
    save(out/'result.json',dict(complete=complete,realizations=[],route=ROUTE,
         reason=reason,fallback_policy=fallback_identity(),evidence=extra.pop('evidence',['selection.json','allocation.json']),**extra))


def prepare(source,out,faces,lib,workers):
    """Bounded existing shortlist; rank dimensions before inherited pilot order."""
    marker=out/'selection.json';binding=digest(source);method=identity()
    if marker.exists():
        selection=read(marker)
        if selection['input_sha256']!=binding or not reflection_implementation_compatible(selection['implementation'],method):
            raise ValueError('Changed reflection input or implementation')
        for row in selection['plans']:
            if digest(out/row['file'])!=row['sha256']:raise ValueError('Changed reflection plan')
        return selection
    spec=importlib.util.spec_from_file_location('reflection_selector_screen',HERE/'search.py')
    native=importlib.util.module_from_spec(spec);spec.loader.exec_module(native)
    focus=out.parent/'focus'
    nomination=nominate(source,focus,faces,lib,workers,native.screen)
    plans=[];unsupported=[]
    for rank,name in enumerate(nomination['proposals']):
        if stopping:raise KeyboardInterrupt
        plan=read(focus/name)
        if plan['whole_body_faces']!=faces:raise ValueError('Reflection plan has different faces')
        for field in ('compiled_geometry','third_fold_sites','closing_distances','proper_reflection'):
            plan.pop(field,None)
        try:
            with ctx.workprec(160):register(lib,plan,reflection=True,record_equations=True)
        except (Unsupported,KeyError) as error:
            unsupported.append(dict(source=name,reason=str(error)));continue
        meta=plan['proper_reflection']
        if not meta['reductions'] or not 0<=meta['fold_count']<=2:continue
        filename=f'plan-{rank}.json';save(out/filename,plan)
        plans.append(dict(file=filename,sha256=digest(out/filename),source=name,
                          original_rank=rank,fold_count=meta['fold_count'],
                          sphere_count=meta['sphere_count'],tracked=meta['tracked']))
    plans.sort(key=lambda row:(row['fold_count'],row['original_rank']))
    selection=dict(schema=SCHEMA,input_sha256=binding,implementation=method,plans=plans,
                   unsupported=unsupported,nomination_sha256=digest(focus/'nomination.json'),
                   policy='actual fold count, then original bounded-shortlist rank; absence only')
    save(marker,selection);return selection


def initial(dimensions,bits):
    mask=(1<<(1<<bits))-1
    return np.array([[*(list(c)+[0]*(2-dimensions)),0,0,mask]
                     for c in product(range(2),repeat=dimensions)],dtype=np.uint64)


def trial(source,out,row,lib,native_key,seconds):
    """Resume exactly the saved cover, including a partially checked level."""
    directory=out/('chart-'+str(row['original_rank']));directory.mkdir(exist_ok=True)
    plan=read(out/row['file']);expected=copy.deepcopy(plan)
    with ctx.workprec(160):program,bits=register(lib,plan,reflection=True,record_equations=True)
    if plan!=expected:raise ValueError('Reflection compiled plan changed')
    dims=plan['proper_reflection']['fold_count']
    selection=read(out/'selection.json')
    method=identity()
    if not reflection_implementation_compatible(selection['implementation'],method):
        raise ValueError('Changed reflection implementation')
    bound=dict(input_sha256=digest(source),plan_sha256=row['sha256'],native_key=native_key,
               implementation=selection['implementation'],fold_variables=dims,tracked_signs=bits,max_depth=MAX_DEPTH)
    marker=directory/'coverage.json'
    if marker.exists():
        state=read(marker)
        bound['native_key']=reflection_native_checkpoint_key(native_key,state['binding']['native_key'])
        if state['binding']!=bound:raise ValueError('Reflection checkpoint domain changed')
        path=directory/state['frontier']
        if digest(path)!=state['frontier_sha256']:raise ValueError('Changed reflection frontier')
        with np.load(path,allow_pickle=False) as saved:rows=saved['rows'].copy()
        if rows.dtype!=np.uint64 or rows.shape!=(state['array_rows'],5):raise ValueError('Invalid reflection frontier')
    else:
        rows=initial(dims,bits)
        state=dict(schema=SCHEMA,binding=bound,depth=0,cursor=0,phase='screen',generation=0,
                   history=[dict(depth=0,offered=len(rows),checked=0,remaining=len(rows),untested=len(rows))],
                   complete=False,initial_charts=2**dims,initial_sign_mask=int(rows[0,4]),tested_cells=0)
    policy=fallback_identity()
    if state.get('complete') and len(rows)==0:
        return state,directory.relative_to(out).as_posix()
    state['implementation']=dict(native_key=native_key,implementation=method,fallback_policy=policy)
    if len(rows) and state.get('fallback_policy')!=policy and state.get('fallback_work_policy')!=policy:
        # Recheck the retained domain at its CURRENT depth before a depth or
        # memory cap can retire it again. Previously excluded cells stay absent.
        state.update(cursor=0,phase='recheck',fallback_work_policy=policy,saturated=False)
        state.setdefault('fallback_rechecks',[]).append(dict(depth=state['depth'],rows=len(rows),policy=policy,
            source_frontier=state.get('frontier'),source_frontier_sha256=state.get('frontier_sha256'),
            source_level=copy.deepcopy(state['history'][-1])))
    started=monotonic();deadline=started+seconds;last_saved=started

    def commit():
        nonlocal last_saved
        state['generation']+=1
        filename=f"frontier-{state['generation']}.npz"
        path=directory/filename;tmp=directory/(filename+'.tmp.npz')
        np.savez_compressed(tmp,rows=rows);tmp.replace(path)
        state.update(frontier=filename,frontier_sha256=digest(path),array_rows=len(rows),
                     remaining=int(np.count_nonzero(rows[:,4])),
                     complete=state['phase']=='ready' and len(rows)==0)
        save(marker,state);last_saved=monotonic()

    commit()
    while len(rows) and not stopping and monotonic()<deadline:
        if state['phase']=='ready':
            if not dims or state['depth']>=MAX_DEPTH or len(rows)*(2**dims)>MAX_ROWS:break
            children=np.array([list(c)+[0]*(2-dims) for c in product(range(2),repeat=dims)],dtype=np.uint64)
            parents=len(rows)
            rows=np.repeat(rows,len(children),axis=0)
            rows[:,2:4]=2*rows[:,2:4]+np.tile(children,(parents,1))
            state.update(depth=state['depth']+1,cursor=0,phase='screen')
            state['history'].append(dict(depth=state['depth'],offered=len(rows),checked=0,
                                         remaining=len(rows),untested=len(rows)))
        depth=state['depth'];phase=state['phase']
        configure_fallback(lib,program,depth,len(rows),dimensions=dims,circle_only=phase=='repair')
        # A small chunk bounds interruption latency. Native evaluation retains
        # unproved pivots and enumerates all signs beyond the tracked prefix.
        while state['cursor']<len(rows) and not stopping and monotonic()<deadline:
            begin=state['cursor'];end=min(begin+1,len(rows))
            chunk=rows[begin:end];lib.screen(program,len(chunk),depth,10000,chunk.ctypes.data)
            state['cursor']=end;state['tested_cells']+=end-begin
            level=state['history'][-1]
            level['remaining']=int(np.count_nonzero(rows[:,4]))
            if phase=='screen':level.update(checked=end,untested=len(rows)-end)
            if monotonic()-last_saved>=2:commit()
        if state['cursor']==len(rows):
            rows=rows[rows[:,4]!=0]
            level=state['history'][-1]
            level.update(checked=level['offered'],remaining=len(rows),untested=0)
            repair_due=phase!='repair' and needs_repair(depth,len(rows),dimensions=dims)
            state.update(cursor=0,phase='repair' if repair_due else 'ready')
            if not repair_due:state['fallback_policy']=policy
        commit()
        if state['phase'] in ('screen','recheck','repair') and state['cursor']:break
    state['saturated']=state['phase']=='ready' and bool(len(rows)) and (not dims or state['depth']>=MAX_DEPTH or len(rows)*(2**dims)>MAX_ROWS)
    commit()
    return state,directory.relative_to(out).as_posix()


def run(source,out,workers):
    global stopping
    out.mkdir(exist_ok=True,parents=True)
    previous=read(out/'result.json') if (out/'result.json').exists() else None
    if previous and previous.get('exhausted') and previous.get('fallback_policy')==fallback_identity():
        selection=read(out/'selection.json') if (out/'selection.json').exists() else None
        if selection and selection['input_sha256']==digest(source) and reflection_implementation_compatible(selection['implementation'],identity()):return
    faces,_,_=canonicalize(read(source)['faces'])
    if len(set().union(*faces))>64:
        result(out,False,'Native chart size limit; original listing continues.',exhausted=True);return
    lib,key=library(out/'native')
    selection=prepare(source,out,faces,lib,workers)
    cursor=out/'allocation.json'
    allocation=read(cursor) if cursor.exists() else dict(input_sha256=digest(source),index=0,visits={},retired=[])
    if allocation['input_sha256']!=digest(source):raise ValueError('Changed reflection allocation input')
    if allocation.get('fallback_policy')!=fallback_identity():
        from fallback_policy import recheck_start
        index=recheck_start([out/f"chart-{row['original_rank']}"/'coverage.json' for row in selection['plans']],allocation['index'])
        allocation.setdefault('fallback_revivals',[]).append(dict(previous_retired=list(allocation['retired']),
            previous_index=allocation['index'],recheck_index=index,policy=fallback_identity()))
        allocation.update(index=index,retired=[],fallback_policy=fallback_identity())
    save(cursor,allocation)
    plans=selection['plans']
    if not plans:
        result(out,False,'No executable proper reflection in the bounded shortlist.',exhausted=True);return
    # One bounded pass visits every selected construction; later invocations
    # continue the saved frontiers and never restart a completed level.
    visited=0
    while visited<len(plans) and not stopping:
        index=allocation['index']%len(plans);row=plans[index]
        if index in allocation['retired']:
            allocation['index']+=1;visited+=1;continue
        state,chart=trial(source,out,row,lib,key,QUANTUM)
        allocation['visits'][str(index)]=allocation['visits'].get(str(index),0)+1
        if not stopping:allocation['index']+=1;visited+=1
        if state['saturated']:allocation['retired'].append(index)
        save(cursor,allocation)
        evidence=['selection.json','allocation.json',row['file'],chart+'/coverage.json',chart+'/'+state['frontier']]
        result(out,state['complete'],'Complete reflected necessary domain excluded' if state['complete'] else 'Reflected cover retained; original listing continues.',
               winner=row['file'],candidate=row['source'],depth=state['depth'],remaining=state['remaining'],pending=state['remaining'],
               cover=chart+'/coverage.json',coverage_sha256=digest(out/chart/'coverage.json'),evidence=evidence)
        if state['complete']:return
    if len(set(allocation['retired']))==len(plans):
        result(out,False,'All reflected shortlists reached native limits; original listing continues.',exhausted=True)
    if not (out/'result.json').exists():result(out,False,'Reflection pass interrupted; saved allocation retained.')


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('input',type=Path);parser.add_argument('out',type=Path)
    parser.add_argument('--workers',type=int,default=1)
    args=parser.parse_args()
    def stop(signum,frame):
        global stopping
        stopping=True
    signal.signal(signal.SIGTERM,stop);signal.signal(signal.SIGINT,stop)
    try:run(args.input,args.out,args.workers)
    except KeyboardInterrupt:raise SystemExit(130)
