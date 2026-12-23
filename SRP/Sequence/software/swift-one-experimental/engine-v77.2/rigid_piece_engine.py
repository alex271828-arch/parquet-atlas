"""Independent component covers, exhaustive assembly, then body admissibility.

Restriction to disjoint vertex sets loses no admissible full realization. A
metric component cover retains all metric placements; a proper-extension cover
retains every restriction of a proper full body and may exclude intersecting
metric placements. Both are modulo all isometries, so assembly must enumerate
O(3), not merely SO(3). No rigidity follows from a dimension count. An unfinished
component, pose family, or geometric predicate prevents completion.
"""
from hashlib import sha256
import json
import math
from pathlib import Path
from time import monotonic

from parameter_attempt import save


def digest(value):
    # Use the durable JSON values before sorting integer-key label maps.
    value = json.loads(json.dumps(value))
    return sha256(json.dumps(value, sort_keys=True, separators=(',', ':')).encode()).hexdigest()


def account_component_seconds(state,index,current,*,recover):
    """Recover a lost child commit, or mark time included in normal wall time."""
    accounted=state.setdefault('component_seconds_accounted',{})
    previous=accounted.get(str(index),0.)
    if any(type(v)not in(int,float)or not math.isfinite(v)or v<0 for v in(current,previous)):
        raise ValueError('Invalid cumulative component timing')
    if current+1e-9<previous:raise ValueError('Durable component clock moved backwards')
    difference=max(0.,current-previous)
    if recover:state['seconds']=state.get('seconds',0.)+difference
    accounted[str(index)]=max(current,previous)
    return difference


def component_progress(piece,target,binding):
    if piece.get('producer_kind')!='proper_extension_component_cover' or 'reuse_component'in piece:
        return None
    import proper_component_engine
    return proper_component_engine.saved_progress(piece['faces'],target,
        binding=binding,selection=piece['proper_selection'])


def recover_component_seconds(state,out,selection,binding):
    """Reconcile only bound durable child clocks; never change coverage."""
    details=[];recovered=0.
    for i,piece in enumerate(selection['components']):
        progress=component_progress(piece,Path(out)/('component-'+str(i)),binding)
        if progress is None:continue
        recovered+=account_component_seconds(state,i,progress['seconds'],recover=True)
        details.append(dict(index=i,**progress))
    return recovered,details


def progress(state):
    return dict(stage=state['stage'],components=len(state['components']),
        pair_index=state['pair_index'],pair_count=state['pair_count'],
        pending=len(state['pending']),open=len(state['open']))


def saved_progress(faces,out,*,binding,selection):
    """Read interrupted nested clocks without changing any saved checkpoint."""
    path=Path(out)/'state.json'
    if not path.exists():return None
    state=json.loads(path.read_bytes())
    expected=dict(binding=binding,faces_sha256=digest(faces),selection_sha256=digest(selection))
    if state.get('binding')!=expected:raise ValueError('Changed interrupted independent-piece binding')
    recovered,children=recover_component_seconds(state,out,selection,binding)
    return dict(seconds=state['seconds'],recovered_seconds=recovered,
        progress=progress(state),component_progress=children)


def complete(state, out, binding):
    """Lightweight coverage joins only; no replay of solver operations."""
    try:
        if (state['binding'] != binding or not state['complete'] or state['open']
                or state['pending'] or state['pair_index'] != state['pair_count']
                or len(state['components']) not in (1,2)):
            return False
        counts=[]
        for i, component in enumerate(state['components']):
            if component.get('complete') is not True:
                return False
            path=Path(out)/('component-'+str(i))/'state.json'
            if sha256(path.read_bytes()).hexdigest() != component['state_sha256']:
                return False
            # The component producer checked all root/sign accounting before
            # committing this complete receipt. Bind it, rather than replay it.
            result=Path(out)/('component-'+str(i))/'result.json'
            if sha256(result.read_bytes()).hexdigest() != component['result_sha256']:
                return False
            value=json.loads(result.read_bytes())
            if component.get('coverage_kind')=='proper_extension_component_cover':
                import component_cover_adapter
                if value.get('kind')!='proper_extension_component_cover' or not component_cover_adapter.validate_complete(path.parent,value,root=out,index=i):return False
            counts.append(component['placement_count'])
        return state['pair_count'] == (counts[0]if len(counts)==1 else counts[0]*counts[1])
    except (OSError, KeyError, TypeError, ValueError):
        return False


def run(faces, out, deadline, *, binding, selection, piece_workers=1):
    import runtime
    import component_cover_adapter
    import rigid_assembly
    # Bind and pass on the same JSON values that a resumed checkpoint supplies.
    # In particular, integer-key label maps become strings before key sorting.
    selection=json.loads(json.dumps(selection))
    if len(selection['components'])not in(1,2):raise ValueError('Expected one whole-body component or two assembled components')
    if len(selection['components'])==1 and (selection['components'][0].get('whole_body')is not True
            or selection['components'][0].get('faces')!=faces):
        raise ValueError('A singleton component must contain the entire original face list')
    out=Path(out);out.mkdir(parents=True,exist_ok=True);path=out/'state.json'
    identity=dict(binding=binding,faces_sha256=digest(faces),selection_sha256=digest(selection))
    if path.exists():
        state=json.loads(path.read_bytes())
        if state['binding']!=identity:
            raise ValueError('Changed independent-piece input, selection, or implementation')
    else:
        state=dict(schema='pde-independent-pieces-v1',binding=identity,components=[],
            pair_index=0,pair_count=None,pending=[],open=[],bank=[],seconds=0.,
            complete=False,stage='components',assemblies=0,excluded=0,reason=None,
            component_seconds_accounted={})
        save(path,state)
    began=monotonic()

    def commit():
        nonlocal began
        now=monotonic();state['seconds']+=now-began;began=now;save(path,state)

    def answer():
        return dict(complete=state['complete'],bank=state['bank'],seconds=state['seconds'],
            progress=progress(state),
            reason=state.get('reason'),coverage_kind='independent_rigid_pieces')

    if state['complete']:
        if not complete(state,out,identity):
            raise ValueError('Independent-piece completion lost its coverage association')
        return answer()
    recovered,_=recover_component_seconds(state,out,selection,binding)
    if recovered:commit()
    component_results=[]
    running_component=None
    try:
        for i, piece in enumerate(selection['components']):
            target=out/('component-'+str(i))
            if i<len(state['components']):
                receipt=state['components'][i]
                for name in ('state','result'):
                    if sha256((target/(name+'.json')).read_bytes()).hexdigest()!=receipt[name+'_sha256']:
                        raise ValueError('Changed completed component '+name)
                result=json.loads((target/'result.json').read_bytes())
                if receipt.get('coverage_kind')=='proper_extension_component_cover'and not component_cover_adapter.validate_complete(target,result,root=out,index=i):
                    raise ValueError('Completed proper-component receipt changed')
            else:
                if monotonic()>=deadline:raise TimeoutError('Component allowance exhausted')
                state['stage']='component-'+str(i);commit()
                running_component=i
                result=component_cover_adapter.run(piece,target,deadline,binding=binding,selection=selection,
                    index=i,prior_results=component_results,piece_workers=piece_workers)
                # commit() includes this call's wall time. Record the child's
                # cumulative clock without adding that same work a second time.
                account_component_seconds(state,i,result.get('seconds',0.),recover=False)
                running_component=None
                if not result['complete']:
                    state['reason']=result.get('reason') or 'Independent component remains OPEN'
                    commit();return answer()
                if result.get('kind')=='proper_extension_component_cover'and not component_cover_adapter.validate_complete(target,result,root=out,index=i):
                    raise ValueError('Proper-component producer did not complete its scoped accounting')
                receipt=dict(complete=True,coverage_kind=result.get('kind','metric_component_cover'),placement_count=len(result['placements']),
                    state_sha256=sha256((target/'state.json').read_bytes()).hexdigest(),
                    result_sha256=sha256((target/'result.json').read_bytes()).hexdigest())
                state['components'].append(receipt);commit()
                print('Independent piece '+str(i+1)+': '+str(receipt['placement_count'])+
                      ' component placements; complete',flush=True)
            component_results.append(result)
        singleton=len(component_results)==1
        a=component_results[0]['placements'];b=[]if singleton else component_results[1]['placements']
        state['pair_count']=len(a)if singleton else len(a)*len(b)
        state['stage']='classification'if singleton else'assembly';commit()
        seen={tuple(r['squared_distances_exact'])for r in state['bank']}
        while state['pending'] or state['pair_index']<state['pair_count']:
            if monotonic()>=deadline:raise TimeoutError('Independent-piece assembly allowance exhausted')
            if state['pending']:
                # A pending placement is committed before its parent pair is
                # advanced. Interruptions retry only the undecided predicate.
                points=runtime.unpack(state['pending'][0])
                verdict,info=runtime.classify(faces,points,deadline)
                if verdict=='open':
                    state['reason']=str(info);commit();return answer()
                if verdict=='admissible':
                    key=tuple(info['squared_distances_exact'])
                    if key not in seen:
                        seen.add(key);state['bank'].append(dict(info,id=len(state['bank'])+1))
                elif verdict=='excluded':state['excluded']+=1
                else:raise ValueError('Unknown full-body classification verdict')
                state['pending'].pop(0);commit();continue
            index=state['pair_index']
            if singleton:
                # Full-body coordinates already have their final labels.
                # Commit the pending predicate before advancing its index.
                state['pending']=[a[index]];state['pair_index']+=1;commit();continue
            ia,ib=divmod(index,len(b))
            assembled=rigid_assembly.assemble(faces,runtime.unpack(a[ia]),runtime.unpack(b[ib]),deadline)
            if assembled.get('retryable'):
                # Time limits are unfinished operations, not unsupported
                # mathematical families. Preserve this pair for the next run.
                state['reason']=assembled.get('reason')or'Assembly interrupted'
                commit();return answer()
            if not assembled['complete']:
                state['open'].append(dict(pair=[ia,ib],reason=assembled.get('reason')))
            # Any finite placements accompanying an unresolved family can be
            # tested, but the retained OPEN prevents a complete listing.
            state['pending']=[runtime.pack(p)for p in assembled.get('placements',[])]
            state['assemblies']+=len(state['pending']);state['pair_index']+=1;commit()
        state['complete']=not state['open']
        state['stage']='complete'if state['complete']else'open'
        state['reason']=None if state['complete']else 'Unresolved relative-placement families retained'
        commit()
        if state['complete'] and not complete(state,out,identity):
            raise ValueError('Independent-piece branch accounting is incomplete')
    except TimeoutError as error:
        if running_component is not None:
            i=running_component
            child=component_progress(selection['components'][i],out/('component-'+str(i)),binding)
            if child is not None:account_component_seconds(state,i,child['seconds'],recover=False)
        state['reason']=str(error);commit()
    return answer()
