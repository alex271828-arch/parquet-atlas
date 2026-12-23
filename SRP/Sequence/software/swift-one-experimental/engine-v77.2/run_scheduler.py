"""Data-only scheduling of independent exact and absence-only PDE routes.

Hints can select work, never certify a count. Positive witnesses come only from
source-bound trusted-producer banks. They forbid a whole-body absence attempt.
Checkpoints and interrupted slices remain associated with their original route.
"""
from hashlib import sha256
from fractions import Fraction
import json
from pathlib import Path

SCHEMA='pde-route-schedule-v3-conditional-grace'
ROUTES=('exact','interval')
EXACT_RETRY_SECONDS=80.
INTERVAL_RETRY_SECONDS=160.
NO_PROGRESS_BACKOFF=8.
CONDITIONAL_GRACE_SECONDS=20.

def read(path):return json.loads(Path(path).read_bytes())
def digest(raw):return sha256(raw).hexdigest()
def _data_hash(value):return digest(json.dumps(value,sort_keys=True,separators=(',',':'),allow_nan=False).encode())
def _face_hash(faces):return digest(json.dumps(faces,separators=(',',':')).encode())

def bound(binding,expected):
    return isinstance(binding,dict) and all(binding.get(k)==v for k,v in expected.items())

def stage_result(stage,expected):
    path=Path(stage)/'result.json'
    if not path.exists():return None
    value=read(path)
    if value.get('checkpoint_error'):raise ValueError('Checkpoint error: '+str(value['checkpoint_error']))
    if value.get('binding') and not bound(value['binding'],expected):
        raise ValueError('Stage result belongs to a different input or solver')
    if (value.get('complete') or value.get('labeled_realizations')) and not value.get('binding'):
        raise ValueError('Stage result lacks input/source binding')
    return value

def _cycles(faces):
    if not isinstance(faces,list)or not faces:raise ValueError('Missing original face cycles')
    result=[]
    for face in faces:
        if not isinstance(face,list)or len(face)<3 or any(type(v)is not int for v in face)or len(set(face))!=len(face):
            raise ValueError('Malformed original face cycle')
        result.append(min(tuple(q[i:]+q[:i])for q in(face,face[::-1])for i in range(len(q))))
    return sorted(result)

def body_witness(body,faces=None):
    """Check trusted accepted-body metadata, never reclassify coordinates."""
    try:
        if not isinstance(body,dict):return False
        geometry=body.get('geometry',{})
        if geometry.get('proper_embedding')is not True or geometry.get('kernel_kind')not in('strict_feasible','closed_feasible'):return False
        source_faces=geometry.get('oriented_faces',[])
        original=source_faces if faces is None else faces
        if _cycles(source_faces)!=_cycles(original):return False
        vertices=sorted({v for f in original for v in f});labels=body.get('vertex_order')
        distances=body.get('squared_distances_exact');coordinates=body.get('coordinates_exact')
        return (labels==vertices and isinstance(distances,list)and len(distances)==len(vertices)*(len(vertices)-1)//2
            and all(isinstance(x,str)and bool(x)for x in distances)and isinstance(coordinates,list)
            and len(coordinates)==len(vertices)and all(isinstance(q,list)and len(q)==3
                and all(isinstance(x,str)and bool(x)for x in q)for q in coordinates))
    except(TypeError,ValueError,AttributeError):return False

def _record_positive(record,faces):
    if not isinstance(record,dict):return False
    accepted={r.get('id')for r in record.get('rows',[])if isinstance(r,dict)and r.get('status')in('admissible','duplicate')}
    return any(type(b.get('id'))is int and b['id']in accepted and body_witness(b,faces)
               for b in record.get('bodies',[])if isinstance(b,dict))

def attempt_observation(value,faces=None):
    if faces is not None:
        expected=_face_hash(faces)
        if value.get('faces_sha256')!=expected:raise ValueError('Changed parameter scheduler input')
        if value.get('plan',{}).get('input_face_sha256',expected)!=expected:raise ValueError('Changed parameter plan input')
    positive=False;finished=0
    # A finite parameter cover is a durable milestone; a transient progress
    # label can change at a slice boundary without losing any exact progress.
    ready=any(b.get('elimination',{}).get('status')=='finite-cover'for b in value.get('branches',[]))
    # Root isolation may not yet have committed its finite-cover marker when
    # a short probe expires. A committed nonzero univariate closure has already
    # completed the symbolic compilation barrier and earns the same bounded
    # continuation. Parent covers alone still do not make a conditional job ready.
    ready|=any(not b.get('complete') and any(
        c.get('identically_zero') is False and isinstance(c.get('norm'),list)
        and len(c['norm'])==2 and bool(c['norm'][0])
        for c in b.get('symbolic_checkpoint',{}).get('closures',[]))
        for b in value.get('branches',[]))
    for branch in value.get('branches',[]):
        finished+=int(branch.get('complete')is True)
        for row in branch.get('rows',[]):
            finished+=int(row.get('complete')is True)
            records=list(row.get('exact_results',[]))
            if row.get('exact_checkpoint'):records.append(row['exact_checkpoint'])
            for record in records:
                positive|=_record_positive(record,faces)or _record_positive(record.get('checkpoint'),faces)
    return positive,finished,ready

def _durable_work(value):
    """Committed construction/exclusion counters, not transient progress text.

    The plan identity prevents a reset or another recipe's stage number from
    being mistaken for continuation of the old recipe. These are scheduling
    hints only; counts and exclusions still come from the trusted producers.
    """
    plan=_data_hash(value.get('plan',{}));answer={}
    for index,branch in enumerate(value.get('branches',[])):
        key=plan+':'+str(index)+':'
        checkpoint=branch.get('symbolic_checkpoint')
        if isinstance(checkpoint,dict):
            stage=checkpoint.get('stage')
            if type(stage)is int and stage>=0:answer[key+'construction']=stage+1
            answer[key+'closures']=len(checkpoint.get('closures',[]))
        cover=branch.get('interval_full_cover',{}).get('coverage',{})
        excluded=cover.get('excluded')
        if type(excluded)is int and excluded>=0:answer[key+'excluded']=excluded
    return answer

def progress_snapshot(observation):
    return dict(milestone=list(observation['milestone']),work=dict(observation.get('work',{})))

def reflected_half_covered(branch):
    """Scheduling hint for one unfinished seed. It never completes the search."""
    coverage = branch.get('interval_full_cover', {}).get('coverage', {})
    return (coverage.get('frontier', 0) > 0 and coverage.get('depth_pending') == 0
            and Fraction(coverage.get('reflected_chart_weight', '0')) > 0
            and 2 * Fraction(coverage['excluded_chart_weight']) >= Fraction(coverage['total_chart_weight']))

def advanced(observation,baseline):
    """A complete transaction must grow, not merely change a progress label."""
    return (any(a>b for a,b in zip(observation['milestone'],baseline.get('milestone',[])))
        or any(value>baseline.get('work',{}).get(key,0)
               for key,value in observation.get('work',{}).items()))

def _reference(root,reference):
    if not isinstance(reference,dict)or not isinstance(reference.get('path'),str):raise ValueError('Missing producer reference')
    relative=Path(reference['path']);root=Path(root).resolve();path=(root/relative).resolve()
    if relative.is_absolute()or '..'in relative.parts or not path.is_relative_to(root):raise ValueError('Foreign producer reference')
    raw=path.read_bytes()
    if digest(raw)!=reference.get('sha256'):raise ValueError('Changed producer artifact')
    return path,json.loads(raw)

def _checkpoint(path):
    """Read the normal content-addressed bank without importing solver code."""
    path=Path(path);envelope=read(path)
    if 'storage_schema'not in envelope:
        bank=envelope.get('bank',[])
        return envelope,iter(bank),len(bank)
    if envelope['storage_schema']!='pde-checkpoint-store-v1':
        raise ValueError('Unknown scheduler checkpoint storage schema')
    state=envelope.get('state');refs=envelope.get('bank_refs')
    if not isinstance(state,dict)or 'bank'in state or not isinstance(refs,list)or envelope.get('bank_count')!=len(refs):
        raise ValueError('Changed scheduler body-bank association')
    for ref in refs:
        if not isinstance(ref,str)or len(ref)!=64 or any(c not in'0123456789abcdef'for c in ref):raise ValueError('Invalid scheduler body reference')
    def bodies():
        for ref in refs:
            raw=(path.with_name(path.stem+'.bodies')/(ref+'.json')).read_bytes()
            if digest(raw)!=ref:raise ValueError('Changed scheduler body witness')
            yield json.loads(raw)
    return state,bodies(),len(refs)

def _conditional_attempt(root,task,index,faces):
    identifier=task.get('id')
    if not isinstance(identifier,str)or len(identifier)!=64 or any(c not in'0123456789abcdef'for c in identifier):
        raise ValueError('Invalid conditional task identity')
    path=root/'jobs'/identifier/('attempt-'+str(index))/'state.json'
    if not path.exists():return path,None
    prefix=task['prefix'];points=prefix['points']
    if prefix.get('prefix_sha256')!=_data_hash(points)or prefix.get('known')!=sorted(v for v,q in points):
        raise ValueError('Changed conditional prefix identity')
    cover_path,cover=_reference(root,task['parent'])
    if task['parent'].get('cover_complete')is not True or cover.get('cover_complete')is not True:
        raise ValueError('Unfinished conditional parent cover')
    matches=[i for i,p in enumerate(cover.get('prefixes',[]))if p==prefix]
    if len(matches)!=1:raise ValueError('Conditional task is not a unique parent prefix')
    child=matches[0]
    if cover_path==root/'root-prefix-cover.json':
        key=_data_hash(dict(root=child,prefix=prefix['prefix_sha256']))
    else:
        relative=cover_path.relative_to(root)
        if len(relative.parts)!=4 or relative.parts[0]!='jobs'or relative.name!='prefix-cover.json'or not relative.parts[2].startswith('attempt-'):
            raise ValueError('Foreign conditional parent cover')
        parent_job=relative.parts[1];attempt=int(relative.parts[2][8:]);source=cover_path.with_name('state.json').read_bytes()
        producer=cover.get('parent',{})
        if producer.get('job')!=parent_job or producer.get('attempt')!=attempt or producer.get('sha256')!=digest(source):
            raise ValueError('Changed conditional parent producer')
        attempt_observation(json.loads(source),faces)
        key=_data_hash(dict(parent=parent_job,attempt=attempt,child=child,prefix=prefix['prefix_sha256']))
    if task.get('id')!=key:raise ValueError('Changed conditional task identity')
    value=read(path);coverage=value.get('seed_coverage',{})
    if (not value.get('external_prefix')or value.get('plan',{}).get('external_prefix_sha256')!=prefix['prefix_sha256']
        or value.get('seeds',[{}])[0].get('points')!=points or coverage.get('kind')!='external_exact_prefix'
        or coverage.get('prefix_sha256')!=prefix['prefix_sha256']or coverage.get('parent')!=task['parent']):
        raise ValueError('Changed conditional attempt ancestry')
    return path,value

def _tail_observation(folder,caller,faces,producer,provenance):
    path=folder/'state.json'
    if not path.exists():return False,0
    value=read(path);binding=value.get('binding',{});context_path=folder/'context.json'
    raw=context_path.read_bytes();context=json.loads(raw)
    if (value.get('schema')!='normal-native-prefix-tails-v1'or binding.get('caller')!=caller
        or binding.get('context_sha256')!=digest(raw)or value.get('context_sha256')!=digest(raw)
        or context.get('faces')!=faces or value.get('faces')!=faces
        or any(caller.get('source',{}).get(k)!=v for k,v in binding.get('sources',{}).items())
        or context.get('complete_local_prefix_cover')is not True):raise ValueError('Changed native/port tail input or source')
    prefix_binding=context.get('prefix_cover_binding',{})
    if prefix_binding.get('route')!=producer or any(prefix_binding.get(k)!=v for k,v in provenance.items()):
        raise ValueError('Changed native/port tail producer')
    prefixes=context.get('prefixes',[]);jobs=value.get('jobs',[])
    if (len(jobs)!=len(prefixes)or value.get('prefix_count')!=len(prefixes)
        or value.get('known_labels')!=context.get('known_labels')or value.get('base_face')!=context.get('base_face')):
        raise ValueError('Changed native/port tail jobs')
    found=False;finished=0
    for prefix,job in zip(prefixes,jobs):
        if (prefix.get('record_sha256')!=_data_hash({k:v for k,v in prefix.items()if k!='record_sha256'})
            or job.get('prefix_sha256')!=prefix['record_sha256']or job.get('prefix_id')!=prefix.get('id')):
            raise ValueError('Changed native/port exact prefix')
        record=job.get('result')or job.get('checkpoint')or {}
        found|=_record_positive(record,faces);finished+=int(record.get('complete')is True)
    return found,finished

def observe(stage,expected):
    """Read producer metadata only. Never run algebra, classification or replay."""
    stage=Path(stage).resolve();result=stage_result(stage,expected);checkpoint=stage/'checkpoint.json'
    state={};bank=[];bank_count=0;faces=None;caller=(result or {}).get('binding')
    if checkpoint.exists():
        state,bank,bank_count=_checkpoint(checkpoint)
        if not bound(state.get('binding'),expected):raise ValueError('Changed scheduler checkpoint binding')
        caller=state['binding'];faces=state.get('faces');_cycles(faces)
    request=stage/'request.json'
    if request.exists():
        requested=read(request)
        if requested.get('input_sha256')!=expected.get('input_sha256'):raise ValueError('Changed scheduler request input')
        original=requested['input'];original=original['faces']if isinstance(original,dict)else original
        labels=sorted({v for f in original for v in f},key=lambda v:(isinstance(v,str),v));mapping={v:i for i,v in enumerate(labels)}
        normalized=[[mapping[v]for v in f]for f in original]
        if faces is not None and _cycles(faces)!=_cycles(normalized):raise ValueError('Changed scheduler normalized input')
        if faces is None:faces=normalized
    positive=any(body_witness(b,faces)for b in(result or {}).get('labeled_realizations',[]))
    answer=dict(result=result,positive=positive,ready=False,publication=False,conditional_frontier=False,
                milestone=[0,0,0,0],work={},positive_source='result.json'if positive else None)
    found=not positive and any(body_witness(b,faces)for b in bank);positive|=found
    if found and not answer['positive_source']:answer['positive_source']='checkpoint.json'
    answer['milestone'][:2]=[state.get('nodes',0),bank_count]
    answer['publication']=bool(state.get('publication_pending'))
    answer['ready']=answer['publication']or state.get('route')=='finite'
    if positive or answer['publication']:
        answer['positive']=positive;return answer
    if caller is None or faces is None:
        answer['positive']=positive;return answer
    parameter=stage/'parameter';current=parameter/'state.json'
    if current.exists():
        parent_raw=current.read_bytes();parent=json.loads(parent_raw)
        found,finished,ready=attempt_observation(parent,faces);positive|=found
        # Preserve the established initial-route policy. A finite parameter
        # cover alone does not show that its unfinished algebraic rows are
        # cheaper than the interval absence route.
        answer['work'].update(_durable_work(parent))
        answer['reflected_half_covered'] = any(reflected_half_covered(b) for b in parent.get('branches', []))
        answer['milestone'][2]+=finished
        if found and not answer['positive_source']:answer['positive_source']='parameter/state.json'
        if positive:
            answer['positive']=True;return answer
        islands_path=parameter/'islands/state.json'
        if islands_path.exists():
            root=islands_path.parent;islands=read(islands_path);binding=islands.get('binding',{})
            if (binding.get('caller')!=caller or binding.get('parent_state_sha256')!=digest(parent_raw)
                or binding.get('faces_sha256')!=_face_hash(faces)or islands.get('faces')!=faces
                or digest((root/'parent-state.json').read_bytes())!=digest(parent_raw)):
                raise ValueError('Changed scheduler island association')
            _,root_cover=_reference(root,islands['root_cover'])
            if root_cover.get('parent',{}).get('sha256')!=digest(parent_raw)or root_cover.get('faces_sha256')!=_face_hash(faces):
                raise ValueError('Changed scheduler root-prefix producer')
            found=any(body_witness(b,faces)for b in islands.get('bank',[]));positive|=found
            if found and not answer['positive_source']:answer['positive_source']='parameter/islands/state.json'
            answer['milestone'][1]=max(answer['milestone'][1],len(islands.get('bank',[])))
            answer['milestone'][3]=sum(j.get('status')in('decided','expanded','excluded_by_empty_prefix')for j in islands.get('jobs',{}).values())
            if positive:
                answer['positive']=True;return answer
            progress=islands.get('progress',{})
            island_ready=bool(islands.get('frontier'))and not islands.get('open')and root_cover.get('cover_complete')is True
            answer['conditional_frontier']=island_ready
            for task in islands.get('frontier',[]):
                attempt=task.get('attempt')
                if type(attempt)is not int or attempt<0:raise ValueError('Invalid retained conditional attempt')
                for index in range(attempt,-1,-1):
                    path,value=_conditional_attempt(root,task,index,faces)
                    if value is None:continue
                    found,finished,ready=attempt_observation(value,faces);positive|=found
                    if index==attempt:
                        answer['milestone'][2]+=finished
                        answer['work'].update({task['id']+':'+k:v for k,v in _durable_work(value).items()})
                        # Every frontier task is active. Readiness belongs to a
                        # committed attempt, not the transient last-progress job.
                        if island_ready:answer['ready']|=ready
                    if found and not answer['positive_source']:answer['positive_source']=str(path.relative_to(stage))
                    if positive:break
                if positive:break
        if not positive and (parameter/'attempt_history.json').exists():
            for record in read(parameter/'attempt_history.json'):
                key=record['plan_key']
                if not isinstance(key,str)or len(key)!=64 or any(c not in'0123456789abcdef'for c in key):raise ValueError('Invalid archived plan identity')
                path=parameter/'attempts'/(key+'.json');raw=path.read_bytes()
                if digest(raw)!=record.get('checkpoint_sha256'):raise ValueError('Changed archived parameter producer')
                found,_,_=attempt_observation(json.loads(raw),faces)
                if found:positive=True;answer['positive_source']=str(path.relative_to(stage));break
    # Native and port outer banks can lag a durable tail callback. Follow only
    # the actual route's named cut/fiber and checked exact-prefix context.
    native_path=stage/'native/state.json'
    if not positive and native_path.exists():
        native=read(native_path);binding=native.get('binding',{})
        if binding.get('caller')!=caller or binding.get('faces_sha256')!=_face_hash(faces):raise ValueError('Changed native scheduler source')
        for index,entry in enumerate(native.get('leaves',[])):
            if entry.get('directory')!='cut-'+str(index).zfill(4):raise ValueError('Changed native cut identity')
            folder=native_path.parent/entry['directory'];path=folder/'state.json'
            if not path.exists():continue
            leaf=read(path);producer=leaf.get('binding',{})
            if producer.get('caller')!=caller or producer.get('faces_sha256')!=_face_hash(faces):raise ValueError('Changed native leaf source')
            if (folder/'tails/state.json').exists():
                provenance={k:leaf.get('root_state')if k=='root_state'else leaf['artifacts'][k]for k in('selection','block','local_input','root_state')}
                found,finished=_tail_observation(folder/'tails',caller,faces,producer,provenance)
                positive|=found;answer['ready']=True;answer['milestone'][2]+=finished
                if found:answer['positive_source']=str((folder/'tails/state.json').relative_to(stage));break
    ports_path=stage/'ports/state.json'
    if not positive and ports_path.exists():
        ports,_,_=_checkpoint(ports_path);producer=ports.get('binding',{})
        if producer.get('caller')!=caller or producer.get('faces_sha256')!=_face_hash(faces):raise ValueError('Changed port scheduler source')
        for task in ports.get('tasks',[]):
            index=task.get('id')
            if type(index)is not int or index<0:raise ValueError('Invalid port task identity')
            folder=ports_path.parent/'fibers'/('task-'+str(index).zfill(6))/'tails'
            if not(folder/'state.json').exists():continue
            provenance=dict(kind='finite_fixed_port_fiber',plan=ports['plan'],pins=ports['pins'],
                task_sha256=_data_hash({k:task[k]for k in('id','parent','event_index','ports')}),fixed_ports=task['ports'],
                poses=task['poses'],point_cover=task['point_cover'])
            found,finished=_tail_observation(folder,caller,faces,producer,provenance)
            positive|=found;answer['ready']=True;answer['milestone'][2]+=finished
            if found:answer['positive_source']=str((folder/'state.json').relative_to(stage));break
    answer['positive']=positive
    return answer

def load(path,expected):
    path=Path(path)
    if path.exists():
        state=read(path)
        if state.get('schema')!=SCHEMA or state.get('binding')!=expected:raise ValueError('Changed route scheduler binding')
        return state
    return dict(schema=SCHEMA,binding=expected,phase='probe',slice_remaining=None,
                slice_budget=None,inflight=None,wall_seconds={route:0. for route in ROUTES},attempts=[],
                positive_seen=False,progress_baseline=dict(milestone=[0,0,0,0],work={}),
                exact_retry_seconds=EXACT_RETRY_SECONDS,interval_credit=0.,conditional_grace_used=False)

def next_work(state,observations,remaining,mode='auto',blocked=()):
    """Return route/allowance/reason; scheduling never changes search coverage."""
    exact=observations['exact'];state['positive_seen']|=exact['positive']
    if remaining<1:return None
    if mode!='auto':return None if mode in blocked else(mode,remaining,'explicit route')
    if state['positive_seen'] or exact['publication']:
        state.update(phase='exact_final',slice_remaining=None,slice_budget=None)
        return None if'exact'in blocked else('exact',remaining,'admissible body or completed geometry; enumerate/publish')
    if state['slice_remaining'] is not None and state['slice_remaining'] <= .25:
        route='interval'if state['phase'].startswith('interval')else'exact'
        advance(state,observations[route],state['progress_baseline'])
    phase=state['phase']
    route='interval'if phase.startswith('interval')else'exact'
    if route in blocked:
        available=[r for r in ROUTES if r not in blocked]
        if not available:return None
        route=available[0];phase=route+'_retry'
        state.update(phase=phase,slice_remaining=None,slice_budget=None)
    if state['slice_remaining']is None:
        # Preserve the established first interval allocation. Subsequent exact
        # trials are bounded, then back off while interval exclusions advance.
        budget=(10. if phase=='probe' else CONDITIONAL_GRACE_SECONDS if phase=='grace' else 80. if phase=='progress' else
                remaining/2 if phase=='interval' else
                INTERVAL_RETRY_SECONDS if route=='interval' else state['exact_retry_seconds'])
        if phase=='interval_retry' and state['interval_credit']>0:
            budget=min(budget,state['interval_credit'])
        state.update(slice_remaining=budget,slice_budget=budget,
                     progress_baseline=progress_snapshot(observations[route]))
    return route,min(remaining,max(0,state['slice_remaining'])),'resume '+phase if state['inflight']else phase

def advance(state,after,baseline):
    phase=state['phase'];grew=advanced(after,baseline)
    if phase=='probe':
        if after['ready']:
            state['phase']='progress'
        elif after.get('conditional_frontier') and not state['conditional_grace_used']:
            # Completing the root prefix cover can consume the initial probe.
            # Give its active conditional jobs one short chance to commit a
            # closure/finite cover; this grace is never renewed on a resume.
            state['conditional_grace_used']=True
            state['phase']='grace'
        else:state['phase']='interval'
    elif phase=='grace':
        state['phase']='progress' if after['ready'] else 'interval'
    elif phase=='progress':
        state['phase']='progress' if after['ready'] and grew else 'interval'
    elif phase=='interval':
        # Allow a progressing symmetric cover to finish without consuming the
        # next exact retry. The credit is spent once, even across invocations.
        if grew and after.get('reflected_half_covered'):
            state['interval_credit'] = min(30., state['slice_budget'] or 0.)
            state['phase'] = 'interval_retry'
        else:
            state['phase'] = 'exact_retry'
    elif phase=='interval_retry':
        state['interval_credit']=max(0,state['interval_credit']-(state['slice_budget']or 0))
        state['phase']='interval_retry' if grew and state['interval_credit']>.25 else 'exact_retry'
    else:
        if grew:
            state['exact_retry_seconds']=EXACT_RETRY_SECONDS
            state['phase']='exact_retry'
        else:
            spent=state['slice_budget']or state['exact_retry_seconds']
            state['interval_credit']=NO_PROGRESS_BACKOFF*spent
            # A slow atomic algebraic operation may need a longer uninterrupted
            # slice. Escalation persists across invocations; no fixed cap starves it.
            state['exact_retry_seconds']=max(state['exact_retry_seconds'],spent)*2
            state['phase']='interval_retry'
    state['slice_remaining']=None
    state['slice_budget']=None
    state['inflight']=None

def record(state,route,allowance,seconds,code,before,after,*,interrupted=False):
    phase=state['phase'];state['wall_seconds'][route]+=seconds
    state['attempts'].append(dict(route=route,phase=phase,allowance=allowance,wall_seconds=seconds,
                                  exit_code=code,interrupted=interrupted,positive=after['positive'],
                                  milestone=after['milestone'],work=after.get('work',{})))
    state['positive_seen']|=after['positive']
    if state['slice_remaining']is not None:state['slice_remaining']=max(0,state['slice_remaining']-seconds)
    if interrupted:
        if state['inflight'] is not None:state['inflight']['accounted']=True
        return
    state['inflight']=None
    if code==0:return
    if state['slice_remaining']is not None and state['slice_remaining']>.25 and seconds>=allowance-.25:
        return # Invocation ended before its saved slice; resume that slice.
    advance(state,after,state.get('progress_baseline',progress_snapshot(before)))

def recover(state,observations):
    """Recover committed engine time after a lost frontend; never count downtime.

    Ordinary interruption already records measured wall time. If the frontend
    vanished before that commit, only a new cumulative producer time can debit
    the old slice. This does not claim cleanup of a hard-killed process tree.
    """
    pending=state.get('inflight')
    if not pending or pending.get('accounted'):return
    route=pending['route'];value=observations[route]['result'] or {}
    elapsed=max(0,float(value.get('elapsed_seconds') or 0)-pending.get('engine_seconds_before',0))
    charged=min(pending['allowance'],elapsed)
    if state['slice_remaining'] is not None:
        state['slice_remaining']=max(0,state['slice_remaining']-charged)
    state['attempts'].append(dict(route=route,phase=pending['phase'],interrupted=True,
                                  recovered_engine_seconds=charged,wall_seconds=None))
    pending['accounted']=True

def select_result(observations,previous=None):
    positive=any(o['positive']for o in observations.values())
    complete=[(r,o['result'])for r,o in observations.items()if o['result']and o['result'].get('complete')is True]
    if any(v.get('realization_count')==0 for _,v in complete) and positive:
        raise ValueError('Complete EMPTY route conflicts with an admissible realization')
    if len({v.get('realization_count')for _,v in complete})>1:raise ValueError('Completed routes disagree on count')
    if complete:return complete[0]
    candidates=[(r,o['result'])for r,o in observations.items()if o['result']is not None]
    if not candidates:return None,None
    return max(candidates,key=lambda rv:(len(rv[1].get('labeled_realizations',[])),rv[0]==previous))
