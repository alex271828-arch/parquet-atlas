"""Durable zero-seed finite port cover; bodies use the existing finite tails.

The normal engine owns locking, the absolute deadline and final publication.
This module never enumerates an unassigned continuous port parameter.
"""
from collections import defaultdict
from copy import deepcopy
from hashlib import sha256
import json
import math
from pathlib import Path
import sys
from time import monotonic

HERE=Path(__file__).resolve().parent
for _name in ('port_geometry','port_incidence','port_reconstruction','port_rational','port_scheduler','port_gram'):
    _module=sys.modules.get(_name)
    if _module is not None and Path(getattr(_module,'__file__','')).resolve()!=HERE/(_name+'.py'):
        raise ImportError('Foreign finite-port helper '+_name)
import port_geometry as G
import port_incidence as P
import port_reconstruction as R
import port_rational as Q
import port_scheduler as S
import port_gram as K
import checkpoint_store as C

SCHEMA='normal-finite-port-cover-v2'
PLAN='normal-zero-seed-port-plan-v2'


def digest(value):return sha256(json.dumps(value,sort_keys=True,separators=(',',':'),allow_nan=False).encode()).hexdigest()
def filehash(path):return sha256(Path(path).read_bytes()).hexdigest()
def read(path):return json.loads(Path(path).read_bytes())
def read_state(path):return C.read_state(path)
def _save(path,value):C._atomic_write(Path(path),(json.dumps(value,sort_keys=True,separators=(',',':'),allow_nan=False)+'\n').encode())


def _due(deadline):
    if type(deadline)not in(int,float)or not math.isfinite(deadline):raise ValueError('Finite absolute deadline required')
    if monotonic()>=deadline:raise TimeoutError('Finite-port allowance')


def selected(binding):
    if not isinstance(binding,dict)or not {'input_sha256','source','runtime'}<=set(binding):
        raise ValueError('Full normal-engine binding required')
    actual={p.name:filehash(p)for p in HERE.iterdir()if p.is_file()and p.suffix in('.py','.c','.h')and not p.name.startswith('test_')}
    if actual!=binding['source']:raise ValueError('Changed finite-port engine source')
    for filename in actual:
        if filename.endswith('.py'):
            module=sys.modules.get(filename[:-3])
            if module is not None and Path(getattr(module,'__file__','')).resolve()!=HERE/filename:
                raise ImportError('Foreign selected helper '+filename)
    sys.path[:]=[str(HERE)]+[p for p in sys.path if p!=str(HERE)]
    import runtime
    if runtime.identity()!=binding['runtime']:raise ValueError('Changed finite-port arithmetic')
    return runtime


def identity(faces,binding):
    selected(binding)
    return dict(schema=SCHEMA,faces_sha256=digest(faces),caller=deepcopy(binding))


def _domain(faces):
    if (not isinstance(faces,list)or not faces or any(not isinstance(f,list)or len(f)<3
        or any(type(v)is not int for v in f)or len(set(f))!=len(f)for f in faces)):
        raise ValueError('Normalized simple regular face cycles required')
    edges=defaultdict(list)
    for i,f in enumerate(faces):
        for a,b in zip(f,f[1:]+f[:1]):edges[tuple(sorted((a,b)))].append((i,a,b))
    if any(len(e)!=2 or e[0][1:]!=e[1][1:][::-1]for e in edges.values()):raise ValueError('Coherent closed face uses required')
    vertices=set().union(*map(set,faces))
    if len(vertices)-len(edges)+len(faces)!=2:raise ValueError('Spherical Euler characteristic required')
    adj=defaultdict(set)
    for e in edges.values():a,b=e[0][0],e[1][0];adj[a].add(b);adj[b].add(a)
    todo=[0];seen=set()
    while todo:
        v=todo.pop()
        if v not in seen:seen.add(v);todo.extend(adj[v]-seen)
    if len(seen)!=len(faces):raise ValueError('Connected face dual required')


def discover(faces,deadline):
    """Pure incidence; derived odd-walk pins remain distinct from input pins."""
    _due(deadline);_domain(faces);quotient=P.quotient(faces);ctx=S.Context(quotient)
    triangle=Q.triangle_pin_plan(quotient,deadline=deadline)
    initial=ctx.pins|{r['class_id']for r in triangle['derived_pins']}
    try:known,events=ctx.closure(initial,deadline)
    except S.Budget as error:raise TimeoutError(str(error))from error
    full=all(s['degree']in(3,4,5)and not s['unrepresented_gram_pairs']for s in quotient['stars'])
    supported=known==ctx.classes and full
    result=dict(schema=PLAN,faces=deepcopy(faces),faces_sha256=digest(faces),base_face=0,
        quotient=quotient,triangle_plan=triangle,input_pin_classes=sorted(ctx.pins),
        initial_classes=sorted(initial),reached_classes=sorted(known),events=events,
        free_seed_classes=[],supported=supported,
        reason=None if supported else'No zero-seed complete full-Gram port schedule',
        sources={n:filehash(HERE/n)for n in ('port_incidence.py','port_scheduler.py','port_rational.py')},
        gram_schedule=_gram_schedule(quotient,initial,events))
    _due(deadline);return result


def _check_plan(plan,expected):
    if (plan.get('schema')!=PLAN or plan.get('faces_sha256')!=expected['faces_sha256']
        or digest(plan['faces'])!=expected['faces_sha256']or plan.get('base_face')!=0
        or plan.get('free_seed_classes')!=[]
        or any(expected['caller']['source'].get(n)!=v for n,v in plan['sources'].items())):
        raise ValueError('Changed zero-seed plan binding')
    q=plan['quotient'];ctx=S.Context(q);triangle=plan['triangle_plan']
    if (triangle.get('quotient_sha256')!=digest(q)or triangle.get('complete_incidence_plan')is not True
        or triangle.get('helper_sha256')!=expected['caller']['source']['port_rational.py']):
        raise ValueError('Changed derived-pin plan association')
    initial=ctx.pins|{r['class_id']for r in triangle['derived_pins']}
    if plan['input_pin_classes']!=sorted(ctx.pins)or plan['initial_classes']!=sorted(initial):raise ValueError('Changed original/derived pin union')
    known=set(initial)
    for event in plan['events']:
        star=ctx.stars[event['vertex']];positions=[i for i,c in enumerate(star['port_classes'])if c in known]
        added=sorted(set(star['port_classes'])-known)
        if (not added or not ctx.eligibility[event['vertex']]['eligible']
            or event['hypothesis']!=ctx.eligibility[event['vertex']]
            or event['known_positions']!=positions or event['known_class_values']!=sorted(set(star['port_classes'])&known)
            or event['added_classes']!=added or event['ray_order']!=S.ray_order(star['degree'],positions)):
            raise ValueError('Changed finite event hypothesis or coverage')
        known.update(added)
    supported=known==ctx.classes and all(s['degree']in(3,4,5)and not s['unrepresented_gram_pairs']for s in q['stars'])
    if plan['reached_classes']!=sorted(known)or plan['supported']is not supported:raise ValueError('False zero-seed coverage claim')
    if plan.get('gram_schedule')!=_gram_schedule(q,initial,plan['events']):raise ValueError('Changed first-full-star schedule')
    return True


def _gram_schedule(quotient,initial,events):
    known=set(initial);first={};constructed={e['vertex']:j+1 for j,e in enumerate(events)}
    for stage in range(len(events)+1):
        if stage:known.update(events[stage-1]['added_classes'])
        for i,star in enumerate(quotient['stars']):
            if i not in first and set(star['port_classes'])<=known:first[i]=stage
    return [dict(star_index=i,vertex=s['vertex'],support=sorted(set(s['port_classes'])),
                 star_sha256=digest(s),first_known_stage=first.get(i),construction_stage=constructed.get(s['vertex']))
            for i,s in enumerate(quotient['stars'])]


def _gram_required(plan,task):
    stage=task['event_index']
    return [r['star_index']for r in plan['gram_schedule']if r['first_known_stage']is not None
            and r['first_known_stage']<=stage
            and(r['construction_stage']is None or r['construction_stage']>stage)]


def _local_ports(plan,task,index):
    support=set(plan['gram_schedule'][index]['support'])
    values=[r for r in task['ports']if r[0]in support]
    if {r[0]for r in values}!=support:raise ValueError('Full-star receipt lacks known support')
    return values


def _gram_parents(state,plan,task,index):
    return dict(_parents(state,task),star_index=index,
                star_sha256=plan['gram_schedule'][index]['star_sha256'],
                local_ports_sha256=digest(_local_ports(plan,task,index)))


def _gram_cover(plan,task,index,exact,runtime,deadline):
    star=plan['quotient']['stars'][index];local=_local_ports(plan,task,index)
    proof=K.full_star_check(star,{c:runtime.parse(t)for c,t in local},exact=exact,deadline=deadline)
    if proof.get('complete')is not True:raise ValueError('Incomplete full-star check returned')
    return dict(task=_task_key(task),star_index=index,star_sha256=digest(star),local_ports=local,
                proof=_proof(proof,exact.A),complete=True)


def _inherit_gram(plan,parent,child):
    """Exact text association only: differing representations are checked anew."""
    required=set(_gram_required(plan,child))
    return deepcopy([r for r in parent['gram_checks']if r['star_index']in required
                     and _local_ports(plan,parent,r['star_index'])==_local_ports(plan,child,r['star_index'])])


def _gram_status(state,out,expected,plan,task):
    """Check receipt/ancestry metadata only; never replay local arithmetic."""
    tasks=state['tasks'];ancestry=set();node=task
    while node is not None:
        if node['id']in ancestry:raise ValueError('Cyclic Gram receipt ancestry')
        ancestry.add(node['id']);parent=node['parent']
        if parent is not None and(type(parent)is not int or not 0<=parent<node['id']):raise ValueError('Changed Gram ancestry')
        node=None if parent is None else tasks[parent]
    required=set(_gram_required(plan,task));passed=set();failed=None;seen=set()
    records=task.get('gram_checks')
    if not isinstance(records,list):raise ValueError('Missing v2 full-star check frontier')
    for record in records:
        if not isinstance(record,dict)or set(record)!={'star_index','origin_task','receipt'}:raise ValueError('Malformed Gram receipt record')
        i,origin=record['star_index'],record['origin_task']
        if (type(i)is not int or i not in required or i in seen or type(origin)is not int
            or origin not in ancestry or failed is not None):raise ValueError('Repeated, premature or nonancestral Gram receipt')
        seen.add(i);producer=tasks[origin]
        if origin!=task['id']and record not in producer.get('gram_checks',[]):raise ValueError('Uncommitted inherited Gram receipt')
        data=_artifact(out,record['receipt'],expected,'star_gram',_gram_parents(state,plan,producer,i))
        local=_local_ports(plan,task,i);proof=data['proof'];binding=proof.get('binding',{});exact=binding.get('exact',{})
        if (data.get('complete')is not True or data['task']!=_task_key(producer)or data['star_index']!=i
            or data['star_sha256']!=plan['gram_schedule'][i]['star_sha256']or data['local_ports']!=local
            or proof.get('schema')!=K.SCHEMA or proof.get('complete')is not True
            or proof.get('star_sha256')!=data['star_sha256']
            or binding.get('sources')!={n:expected['caller']['source'][n]for n in ('port_gram.py','port_geometry.py')}
            or exact.get('schema')!=G.SCHEMA
            or exact.get('helper_sha256')!=expected['caller']['source']['port_geometry.py']
            or exact.get('runtime')!=expected['caller']['runtime']or exact.get('runtime_path')!=str(HERE/'runtime.py')
            or proof.get('geometry_complete')is not False or proof.get('realization_counts')is not None):
            raise ValueError('Changed full-star arithmetic/input binding')
        known=proof.get('known_port_values',{}).get('$map',[])
        if (not isinstance(known,list)or any(not isinstance(r,list)or len(r)!=2
            or type(r[0])is not int or not isinstance(r[1],dict)or set(r[1])!={'$exact'}for r in known)
            or sorted([[c,v['$exact']]for c,v in known])!=local):
            raise ValueError('Changed checked local port projection')
        rows=proof.get('checked_rows');bad=proof.get('violated_row')
        if not isinstance(rows,list)or not rows:raise ValueError('Missing necessary Gram comparisons')
        if proof.get('excluded')is True:
            if (origin!=task['id']or proof.get('passes_local_gram')is not False or bad!=rows[-1]
                or bad.get('satisfied')is not False or any(r.get('satisfied')is not True for r in rows[:-1])):
                raise ValueError('Unsubstantiated or inherited Gram failure')
            failed=record
        elif(proof.get('excluded')is False and proof.get('passes_local_gram')is True and bad is None
             and all(r.get('satisfied')is True for r in rows)):
            passed.add(i)
        else:raise ValueError('Incomplete Gram decision')
    return passed,failed


def _reference(out,path):return dict(path=Path(path).relative_to(out).as_posix(),sha256=filehash(path))


def _artifact(out,reference,expected,kind,parents):
    if not isinstance(reference,dict)or set(reference)!={'path','sha256'}:raise ValueError('Malformed finite-port reference')
    rel=Path(reference['path']);root=Path(out).resolve();path=(root/rel).resolve()
    if rel.is_absolute()or '..'in rel.parts or not path.is_relative_to(root)or filehash(path)!=reference['sha256']:
        raise ValueError('Changed finite-port artifact')
    data=read(path);meta=data.pop('_finite_port_stage',None)
    if meta!=dict(binding_sha256=digest(expected),kind=kind,parents=parents,payload_sha256=digest(data)):
        raise ValueError('Changed finite-port producer/parent graph')
    return data


def _stage(out,relative,expected,kind,parents,produce):
    path=Path(out)/relative;path.parent.mkdir(parents=True,exist_ok=True)
    if not path.exists():
        data=produce()
        if not isinstance(data,dict)or '_finite_port_stage'in data:raise ValueError('Malformed stage producer')
        _save(path,dict(data,_finite_port_stage=dict(binding_sha256=digest(expected),kind=kind,parents=parents,payload_sha256=digest(data))))
    ref=_reference(out,path)
    return ref,_artifact(out,ref,expected,kind,parents)


def _proof(value,A):
    if type(value)is A:return {'$exact':value.text()}
    if isinstance(value,dict):
        if all(isinstance(k,str)for k in value):return {k:_proof(v,A)for k,v in value.items()}
        return {'$map':[[k,_proof(v,A)]for k,v in value.items()]}
    if isinstance(value,(list,tuple)):return [_proof(v,A)for v in value]
    if value is None or type(value)in(str,int,bool,float):return value
    raise ValueError('Unsupported proof scalar')


def _port_text(values):return [[c,v.text()]for c,v in sorted(values.items())]
def _port_shape(values):
    return (isinstance(values,list)and all(isinstance(r,list)and len(r)==2 and type(r[0])is int and isinstance(r[1],str)and r[1]for r in values)
            and [r[0]for r in values]==sorted(set(r[0]for r in values)))
def _task_key(task):return {k:task[k]for k in ('id','parent','event_index','ports')}
def _parents(state,task):return dict(plan=state['plan'],pins=state['pins'],task_sha256=digest(_task_key(task)))
def _fiber(task):return 'fibers/task-'+str(task['id']).zfill(6)


def _pins(plan,exact,deadline):
    values={};records=[];conflicts=[]
    def add(cid,value,origin):
        _due(deadline);records.append(dict(class_id=cid,value=value.text(),source=origin))
        if cid in values and values[cid]!=value:conflicts.append(dict(class_id=cid,first=values[cid].text(),other=value.text(),source=origin))
        else:values[cid]=value
    for row in plan['quotient']['classes']:
        for src in row['pin_sources']:add(row['id'],-exact.cosine(2,src['face_size']),dict(kind='original_face',record=src))
    for row in plan['triangle_plan']['derived_pins']:
        if row['value']!='0':raise ValueError('Unsupported derived pin')
        add(row['class_id'],exact.A(),dict(kind='derived_odd_walk',record=row))
    if sorted(values)!=plan['initial_classes']:raise ValueError('Pin union lost a class')
    return dict(records=records,values=_port_text(values),conflicts=conflicts,complete=True)


def _check_pins(plan,pins):
    expected=[dict(class_id=row['id'],source=dict(kind='original_face',record=src))
        for row in plan['quotient']['classes']for src in row['pin_sources']]
    expected += [dict(class_id=row['class_id'],source=dict(kind='derived_odd_walk',record=row))
        for row in plan['triangle_plan']['derived_pins']]
    if (pins.get('complete')is not True or not _port_shape(pins['values'])
        or [r[0]for r in pins['values']]!=plan['initial_classes']
        or [{k:r[k]for k in ('class_id','source')}for r in pins['records']]!=expected):
        raise ValueError('Changed original/derived exact pin association')
    first={}
    for row in pins['records']:
        if not isinstance(row['value'],str)or not row['value']:raise ValueError('Missing exact pin value')
        first.setdefault(row['class_id'],row['value'])
    if pins['values']!=[[c,v]for c,v in sorted(first.items())]:raise ValueError('Changed first consistent pin assignment')
    for conflict in pins['conflicts']:
        if (conflict.get('class_id')not in first or conflict.get('first')!=first[conflict['class_id']]
            or conflict.get('other')==conflict.get('first')
            or dict(class_id=conflict['class_id'],value=conflict['other'],source=conflict['source'])not in pins['records']):
            raise ValueError('Changed exact pin contradiction witness')


def _event_cover(plan,task,exact,runtime,deadline):
    event=plan['events'][task['event_index']];star=next(s for s in plan['quotient']['stars']if s['vertex']==event['vertex'])
    values={c:runtime.parse(t)for c,t in task['ports']};position=event['ray_order']['selected_positions'][0]
    matched=False
    if star['degree']==4:
        start=(position-1)%4;sizes=[star['corner_sizes'][(start+i)%4]for i in range(4)]
        matched=(sizes[3],sizes[2])in((sizes[0],sizes[1]),(sizes[1],sizes[0]))
    if matched:
        proof=Q.rational_children(star,values,position,exact=exact,deadline=deadline)
        done=proof['complete_local_port_cover'];method='rational_four_port'
    else:
        proof=G.local_port_children(star,values,event['ray_order'],exact=exact,deadline=deadline)
        done=proof['complete'];method='signed_local_geometry'
    if done is not True:raise ValueError('Incomplete local operation returned')
    live=[];children=[]
    for i,row in enumerate(proof['children']):
        _due(deadline);local=row['port_values']
        if set(local)!=set(star['port_classes'])or any(type(v)is not exact.A for v in local.values()):raise ValueError('Incomplete joint local tuple')
        if any(c in values and values[c]!=v for c,v in local.items()):raise ValueError('Local child contradicts known class')
        full=dict(values);full.update(local)
        if set(full)!=set(values)|set(event['added_classes']):raise ValueError('Wrong added port set')
        equal=next((j for j,v in enumerate(live)if full==v),None)
        if equal is None:live.append(full);children.append(dict(ports=_port_text(full),incoming_indices=[i]))
        else:children[equal]['incoming_indices'].append(i)
    return dict(task=_task_key(task),event=event,method=method,proof=_proof(proof,exact.A),
        raw_child_count=len(proof['children']),children=children,complete=True,
        quotient='identical_full_port_maps_only_all_proper_hands_restored_later')


def _poses(plan,task,exact,runtime,deadline):
    values={c:runtime.parse(t)for c,t in task['ports']}
    proof=R.reconstruct(plan['faces'],plan['quotient'],values,exact=exact,deadline=deadline,base_face=plan['base_face'])
    if proof['complete']is not True:raise ValueError('Incomplete pose cover returned')
    return dict(task=_task_key(task),proof=_proof(proof,exact.A),complete=True,
        placements=[dict(index=i,points=runtime.pack(p['points']))for i,p in enumerate(proof['placements'])])


def _point_decision(plan,placement,runtime,deadline,cache):
    import exact_extension as X
    _due(deadline);points=runtime.unpack(placement['points']);labels=sorted(set().union(*map(set,plan['faces'])))
    if sorted(points)!=labels or any(len(q)!=3 or any(type(x)is not runtime.A for x in q)for q in points.values()):
        raise ValueError('Pose lost normalized labels/exact scalar types')
    if 'req'not in cache:cache['req']=X.requirements(plan['faces'])
    bad=X.check(points,cache['req']);_due(deadline)
    if bad is not None:return dict(pose_index=placement['index'],status='excluded',witness=bad)
    if 'base'not in cache:cache['base']=runtime.initial(plan['faces'],plan['base_face'])
    if any(points[v]!=p for v,p in cache['base'].items()):raise ValueError('Changed canonical base gauge')
    record=dict(id=placement['index']+1,status='exact_local_prefix',points=runtime.pack(points),
        source_pose_index=placement['index'],geometry_complete=False,realization_counts=None)
    record['record_sha256']=digest(record)
    return dict(pose_index=placement['index'],status='retained',prefix=record)


def _context(plan,state,task,cover):
    return dict(faces=plan['faces'],base_face=plan['base_face'],known_labels=sorted(set().union(*map(set,plan['faces']))),
        prefixes=cover['prefixes'],complete_local_prefix_cover=True,
        prefix_cover_binding=dict(kind='finite_fixed_port_fiber',route=state['binding'],plan=state['plan'],pins=state['pins'],
            task_sha256=digest(_task_key(task)),fixed_ports=task['ports'],poses=task['poses'],point_cover=task['point_cover']))


def _body_bank(states):
    bank=[];seen=set()
    for state in states:
        for body in state['bank']:
            key=tuple(body['squared_distances_exact'])
            if key not in seen:seen.add(key);bank.append(dict(body,id=len(bank)+1))
    return bank


def _tail_state(out,state,task,plan):
    import native_tails as T
    parents=dict(_parents(state,task),poses=task['poses'],point_cover=task['point_cover'])
    context=_artifact(out,task['context'],state['binding'],'tail_context',parents)
    cover=_artifact(out,task['point_cover'],state['binding'],'point_cover',dict(_parents(state,task),poses=task['poses']))
    if context!=_context(plan,state,task,cover):raise ValueError('Changed fixed-fiber tail context')
    directory=Path(out)/_fiber(task)/'tails';path=directory/'state.json'
    if not path.exists():return context,None
    if task['status']=='done'and task.get('tail_state')!=_reference(out,path):raise ValueError('Changed completed tail state')
    value=T.read(path);T.check_state(value,directory,T.identity(context,state['binding']['caller']))
    return context,value


def check_state(state,out,expected):
    """Cheap source-bound tree accounting; no port/pose/classifier replay."""
    out=Path(out).resolve()
    if (state.get('schema')!=SCHEMA or state.get('binding')!=expected or state.get('realization_counts')is not None
        or state.get('coverage_kind')!='finite_ports'):raise ValueError('Changed finite-port state binding')
    if state.get('plan')is None:
        if state['tasks']or state['bank']or state['complete']:raise ValueError('Unplanned cover contains results')
        return True
    plan=_artifact(out,state['plan'],expected,'plan',{});_check_plan(plan,expected)
    if state.get('pins')is None:
        if state['tasks']or state['bank']or state['complete']:raise ValueError('Unpinned cover contains results')
        return True
    pins=_artifact(out,state['pins'],expected,'pins',dict(plan=state['plan']))
    _check_pins(plan,pins)
    tasks=state['tasks'];ids=[t['id']for t in tasks]
    if ids!=list(range(len(ids)))or state['next_task_id']!=len(ids):raise ValueError('Changed append-only task allocation')
    if pins['conflicts']:
        if tasks or state['frontier']or state['bank']:raise ValueError('Conflicting pins have descendants')
    elif tasks:
        if _task_key(tasks[0])!=dict(id=0,parent=None,event_index=0,ports=pins['values']):raise ValueError('Changed root port task')
    elif state['complete']:raise ValueError('Missing zero-seed root task')
    claimed=[];pending=[];tail_states=[]
    for task in tasks:
        if not _port_shape(task['ports'])or not 0<=task['event_index']<=len(plan['events']):raise ValueError('Malformed task port support')
        known=set(plan['initial_classes'])
        for event in plan['events'][:task['event_index']]:known.update(event['added_classes'])
        if [r[0]for r in task['ports']]!=sorted(known):raise ValueError('Task lost known classes')
        status=task['status']
        if status in('pending','fiber'):pending.append(task['id'])
        elif status not in('expanded','excluded','gram_excluded','done'):raise ValueError('Unknown port task status')
        passed,failed=_gram_status(state,out,expected,plan,task)
        if status=='gram_excluded':
            if (failed is None or task['children']or task.get('event')is not None
                or any(task.get(k)is not None for k in ('poses','context','point_cover','tail_state'))
                or task.get('decisions')):raise ValueError('Unsubstantiated Gram-excluded parent')
            continue
        if failed is not None and status!='pending':raise ValueError('Gram failure advanced into geometry')
        if status in('expanded','excluded','fiber','done')and(failed is not None or passed!=set(_gram_required(plan,task))):
            raise ValueError('Port split/poses preceded required full-star checks')
        if task['event_index']<len(plan['events']):
            if status in('fiber','done'):raise ValueError('Incomplete port tuple reached poses')
            if status in('expanded','excluded'):
                data=_artifact(out,task['event'],expected,'event',_parents(state,task))
                if data.get('complete')is not True or data['task']!=_task_key(task)or data['event']!=plan['events'][task['event_index']]:raise ValueError('Changed event cover')
                if (data['raw_child_count']!=len(data['proof']['children'])
                    or data['method']not in('rational_four_port','signed_local_geometry')
                    or data['proof'].get('complete_local_port_cover'if data['method']=='rational_four_port'else'complete')is not True):
                    raise ValueError('Changed complete local operation association')
                children=data['children'];incoming=[i for c in children for i in c['incoming_indices']]
                if sorted(incoming)!=list(range(data['raw_child_count']))or len(task['children'])!=len(children):raise ValueError('Lost signed local child occurrence')
                if (status=='excluded')!=(not children):raise ValueError('False local exclusion')
                for child_id,row in zip(task['children'],children):
                    if type(child_id)is not int or not task['id']<child_id<len(tasks):raise ValueError('Changed child allocation')
                    child=tasks[child_id];claimed.append(child_id)
                    if _task_key(child)!=dict(id=child_id,parent=task['id'],event_index=task['event_index']+1,ports=row['ports']):raise ValueError('Changed joint child tuple')
        else:
            if status in('expanded','excluded'):raise ValueError('Full tuple lacks a fiber cover')
            if task.get('poses')is not None:
                poses=_artifact(out,task['poses'],expected,'poses',_parents(state,task))
                if (poses.get('complete')is not True or poses['task']!=_task_key(task)
                    or poses['proof'].get('complete')is not True
                    or len(poses['proof']['placements'])!=len(poses['placements'])
                    or [p['index']for p in poses['placements']]!=list(range(len(poses['placements'])))):
                    raise ValueError('Changed fixed-tuple pose cover')
                decisions=[]
                for i,ref in enumerate(task['decisions']):
                    if i>=len(poses['placements']):raise ValueError('Extra point decision')
                    data=_artifact(out,ref,expected,'point_decision',dict(_parents(state,task),poses=task['poses'],pose_index=i))
                    if data['pose_index']!=i or data['status']not in('retained','excluded'):raise ValueError('Changed pose exclusion partition')
                    if data['status']=='excluded'and (not isinstance(data.get('witness'),dict)
                        or data['witness'].get('reason')not in('coincident distinct labels','incorrect prescribed chord')):
                        raise ValueError('Unsubstantiated pose exclusion')
                    if data['status']=='retained':
                        record=data['prefix']
                        if record['points']!=poses['placements'][i]['points']or record['source_pose_index']!=i or record['record_sha256']!=digest({k:v for k,v in record.items()if k!='record_sha256'}):raise ValueError('Changed retained exact pose')
                    decisions.append(data)
                if task.get('point_cover')is not None:
                    cover=_artifact(out,task['point_cover'],expected,'point_cover',dict(_parents(state,task),poses=task['poses']))
                    expected_cover=dict(complete=True,pose_count=len(poses['placements']),decisions=task['decisions'],prefixes=[d['prefix']for d in decisions if d['status']=='retained'],excluded_pose_indices=[d['pose_index']for d in decisions if d['status']=='excluded'])
                    if len(decisions)!=len(poses['placements'])or cover!=expected_cover:raise ValueError('Unaccounted full pose partition')
                elif task.get('context')is not None:raise ValueError('Tail precedes point partition')
                if task.get('context')is not None:
                    _,tails=_tail_state(out,state,task,plan)
                    if tails is not None:tail_states.append(tails)
                    if status=='done':
                        import native_tails as T
                        if tails is None or not T.complete(tails):raise ValueError('Unfinished tail marked done')
                elif status=='done':raise ValueError('Completed fiber lacks tail context')
            elif task.get('decisions')or status=='done':raise ValueError('Decisions lack pose cover')
    if sorted(claimed)!=list(range(1,len(tasks)))or state['frontier']!=pending:raise ValueError('Lost or orphaned task frontier')
    bank=_body_bank(tail_states)
    if any(body not in bank for body in state['bank']):raise ValueError('Outer bank lacks accepted tail source')
    if state['complete']:
        if state['status']!='complete'or state['frontier']or state['active_operation']is not None or state['bank']!=bank or not plan['supported']:
            raise ValueError('Incomplete finite-port cover claimed complete')
    return True


def complete(state,out,expected):
    check_state(state,out,expected)
    return state.get('complete')is True and state.get('status')=='complete'


def run(faces,out,deadline,*,binding,prepared=None,on_commit=None):
    """One shared allowance. Atomic local/pose timeouts leave their parent pending."""
    _due(deadline);expected=identity(faces,binding);runtime=selected(binding)
    out=Path(out).resolve();out.mkdir(parents=True,exist_ok=True);path=out/'state.json';started=monotonic()
    if path.exists():
        state=read_state(path);check_state(state,out,expected)
        if state['complete']:return state
    else:
        state=dict(schema=SCHEMA,binding=expected,coverage_kind='finite_ports',status='open',complete=False,
            realization_counts=None,bank=[],plan=None,pins=None,tasks=[],frontier=[],next_task_id=0,
            stage='allocated',seconds=0,stage_seconds={},reason=None,active_operation=None,interrupted_operations=[])
        C.write_state(path,state)
    if state['active_operation']is not None:
        state['interrupted_operations'].append(state['active_operation']);state['active_operation']=None
    last=started
    def commit(phase):
        nonlocal last
        now=monotonic();state['seconds']+=now-last;last=now;state['stage']=phase;C.write_state(path,state)
        if on_commit is not None:on_commit(phase,state)
    def stage(relative,kind,parents,produce):
        _due(deadline);state['active_operation']=dict(kind=kind,path=relative);commit(kind+'_running');began=monotonic()
        answer=_stage(out,relative,expected,kind,parents,produce)
        state['stage_seconds'][kind]=state['stage_seconds'].get(kind,0)+monotonic()-began
        state['active_operation']=None;return answer
    def add_bank(bodies):
        seen={tuple(b['squared_distances_exact'])for b in state['bank']}
        for body in bodies:
            key=tuple(body['squared_distances_exact'])
            if key not in seen:seen.add(key);state['bank'].append(dict(json.loads(json.dumps(body,allow_nan=False)),id=len(state['bank'])+1))
    try:
        state['plan'],plan=stage('plan.json','plan',{},lambda:deepcopy(prepared)if prepared is not None else discover(faces,deadline))
        _check_plan(plan,expected);commit('plan_ready')
        if not plan['supported']:state.update(status='unsupported',reason=plan['reason']);commit('unsupported');return state
        exact=G.Exact(runtime,runtime_path=HERE/'runtime.py',runtime_binding=binding['runtime'])
        state['pins'],pins=stage('pins.json','pins',dict(plan=state['plan']),lambda:_pins(plan,exact,deadline));commit('pins_ready')
        if pins['conflicts']:
            state.update(status='complete',complete=True,reason=None);commit('complete');check_state(state,out,expected);return state
        if not state['tasks']:
            state['tasks'].append(dict(id=0,parent=None,event_index=0,ports=pins['values'],status='pending',children=[],gram_checks=[]))
            state['next_task_id']=1;state['frontier']=[0];commit('root_task')
        cache={}
        while state['frontier']:
            _due(deadline);task=state['tasks'][state['frontier'][0]];parents=_parents(state,task)
            passed,failed=_gram_status(state,out,expected,plan,task)
            if failed is None:
                for index in _gram_required(plan,task):
                    if index in passed:continue
                    ref,_=stage('grams/task-'+str(task['id']).zfill(6)+'/star-'+str(index).zfill(6)+'.json',
                        'star_gram',_gram_parents(state,plan,task,index),lambda i=index:_gram_cover(plan,task,i,exact,runtime,deadline))
                    task['gram_checks'].append(dict(star_index=index,origin_task=task['id'],receipt=ref))
                    passed,failed=_gram_status(state,out,expected,plan,task);commit('gram_decided')
                    if failed is not None:break
            if failed is not None:
                task['status']='gram_excluded';state['frontier']=state['frontier'][1:];commit('gram_excluded');continue
            if task['event_index']<len(plan['events']):
                ref,data=stage('events/task-'+str(task['id']).zfill(6)+'.json','event',parents,lambda:_event_cover(plan,task,exact,runtime,deadline))
                children=[]
                for row in data['children']:
                    cid=state['next_task_id'];state['next_task_id']+=1;children.append(cid)
                    child=dict(id=cid,parent=task['id'],event_index=task['event_index']+1,ports=row['ports'],status='pending',children=[])
                    child['gram_checks']=_inherit_gram(plan,task,child);state['tasks'].append(child)
                task.update(event=ref,children=children,status='expanded'if children else'excluded')
                state['frontier']=state['frontier'][1:]+children;commit('local_cover_committed');continue
            if task['status']=='pending':task.update(status='fiber',decisions=[]);commit('fiber_allocated')
            directory=_fiber(task)
            task['poses'],poses=stage(directory+'/poses.json','poses',parents,lambda:_poses(plan,task,exact,runtime,deadline));commit('poses_ready')
            for placement in poses['placements'][len(task['decisions']):]:
                i=placement['index'];ref,_=stage(directory+'/checks/pose-'+str(i).zfill(6)+'.json','point_decision',dict(parents,poses=task['poses'],pose_index=i),lambda p=placement:_point_decision(plan,p,runtime,deadline,cache))
                task['decisions'].append(ref);commit('pose_decided')
            def point_cover():
                rows=[_artifact(out,ref,expected,'point_decision',dict(parents,poses=task['poses'],pose_index=i))for i,ref in enumerate(task['decisions'])]
                return dict(complete=True,pose_count=len(poses['placements']),decisions=task['decisions'],prefixes=[d['prefix']for d in rows if d['status']=='retained'],excluded_pose_indices=[d['pose_index']for d in rows if d['status']=='excluded'])
            task['point_cover'],cover=stage(directory+'/point-cover.json','point_cover',dict(parents,poses=task['poses']),point_cover);commit('point_cover_ready')
            task['context'],context=stage(directory+'/context.json','tail_context',dict(parents,poses=task['poses'],point_cover=task['point_cover']),lambda:_context(plan,state,task,cover));commit('tail_context_ready')
            import native_tails as T
            _,saved=_tail_state(out,state,task,plan)
            if saved is not None:add_bank(saved['bank'])
            state['active_operation']=dict(kind='finite_tails',task_id=task['id']);commit('tails_running')
            def tail_commit(phase,value):
                task['tail_state']=_reference(out,out/directory/'tails/state.json');add_bank(value['bank']);commit('tails_'+phase)
            tails=T.run(context,out/directory/'tails',deadline,binding=binding,on_commit=tail_commit)
            task['tail_state']=_reference(out,out/directory/'tails/state.json');add_bank(tails['bank']);state['active_operation']=None
            if not T.complete(tails):state['reason']=tails.get('reason','Finite fiber remains open');commit('open');return state
            task['status']='done';state['frontier']=state['frontier'][1:];commit('fiber_complete')
        state.update(complete=True,status='complete',reason=None);commit('complete');check_state(state,out,expected);return state
    except (TimeoutError,runtime.Unresolved)as error:
        state['reason']=str(error);state['active_operation']=None;commit('open');return state
