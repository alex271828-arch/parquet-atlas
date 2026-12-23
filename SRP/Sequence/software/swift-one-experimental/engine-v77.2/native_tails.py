"""Finite tails of a coordinator-checked complete exact local prefix cover.

The coordinator owns seed/plan/input/lex coverage. This helper owns only finite
tail decisions and their durable body bank; it never publishes realizations.
"""
from copy import deepcopy
import fcntl
from hashlib import sha256
import json
import math
from pathlib import Path
import sys
from time import monotonic

HERE=Path(__file__).resolve().parent
TOUCHED=('runtime','exact_extension','prefix_cover','parameter_attempt','checkpoint_store','sympy_runtime')


def selected():
    for name in TOUCHED:
        module=sys.modules.get(name)
        if module is not None and(not getattr(module,'__file__',None)or Path(module.__file__).resolve()!=HERE/(name+'.py')):
            raise ImportError('Foreign finite-tail helper '+name)
    sys.path[:]=[str(HERE)]+[p for p in sys.path if p!=str(HERE)]


selected()
import runtime
selected()
import exact_extension as X
import prefix_cover as prefix_module
import parameter_attempt as parameter_module
import checkpoint_store as C
selected()
consume_extension_chunks=parameter_module.consume_extension_chunks
body_leaf_accounting=prefix_module.body_leaf_accounting
validate_points=prefix_module.validate_points
SCHEMA='normal-native-prefix-tails-v1'


def raw(value):return(json.dumps(value,sort_keys=True,separators=(',',':'))+'\n').encode()
def digest(value):return sha256(json.dumps(value,sort_keys=True,separators=(',',':')).encode()).hexdigest()
def filehash(path):return sha256(Path(path).read_bytes()).hexdigest()
def read(path):return json.loads(Path(path).read_bytes())
def save(path,value):C._atomic_write(path,raw(value))


def context_shape(context):
    if (not isinstance(context,dict)or context.get('complete_local_prefix_cover')is not True
        or not isinstance(context.get('prefix_cover_binding'),dict)or not context['prefix_cover_binding']):
        raise ValueError('A checked complete local prefix cover binding is required')
    faces=context['faces'];known=context['known_labels'];base=context['base_face'];prefixes=context['prefixes']
    if (not isinstance(faces,list)or not faces or any(not isinstance(f,list)or len(f)<3
        or any(type(v)is not int for v in f)or len(set(f))!=len(f)for f in faces)):
        raise ValueError('Normalized simple face cycles required')
    vertices=set().union(*map(set,faces))
    if (type(base)is not int or not 0<=base<len(faces)or not isinstance(known,list)
        or any(type(v)is not int for v in known)or known!=sorted(set(known))
        or not set(faces[base])<=set(known)<=vertices or not isinstance(prefixes,list)):
        raise ValueError('Malformed base/known/prefix context')
    ids=set();hashes=set()
    for prefix in prefixes:
        if (not isinstance(prefix,dict)or type(prefix.get('id'))is not int or prefix['id']<1
            or prefix['id']in ids or prefix.get('record_sha256')in hashes
            or prefix.get('status')!='exact_local_prefix'or prefix.get('geometry_complete')is not False
            or prefix.get('realization_counts')is not None
            or prefix.get('record_sha256')!=digest({k:v for k,v in prefix.items()if k!='record_sha256'})):
            raise ValueError('Malformed or duplicated exact prefix identity')
        points=prefix['points']
        if (not isinstance(points,list)or len(points)!=len(known)
            or any(not isinstance(row,list)or len(row)!=2 or not isinstance(row[1],list)
                or len(row[1])!=3 or any(not isinstance(x,str)or not x for x in row[1])for row in points)
            or [row[0]for row in points]!=known):
            raise ValueError('Incomplete exact prefix known-coordinate map')
        ids.add(prefix['id']);hashes.add(prefix['record_sha256'])
    return True


def identity(context,binding):
    """The caller validates mathematical lineage; this joins exact artifact data."""
    selected();context_shape(context)
    sources={name+'.py':filehash(HERE/(name+'.py'))for name in TOUCHED}
    sources['native_tails.py']=filehash(__file__)
    if (not isinstance(binding,dict)or not {'input_sha256','source','runtime'}<=set(binding)
        or not isinstance(binding['source'],dict)or any(binding['source'].get(k)!=v for k,v in sources.items())):
        raise ValueError('Caller does not bind the selected finite-tail helpers')
    # Lazy geometry imports must not capture an already loaded package namesake.
    for filename in binding['source']:
        if filename.endswith('.py')and '/'not in filename:
            name=Path(filename).stem;module=sys.modules.get(name)
            if module is not None and(not getattr(module,'__file__',None)or Path(module.__file__).resolve()!=HERE/filename):
                raise ImportError('Foreign selected engine module '+name)
    current=runtime.identity();selected()
    if binding['runtime']!=current:raise ValueError('Finite tails must use the selected outer arithmetic runtime')
    return dict(schema=SCHEMA,caller=deepcopy(binding),sources=sources,
                context_sha256=sha256(raw(context)).hexdigest())


def full_result(result):
    return (isinstance(result,dict)and result.get('complete')is True and not result.get('checkpoint')
        and not result.get('terminal_open')and result.get('status')in('excluded','admissible')
        and not any(r.get('status')=='open'for r in result.get('rows',[]))and body_leaf_accounting(result))


def bodies(jobs):
    bank=[];seen=set()
    for job in jobs:
        source=job.get('result')or job.get('checkpoint')or {}
        for body in source.get('bodies',[]):
            key=tuple(body['squared_distances_exact'])
            if key not in seen:seen.add(key);bank.append(dict(body,id=len(bank)+1))
    return bank


def complete(state):
    try:
        jobs=state['jobs']
        return (state.get('complete')is True and state.get('tail_cover_complete')is True
            and len(jobs)==state['prefix_count']and state.get('realization_counts')is None
            and all(j.get('validated')is True and full_result(j.get('result'))and not j.get('checkpoint')for j in jobs)
            and state['bank']==bodies(jobs))
    except (KeyError,TypeError,ValueError,AttributeError):return False


def check_state(state,out,expected):
    """Cheap state/context/job/body accounting; no root, pose or geometry call."""
    out=Path(out)
    if state.get('schema')!=SCHEMA or state.get('binding')!=expected:raise ValueError('Changed finite-tail binding')
    path=out/'context.json'
    if filehash(path)!=expected['context_sha256']:raise ValueError('Changed exact tail context artifact')
    context=read(path);context_shape(context)
    if (state.get('context_sha256')!=expected['context_sha256']or state.get('prefix_count')!=len(context['prefixes'])
        or state.get('faces')!=context['faces']or state.get('known_labels')!=context['known_labels']
        or state.get('base_face')!=context['base_face']or state.get('realization_counts')is not None):
        raise ValueError('Changed tail context/known-label association')
    jobs=state['jobs']
    if not isinstance(jobs,list)or len(jobs)!=len(context['prefixes']):raise ValueError('Missing exact-prefix tail jobs')
    for job,prefix in zip(jobs,context['prefixes']):
        if (not isinstance(job,dict)or job.get('prefix_id')!=prefix['id']or job.get('prefix_sha256')!=prefix['record_sha256']
            or type(job.get('validated'))is not bool):raise ValueError('Changed exact-prefix tail association')
        if full_result(job.get('result'))and job.get('checkpoint'):raise ValueError('Decided tail retains a frontier')
    if state.get('bank')!=bodies(jobs):raise ValueError('Tail body bank differs from its jobs')
    if state.get('status')=='complete'or state.get('complete')or state.get('tail_cover_complete'):
        if state.get('status')!='complete'or not complete(state):raise ValueError('Incomplete native tail bank')
    return True


def run(context,out,deadline,*,binding,on_commit=None):
    """Exhaust current finite tails; publication remains exclusively the caller's."""
    if type(deadline)not in (int,float)or not math.isfinite(deadline):raise ValueError('Absolute finite deadline required')
    start=monotonic();expected=identity(context,binding);out=Path(out).resolve();out.mkdir(parents=True,exist_ok=True)
    with(out/'.lock').open('a')as lock:
        try:fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        except BlockingIOError as error:raise RuntimeError('Finite-tail output already owned')from error
        path=out/'state.json'
        if path.exists():
            state=read(path);check_state(state,out,expected)
            if state['status']=='complete':return state
        else:
            C._atomic_write(out/'context.json',raw(context))
            state=dict(schema=SCHEMA,binding=expected,context_sha256=expected['context_sha256'],status='open',complete=False,
                faces=context['faces'],base_face=context['base_face'],known_labels=context['known_labels'],
                prefix_count=len(context['prefixes']),jobs=[dict(prefix_id=p['id'],prefix_sha256=p['record_sha256'],
                    checkpoint=None,result=None,validated=False)for p in context['prefixes']],bank=[],tail_cover_complete=False,
                realization_counts=None,seconds=0,reason=None,stage='initialized')
            save(path,state)
        elapsed_committed=start
        def commit(stage):
            nonlocal elapsed_committed
            now=monotonic()
            state['seconds']+=now-elapsed_committed;elapsed_committed=now
            state['stage']=stage;state['bank']=bodies(state['jobs']);save(path,state)
            if on_commit is not None:on_commit(stage,state)
        try:
            for job,record in zip(state['jobs'],context['prefixes']):
                if full_result(job['result'])or(job['result']or {}).get('terminal_open'):continue
                if monotonic()>=deadline:raise TimeoutError('Finite-tail allowance')
                if not job['validated']:
                    points=validate_points(context['faces'],record['points'],required=runtime.pack(runtime.initial(context['faces'],context['base_face'])))
                    if sorted(points)!=context['known_labels']:raise ValueError('Changed exact known set')
                    job['validated']=True;commit('prefix_validated')
                else:points={}if job['checkpoint']else runtime.unpack(record['points'])
                def checkpoint(value):job['checkpoint']=value;commit('tail_checkpoint')
                def step(cp):
                    return X.extend(context['faces'],points,deadline,checkpoint=cp,decode_scalar=runtime.parse,
                        on_checkpoint=checkpoint,known_bodies=[(b,dict(kind='local_tail_bank',id=b['id']))for b in state['bank']])
                answer=consume_extension_chunks(step,deadline,checkpoint=job['checkpoint'],on_checkpoint=checkpoint,kind='implicit local tail')
                job['result']=answer;job['checkpoint']=answer.get('checkpoint');commit('prefix_tail_decided')
            state['tail_cover_complete']=all(full_result(j['result'])for j in state['jobs'])
            if state['tail_cover_complete']:
                state['complete']=True;state['status']='complete';state['reason']=None
                if not complete(state):raise ValueError('Tail body accounting failed')
            else:state['reason']='Some exact-prefix finite tail remains open'
        except (TimeoutError,runtime.Unresolved)as error:state['reason']=str(error)
        commit(state['status']);check_state(state,out,expected);return state
