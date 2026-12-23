"""Owned durable direct-basis/FGLM stages for saved exact local systems.

The caller selects the reviewed native runtime and owns the case watchdog.
This module never detaches its child, rebuilds coefficients, or replays ideals.
"""
from copy import deepcopy
import fcntl
from hashlib import sha256
import json
import math
import os
from pathlib import Path
import subprocess
from time import monotonic
import checkpoint_store as C
import native_polynomials as P

SCHEMA='normal-native-algebra-v1'
FLAGS=('-q','-t','--no-rc','--no-stdlib','--random=1','--cpus=1','--threads=1','--flint-threads=1')


def raw(value):return (json.dumps(value,sort_keys=True,separators=(',',':'))+'\n').encode()
def digest(value):return sha256(raw(value)).hexdigest()
def filehash(path):return sha256(Path(path).read_bytes()).hexdigest()
def read(path):return json.loads(Path(path).read_bytes())
def save(path,value):C._atomic_write(path,raw(value))
def reference(out,path):return dict(path=str(Path(path).relative_to(out)),sha256=filehash(path))


def artifact(out,record):
    if not isinstance(record,dict)or set(record)!={'path','sha256'}:raise ValueError('Invalid native artifact reference')
    name=record['path'];path=Path(name)
    if not isinstance(name,str)or path.is_absolute()or '..'in path.parts:raise ValueError('Native artifact must be contained')
    target=(Path(out)/path).resolve()
    if not target.is_relative_to(Path(out).resolve())or filehash(target)!=record['sha256']:
        raise ValueError('Changed native artifact '+name)
    return target


def backend_identity(backend):
    """The selected coordinator supplies the complete pinned dependency list."""
    if not isinstance(backend,dict)or set(backend)!={'executable','files'}:raise ValueError('Native backend descriptor required')
    executable=backend['executable'];files=backend['files']
    if not isinstance(executable,str)or not Path(executable).is_absolute()or not isinstance(files,dict)or executable not in files:
        raise ValueError('Pinned absolute native executable required')
    for name,pin in files.items():
        if not isinstance(name,str)or not Path(name).is_absolute()or filehash(name)!=pin:
            raise ValueError('Changed native runtime '+str(name))
    if not os.access(executable,os.X_OK):raise ValueError('Native executable is not executable')
    return deepcopy(backend)


def identity(reconstruction,original,binding,backend):
    here=Path(__file__).resolve().parent
    sources={}
    for module in (P,C):
        path=Path(module.__file__).resolve()
        if path.parent!=here:raise ImportError('Foreign native stage helper '+str(path))
        sources[path.name]=filehash(path)
    sources[Path(__file__).name]=filehash(__file__)
    if (not isinstance(binding,dict)or not {'input_sha256','source','runtime'}<=set(binding)
        or not isinstance(binding['source'],dict)or not isinstance(binding['runtime'],dict)
        or any(binding['source'].get(k)!=v for k,v in sources.items())):
        raise ValueError('Caller does not bind selected native stage sources')
    rpath,opath=Path(reconstruction).resolve(),Path(original).resolve()
    rb,ob=rpath.read_bytes(),opath.read_bytes();r,o=json.loads(rb),json.loads(ob)
    if r.get('original_system_sha256')!=sha256(ob).hexdigest():raise ValueError('Original coefficient bytes differ from reconstruction')
    # Embedded original_system_path is provenance only. Never follow it.
    return dict(schema=SCHEMA,caller=deepcopy(binding),sources=sources,backend=backend_identity(backend),
        inputs=dict(reconstruction=dict(path=str(rpath),sha256=sha256(rb).hexdigest()),
                    original=dict(path=str(opath),sha256=sha256(ob).hexdigest()))),r,o,rb,ob


def _receipt(out,stage,record):
    value=read(artifact(out,record))
    if value.get('request_sha256')!=stage['request']['sha256']:raise ValueError('Native result/request association changed')
    if type(value.get('seconds'))not in (int,float)or not math.isfinite(value['seconds'])or value['seconds']<0:
        raise ValueError('Invalid native elapsed time')
    artifact(out,value['log'])
    if value.get('complete')is True:
        if (value.get('exit_code')!=0 or value.get('timeout')or value.get('error')
            or value.get('source_runtime_input_unchanged')is not True):raise ValueError('Invalid native completion receipt')
        artifact(out,value['basis'])
        dimension,quotient=value['dimension'],value['quotient_dimension']
        if (type(dimension)is not int or type(quotient)is not int or
            not -1<=dimension<=stage['variable_count']or quotient<-1 or
            (dimension==-1 and quotient!=0)or(dimension==0 and quotient<=0)or(dimension>0 and quotient!=-1)):
            raise ValueError('Invalid native dimension receipt')
        if stage['kind']=='lex'and(dimension!=0 or quotient!=stage['expected_quotient_dimension']):
            raise ValueError('FGLM finite quotient changed')
    return value


def check_state(state,out,expected):
    """Cheap trusted-producer accounting only; no program/root/basis replay."""
    if state.get('schema')!=SCHEMA or state.get('binding')!=expected:raise ValueError('Changed native input/source/runtime')
    for key in ('reconstruction','original'):artifact(out,state['inputs'][key])
    if state['inputs']['reconstruction']['sha256']!=expected['inputs']['reconstruction']['sha256']or state['inputs']['original']['sha256']!=expected['inputs']['original']['sha256']:
        raise ValueError('Native input copy association changed')
    if set(state['stages'])-{'direct','lex'}:raise ValueError('Unknown native stage')
    for name,stage in state['stages'].items():
        request=read(artifact(out,stage['request']));artifact(out,stage['program'])
        if (stage['kind']!=name or request['kind']!=name or request['binding_sha256']!=digest(expected)
            or request['program']!=stage['program']or request['variable_count']!=stage['variable_count']
            or request['flags']!=list(FLAGS)):
            raise ValueError('Native request association changed')
        for index,attempt in enumerate(stage['attempts'],1):
            if attempt['directory']!=name+'/attempt-'+str(index).zfill(6):raise ValueError('Changed native attempt order')
            if attempt.get('receipt'):_receipt(out,stage,attempt['receipt'])
        if stage.get('complete')is True:
            result=_receipt(out,stage,stage['result'])
            if result.get('complete')is not True or not any(a.get('receipt')==stage['result']for a in stage['attempts']):
                raise ValueError('Missing native completion')
    if 'lex'in state['stages']:
        direct=state['stages'].get('direct',{})
        if direct.get('complete')is not True:raise ValueError('Lex stage lacks completed source basis')
        d=_receipt(out,direct,direct['result']);request=read(artifact(out,state['stages']['lex']['request']))
        if d['dimension']!=0 or request['source_basis']!=d['basis']or request['expected_quotient_dimension']!=d['quotient_dimension']:
            raise ValueError('Lex source ideal association changed')
    if state.get('status')in ('empty','lex_ready'):
        key='direct'if state['status']=='empty'else'lex';stage=state['stages'].get(key,{})
        if stage.get('complete')is not True:raise ValueError('Missing completed native stage')
        result=_receipt(out,stage,stage['result'])
        if result['dimension']!=(-1 if key=='direct'else 0)or state.get('basis')!=result['basis']:
            raise ValueError('Native final basis association changed')
    return True


def positive_basis(state,out,expected):
    """Return a checked positive DIRECT-basis descriptor, or None if ineligible.

    The caller owns the output and supplies its current selected-engine binding.
    This checks trusted producer bytes/joins, never executes or replays an ideal.
    Malformed bindings/artifacts raise; None is NOT an emptiness conclusion.
    The coordinator must additionally forbid existing lex/root/tail consumers
    before enlargement. A descriptor must be reobtained at each later use.
    """
    fresh,r,o,_,_=identity(expected['inputs']['reconstruction']['path'],
        expected['inputs']['original']['path'],expected['caller'],expected['backend'])
    if fresh!=expected:raise ValueError('Changed positive-basis source/input/runtime')
    check_state(state,out,expected)
    out=Path(out).resolve();statepath=out/'state.json';statebytes=statepath.read_bytes()
    if json.loads(statebytes)!=state:raise ValueError('Positive basis is not the committed native state')
    if set(state['stages'])!={'direct'}or state.get('status')!='open':return None
    stage=state['stages']['direct']
    if stage.get('complete')is not True:return None
    result=_receipt(out,stage,stage['result'])
    dimension=result.get('dimension')
    if type(dimension)is not int or dimension<=0:return None
    if (state.get('complete')is not False or state.get('realization_counts')is not None
        or state.get('basis')!=result['basis']or type(state.get('dimension'))is not int
        or state['dimension']!=dimension or type(state.get('quotient_dimension'))is not int
        or state['quotient_dimension']!=-1 or result['quotient_dimension']!=-1):
        raise ValueError('Positive native summary differs from completed receipt')
    last=stage['attempts'][-1]
    if (last.get('status')!='complete'or last.get('receipt')!=stage['result']
        or last.get('seconds')!=result['seconds']):
        raise ValueError('Positive basis is not the final completed attempt')
    request=read(artifact(out,stage['request']));renderer=request['renderer']
    names=['x'+str(i)for i in range(len(r['variables']))];degree=r['field']['degree']
    if (type(degree)is not int or degree<1 or o['field']!=r['field']
        or o['variables']!=r['original_variables']or stage['variable_count']!=len(names)
        or request.get('source_basis')is not None or request.get('expected_quotient_dimension')is not None
        or stage.get('expected_quotient_dimension')is not None
        or renderer.get('schema')!='retained-exact-native-render-v1'
        or renderer.get('algorithm')!='direct slimgb'or renderer.get('order')!='dp'
        or renderer.get('reduced_basis')is not True or renderer.get('native_variables')!=names
        or renderer.get('parent_variables')!=r['native_variables']
        or renderer.get('original_active_variables')!=r['variables']
        or renderer.get('field_degree')!=degree
        or renderer.get('coefficient_parameter')!=('theta'if degree>1 else None)
        or renderer.get('embedding_variable')!=(r['selected_real_embedding']['variable']if degree>1 else None)):
        raise ValueError('Positive basis field or ordered-variable association changed')
    return dict(schema='normal-positive-native-basis-v1',
        state=dict(path='state.json',sha256=sha256(statebytes).hexdigest()),
        binding_sha256=digest(expected),basis=deepcopy(result['basis']),
        request=deepcopy(stage['request']),program=deepcopy(stage['program']),result=deepcopy(stage['result']),
        reconstruction=deepcopy(state['inputs']['reconstruction']),original=deepcopy(state['inputs']['original']),
        dimension=dimension,quotient_dimension=-1,native_variables=names,
        parent_variables=deepcopy(r['native_variables']),original_active_variables=deepcopy(r['variables']),
        field=deepcopy(r['field']),selected_real_embedding=deepcopy(r['selected_real_embedding']))


def _execute(executable,program,logpath,deadline):
    """A native child stays in the worker group; clean up our handle on exits."""
    env={k:v for k,v in os.environ.items()if not k.startswith('DYLD_')and k not in ('LD_LIBRARY_PATH','LD_PRELOAD')}
    child=None;timedout=False;code=None;start=monotonic()
    with Path(logpath).open('wb')as log:
        try:
            if monotonic()>=deadline:raise TimeoutError('Native stage deadline before launch')
            child=subprocess.Popen([executable,*FLAGS,str(program)],cwd=program.parent,env=env,
                stdin=subprocess.DEVNULL,stdout=log,stderr=subprocess.STDOUT,start_new_session=False)
            try:code=child.wait(timeout=max(0,deadline-monotonic()))
            except subprocess.TimeoutExpired:timedout=True;child.kill();code=child.wait()
        finally:
            if child is not None and child.poll()is None:child.kill()
            if child is not None:child.wait()
            log.flush();os.fsync(log.fileno())
    return dict(exit_code=code,timeout=timedout,seconds=monotonic()-start)


def run(reconstruction,original,out,deadline,*,binding,backend,on_commit=None):
    """Saved-artifact paths in; lex_ready/empty/open state out, never body counts.

    At most one native attempt per stage in this invocation. A later explicit
    invocation resumes completed stages and may retry only a pending stage.
    The caller owns the case lock; this helper owns only out/.lock.
    """
    if not isinstance(deadline,(int,float))or not math.isfinite(deadline):raise ValueError('Absolute finite deadline required')
    expected,r,o,rb,ob=identity(reconstruction,original,binding,backend)
    out=Path(out).resolve();out.mkdir(parents=True,exist_ok=True);statepath=out/'state.json'
    with(out/'.lock').open('a')as lock:
        try:fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        except BlockingIOError as error:raise RuntimeError('Native stage output already owned')from error
        if statepath.exists():state=read(statepath);check_state(state,out,expected)
        else:
            C._atomic_write(out/'reconstruction.json',rb);C._atomic_write(out/'original.json',ob)
            state=dict(schema=SCHEMA,binding=expected,status='open',stages={},
                inputs={k:reference(out,out/(k+'.json'))for k in ('reconstruction','original')},
                stage='prepare',reason=None,basis=None,dimension=None,quotient_dimension=None,
                realization_counts=None,complete=False)
            save(statepath,state)
        if state['status']in ('empty','lex_ready'):return state
        def commit(phase):
            state['stage']=phase
            attempts=[a for s in state['stages'].values()for a in s['attempts']]
            state['native_seconds']=sum(a['seconds']for a in attempts if a.get('seconds')is not None)
            state['interrupted_unmeasured_attempts']=sum(a['status']=='interrupted_uncommitted'for a in attempts)
            save(statepath,state)
            if on_commit is not None:on_commit(phase,state)
        def prepare(kind,text,info,source=None):
            folder=out/kind;folder.mkdir(exist_ok=True);C._atomic_write(folder/'system.sing',text.encode())
            request=dict(kind=kind,binding_sha256=digest(expected),program=reference(out,folder/'system.sing'),
                variable_count=len(r['variables']),renderer=info,flags=list(FLAGS),
                source_basis=source['basis']if source else None,
                expected_quotient_dimension=source['quotient_dimension']if source else None)
            save(folder/'request.json',request)
            state['stages'][kind]=dict(kind=kind,request=reference(out,folder/'request.json'),program=request['program'],
                variable_count=request['variable_count'],expected_quotient_dimension=request['expected_quotient_dimension'],
                attempts=[],complete=False)
            commit(kind+'_prepared')
        for kind in ('direct','lex'):
            if kind=='lex':
                d=state['stages']['direct'];source=_receipt(out,d,d['result'])
                state['dimension']=source['dimension'];state['quotient_dimension']=source['quotient_dimension']
                if source['dimension']!=0:
                    state['status']='empty'if source['dimension']==-1 else'open';state['basis']=source['basis']
                    state['reason']=None if source['dimension']==-1 else'Positive-dimensional local ideal remains open'
                    commit(state['status']);return state
            if monotonic()>=deadline:state['reason']='Native stage allowance';commit('open');return state
            if kind not in state['stages']:
                if kind=='direct':text,info=P.render(r,o);prepare(kind,text,info)
                else:
                    text=P.render_fglm(r,o,artifact(out,source['basis']).read_text())
                    info=read(artifact(out,state['stages']['direct']['request']))['renderer']
                    prepare(kind,text,dict(info,algorithm='FGLM',order='lp'),source)
            stage=state['stages'][kind]
            if stage['complete']:continue
            # Recover a fully committed result after an interrupted outer pointer.
            if stage['attempts']and not stage['attempts'][-1].get('receipt'):
                old=stage['attempts'][-1];resultpath=out/old['directory']/'result.json'
                if resultpath.exists():old['receipt']=reference(out,resultpath)
                else:old['status']='interrupted_uncommitted';old['seconds']=None
            if stage['attempts']and stage['attempts'][-1].get('receipt'):
                saved=_receipt(out,stage,stage['attempts'][-1]['receipt'])
                stage['attempts'][-1].update(status='complete'if saved['complete']else'open',seconds=saved['seconds'])
                if saved['complete']:
                    stage.update(complete=True,result=stage['attempts'][-1]['receipt']);commit(kind+'_recovered');continue
            if monotonic()>=deadline:state['reason']='Native stage allowance';commit('open');return state
            folder=out/kind/('attempt-'+str(len(stage['attempts'])+1).zfill(6))
            attempt=dict(directory=str(folder.relative_to(out)),status='running',receipt=None,seconds=None)
            stage['attempts'].append(attempt);commit(kind+'_running')
            folder.mkdir()
            try:answer=_execute(expected['backend']['executable'],artifact(out,stage['program']),folder/'native.log',deadline)
            except (TimeoutError,OSError,subprocess.SubprocessError)as error:
                answer=dict(exit_code=None,timeout=isinstance(error,TimeoutError),seconds=0,error=str(error))
                if not(folder/'native.log').exists():C._atomic_write(folder/'native.log',b'')
            answer.update(complete=False,error=answer.get('error'),request_sha256=stage['request']['sha256'],
                log=reference(out,folder/'native.log'),basis=None,dimension=None,quotient_dimension=None)
            try:unchanged=identity(reconstruction,original,binding,backend)[0]==expected
            except (ValueError,OSError,ImportError)as error:unchanged=False;answer['error']=str(error)
            answer['source_runtime_input_unchanged']=unchanged
            if answer['exit_code']==0 and not answer['timeout']and unchanged:
                try:
                    parsed=P.parse_output((folder/'native.log').read_text(),stage['variable_count'],kind)
                    P.basis_syntax(parsed['basis'],['x'+str(i)for i in range(stage['variable_count'])],r['field']['degree']>1)
                    if kind=='lex'and(parsed['dimension']!=0 or parsed['quotient_dimension']!=source['quotient_dimension']):
                        raise ValueError('FGLM changed the finite quotient dimension')
                    C._atomic_write(folder/'basis.txt',parsed.pop('basis').encode());answer.update(parsed)
                    answer.update(complete=True,basis=reference(out,folder/'basis.txt'))
                except ValueError as error:answer['error']=str(error)
            save(folder/'result.json',answer);attempt.update(receipt=reference(out,folder/'result.json'),
                status='complete'if answer['complete']else'open',seconds=answer['seconds'])
            if answer['complete']:stage.update(complete=True,result=attempt['receipt']);commit(kind+'_complete')
            else:
                state['reason']=answer['error']or('Native stage timed out'if answer['timeout']else'Native stage failed')
                commit('open');return state
        stage=state['stages']['lex'];answer=_receipt(out,stage,stage['result'])
        state.update(status='lex_ready',reason=None,basis=answer['basis'],dimension=0,quotient_dimension=answer['quotient_dimension'])
        commit('lex_ready');check_state(state,out,expected);return state
