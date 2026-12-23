"""Input-derived one-parameter covers, exact reconstruction and admissibility.

Unresolved components remain OPEN; complete results require every seed and
parameter branch settled, including exceptional denominators and infinity.
"""
import argparse,json,os,signal,sys,subprocess
from pathlib import Path
from hashlib import sha256
from time import monotonic,sleep
if __package__ in (None,''):
    sys.path.insert(0,str(Path(__file__).resolve().parents[1]));__package__='one_parameter'
from .planning import discover
from . import metric
from .compiler import compile_seed
from .codec import encode
from .eliminate import eliminate,isolate
from .geometry import initial,requirements,extend,enclosure
from .tower import Limit,Singular
from flint import ctx,arb
from reference import normalized,EQUIVALENCE,LIST_SCOPE
ROOT=Path(__file__).resolve().parent

def digest(p):return sha256(Path(p).read_bytes()).hexdigest()
def identity():
    h=sha256()
    files=list(ROOT.glob('*.py'))+list(ROOT.glob('*.c'))
    # Positive publication depends on the inherited exact geometric predicates,
    # not only on the local metric constructor. Bind all their source files.
    backend=ROOT.parent/'backend'
    files += [p for p in backend.rglob('*') if p.is_file() and p.suffix in ('.py','.c','.cpp','.hpp','.h','.in','.wl')
              and not {'__pycache__','tests','native-cache'} & set(p.relative_to(backend).parts)]
    for p in sorted(files):h.update(str(p.relative_to(ROOT.parent)).encode()+b'\0'+p.read_bytes())
    return h.hexdigest()
def read(p):return json.loads(Path(p).read_bytes())
def save(p,d):
    p=Path(p);p.parent.mkdir(parents=True,exist_ok=True);q=p.with_name(p.name+f'.{os.getpid()}.tmp')
    with q.open('w') as f:json.dump(d,f);f.write('\n');f.flush();os.fsync(f.fileno())
    q.replace(p)

def checked_result(out,source):
    """Check committed coverage metadata and hashes; never replay the search."""
    out=Path(out);r=read(out/'result.json')
    if r.get('schema')!='one-parameter-result-v1' or r.get('input_sha256')!=digest(source) or r.get('code_identity')!=identity():raise ValueError('Changed one-parameter binding')
    for n,d in r['evidence'].items():
        if Path(n).name!=n or digest(out/n)!=d:raise ValueError('Changed one-parameter evidence')
    if r['status'] not in ('empty','complete'):return None
    if r.get('global_search_complete') is not True or r.get('domain_removed') is not True:raise ValueError('Unfinished one-parameter result')
    if not {'state.json','plan.json','realizations.json'}<=r['evidence'].keys():raise ValueError('Missing one-parameter coverage evidence')
    s=read(out/'state.json')
    if any(s.get(k)!=r[k] for k in ('input_sha256','code_identity')) or s.get('plan') is None:raise ValueError('Changed state binding')
    plan=read(out/'plan.json')
    if any(plan.get(k)!=r[k] for k in ('input_sha256','code_identity')) or not plan.get('plans') or s['plan']!=plan['plans'][0]:raise ValueError('Changed construction binding')
    if s['seed_coverage']['unresolved'] or len(s['branches'])!=s['seed_coverage']['finite_seed_count'] or not all(b.get('complete') for b in s['branches']):raise ValueError('Incomplete seed cover')
    for b in s['branches']:
        if b.get('seed_excluded'):continue
        name=b['roots_file']
        if name not in r['evidence'] or Path(name).name!=name:raise ValueError('Unbound parameter cover')
        roots=read(out/name)['parameters']
        if len(b.get('rows',[]))!=len(roots) or not all(row.get('index')==i and row.get('parameter')==roots[i] and row.get('complete') for i,row in enumerate(b['rows'])):raise ValueError('Incomplete parameter cover')
        if not roots or not roots[-1].get('infinity'):raise ValueError('Missing infinite chart endpoint')
        exact_cover=None
        if any(not row.get('interval_excluded') for row in b['rows']):
            exact_name=b.get('exact_roots_file')
            if exact_name not in r['evidence'] or Path(exact_name).name!=exact_name:raise ValueError('Unbound exact root cover')
            exact_cover=read(out/exact_name)
            if not exact_cover.get('complete') or len(exact_cover.get('assigned',[]))!=len(roots):raise ValueError('Incomplete exact root association')
            if exact_cover['coverage']['complex_roots']!=exact_cover['coverage']['degree'] or exact_cover['real_root_count']!=len(exact_cover['roots']):raise ValueError('Incomplete exact algebraic root coverage')
        for row in b['rows']:
            if row.get('interval_excluded'):continue
            if row.get('exact_parameter_values')!=exact_cover['assigned'][row['index']]:raise ValueError('Changed exact parameter association')
            if not row.get('exact_parameter_values') and not row.get('no_real_parameter'):raise ValueError('Missing exact parameter reconstruction')
            if len(row.get('exact_results',[]))!=len(row.get('exact_parameter_values',[])) or not all(e.get('complete') for e in row.get('exact_results',[])):raise ValueError('Unsettled exact candidates')
    bank=read(out/'realizations.json')
    if (bank.get('equivalence')!=EQUIVALENCE or bank.get('count_is_complete') is not True
        or bank.get('vertex_order')!=s['vertex_order'] or bank.get('realizations')!=bodies(s)
        or r.get('labeled_count')!=len(bank['realizations']) or r.get('accepted_count')!=len(bank['realizations'])
        or r.get('realizations_sha256')!=digest(out/'realizations.json')):raise ValueError('Unbound exact realization listing')
    if (r['status']=='empty')!= (len(bank['realizations'])==0):raise ValueError('Wrong complete result kind')
    return r

def bodies(state):
    """Deduplicate fixed-label O(3) metrics; the batch layer restores proper orbits."""
    out=[];seen=set();labels=state['vertex_order']
    for branch in state['branches']:
        for row in branch.get('rows',[]):
            for exact in row.get('exact_results',[]):
                for body in exact.get('bodies',[]):
                    key=tuple(body['squared_distances_exact'])
                    if key in seen:continue
                    seen.add(key);v=dict(body);v['id']=len(out)+1
                    v['normalized_vertex_order']=body['vertex_order']
                    v['vertex_order']=[labels[i] for i in body['vertex_order']];out.append(v)
    return out

def exact_parameter_cover(data,rootrows,deadline=None):
    from .roots_exact import real_roots_with_coverage
    values,coverage=real_roots_with_coverage(data['polynomial'],deadline)
    assigned=[[] for _ in rootrows];records=[]
    for x in values:
        ball=enclosure(x)
        indices=[i for i,r in enumerate(rootrows) if not r.get('infinity') and ball.overlaps(arb(r['t']))]
        if not indices:raise ArithmeticError('Exact root is absent from interval parameter cover')
        for i in indices:assigned[i].append(x.text())
        records.append(dict(value=x.text(),interval=str(ball),rows=indices))
    for i,r in enumerate(rootrows):
        if r.get('infinity'):assigned[i]=[None]
    return dict(polynomial=data['polynomial'],real_root_count=len(values),roots=records,assigned=assigned,coverage=coverage,complete=True)

def _solve(source,out,seconds=12):
    start=monotonic();deadline=start+seconds;source=Path(source);out=Path(out);out.mkdir(parents=True,exist_ok=True)
    binding=dict(input_sha256=digest(source),code_identity=identity());labels,faces=normalized(read(source));ctx.prec=192
    if (out/'result.json').exists() and read(out/'result.json').get('global_search_complete'):
        existing=checked_result(out,source)
        if existing:return existing
    statepath=out/'state.json'
    if statepath.exists():
        state=read(statepath)
        if any(state.get(k)!=v for k,v in binding.items()) or state.get('vertex_order')!=labels or state.get('faces')!=faces:raise ValueError('Changed checkpoint input or implementation; use a new output directory')
    else:
        plans=discover(faces,seconds=min(.25,seconds));save(out/'plan.json',dict(plans,**binding))
        state=dict(binding,vertex_order=labels,faces=faces,plan=plans['plans'][0] if plans['plans'] else None,branches=[],seconds=0,seed_coverage=None)
    reason=None
    def interrupted(*args):raise Limit('work allowance or interruption')
    old=signal.signal(signal.SIGALRM,interrupted);signal.setitimer(signal.ITIMER_REAL,max(.001,seconds))
    try:
        if state['plan'] is None:reason='No construction discovered within structural budget'
        else:
            poses,coverage=metric.seeds(faces,state['plan']);state['seed_coverage']=coverage
            if not state['branches']:state['branches']=[dict(seed_signs=word,rows=[]) for _,word in poses]
            if [b['seed_signs'] for b in state['branches']]!=[word for _,word in poses]:raise ValueError('Changed seed branch order')
            save(statepath,state)
            for index,((seed,word),branch) in enumerate(zip(poses,state['branches'])):
                if branch.get('complete') or branch.get('terminal_open'):continue
                if monotonic()>=deadline:raise Limit('work allowance')
                prefix=f'seed-{index}'
                cp=out/(prefix+'-symbolic.json');elimpath=out/(prefix+'-elimination.json');rootpath=out/(prefix+'-roots.json')
                if not elimpath.exists():
                    def progress(*args):branch['progress']=list(args);save(statepath,state)
                    def checkpoint(d):save(cp,d)
                    try:
                        T,K,points,construction,closures=compile_seed(faces,state['plan'],seed,deadline,
                            checkpoint=read(cp) if cp.exists() else None,progress=progress,on_checkpoint=checkpoint)
                    except metric.Excluded as e:
                        branch.update(excluded=True,seed_excluded=True,complete=True,reason=str(e));save(statepath,state);continue
                    save(cp,encode(T,K,points,construction,closures,[],len(construction)-1))
                    elimination=eliminate(T,K,closures);save(elimpath,dict(elimination,construction=construction))
                data=read(elimpath)
                if data['status']!='finite-cover':branch.update(terminal_open=True,reason=data['reason']);save(statepath,state);continue
                if not rootpath.exists():save(rootpath,isolate(data))
                roots=read(rootpath)['parameters'];branch['roots_file']=rootpath.name;req=requirements(faces)
                # Cheap outward filtering of the complete interval cover first.
                for i in range(len(branch['rows']),len(roots)):
                    if monotonic()>=deadline:raise Limit('work allowance')
                    p,why=initial(faces,state['plan'],seed,data['construction'],roots[i])
                    if why:row=dict(index=i,parameter=roots[i],**why)
                    else:
                        ext=extend(p,req,deadline,checkpoint=branch.get('extension_checkpoint'),faces=faces)
                        if ext['checkpoint']:
                            branch['extension_checkpoint']=ext['checkpoint'];save(statepath,state);raise Limit('extension work allowance')
                        row=dict(index=i,parameter=roots[i],**ext);branch.pop('extension_checkpoint',None)
                    row['interval_excluded']=row['excluded'];row['complete']=row['excluded']
                    branch['rows'].append(row);save(statepath,state)
                if any(not r['complete'] for r in branch['rows']):
                    from .roots_exact import parse
                    from .exact import reconstruct
                    exactpath=out/(prefix+'-exact-roots.json')
                    if not exactpath.exists():save(exactpath,exact_parameter_cover(data,roots,deadline))
                    cover=read(exactpath);branch['exact_roots_file']=exactpath.name
                    if cover['polynomial']!=data['polynomial'] or not cover.get('complete'):raise ValueError('Changed exact parameter cover')
                    for i,row in enumerate(branch['rows']):
                        if row['complete']:continue
                        row['exact_parameter_values']=cover['assigned'][i]
                        exact_results=row.setdefault('exact_results',[])
                        for j in range(len(exact_results),len(row['exact_parameter_values'])):
                            if monotonic()>=deadline:raise Limit('exact reconstruction allowance')
                            value=row['exact_parameter_values'][j];parameter=None if value is None else parse(value)
                            def exact_checkpoint(checkpoint):
                                branch['exact_checkpoint']=dict(row=i,parameter=j,data=checkpoint);save(statepath,state)
                            pending=branch.get('exact_checkpoint')
                            if pending and (pending['row'],pending['parameter'])!=(i,j):raise ValueError('Exact checkpoint cursor differs')
                            branch['progress']=['exact',i,j];save(statepath,state)
                            result=reconstruct(faces,state['plan'],seed,data['construction'],parameter,deadline,
                                checkpoint=pending['data'] if pending else None,decode_scalar=parse,on_checkpoint=exact_checkpoint)
                            if result.get('checkpoint'):
                                exact_checkpoint(result['checkpoint']);raise Limit('exact reconstruction allowance')
                            exact_results.append(result);branch.pop('exact_checkpoint',None);save(statepath,state)
                        row['no_real_parameter']=not row['exact_parameter_values']
                        row['complete']=all(e['complete'] for e in exact_results)
                        row['excluded']=row['complete'] and not any(e.get('bodies') for e in exact_results)
                        save(statepath,state)
                branch['complete']=all(r['complete'] for r in branch['rows'])
                branch['excluded']=branch['complete'] and all(r['excluded'] for r in branch['rows'])
                branch['terminal_open']=not branch['complete'];save(statepath,state)
    except (Limit,Singular,metric.Unresolved,metric.Excluded,ArithmeticError,ImportError,TimeoutError,subprocess.SubprocessError) as e:reason=type(e).__name__+': '+str(e)
    finally:
        signal.setitimer(signal.ITIMER_REAL,0);signal.signal(signal.SIGALRM,old)
    state['seconds']+=monotonic()-start;save(statepath,state)
    complete=(state['plan'] is not None and state['seed_coverage'] is not None and not state['seed_coverage']['unresolved']
              and len(state['branches'])==state['seed_coverage']['finite_seed_count'] and all(b.get('complete') for b in state['branches']))
    found=bodies(state);save(out/'realizations.json',dict(schema='one-parameter-realizations-v1',equivalence=EQUIVALENCE,vertex_order=labels,count_is_complete=complete,realizations=found))
    evidence={p.name:digest(p) for p in out.glob('*.json') if p.name!='result.json'}
    result=dict(schema='one-parameter-result-v1',**binding,status=('complete' if found else 'empty') if complete else 'open',
        global_search_complete=complete,labeled_count=len(found) if complete else None,accepted_count=len(found) if complete else None,found_count=len(found),domain_removed=complete,
        scope=LIST_SCOPE,equivalence=EQUIVALENCE,realizations_file='realizations.json',realizations_sha256=digest(out/'realizations.json'),
        reason=reason or ('Every seed, parameter and exact geometric branch settled' if complete else 'Unresolved components; original domain retained'),
        evidence=evidence,seconds=state['seconds'],positive_listing_supported=True,
        verification='provisional computational result; no independent certificate replay')
    save(out/'result.json',result)
    if complete:checked_result(out,source)
    return result

def solve(source,out,seconds=12):
    import fcntl
    out=Path(out);out.mkdir(parents=True,exist_ok=True)
    with (out/'.one-parameter.lock').open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        return _solve(source,out,seconds)

def bounded_command(command,seconds):
    """Watch only a child session created here; never enumerate user processes.

    SIGALRM cannot bound time inside a long native operation. A parent process
    independently enforces the wall budget, then retains committed checkpoints.
    """
    child=None;received=[];start=monotonic()
    def stop(sig,_):received.append(sig)
    prior={sig:signal.signal(sig,stop) for sig in (signal.SIGINT,signal.SIGTERM)}
    reason=None
    try:
        child=subprocess.Popen(command,start_new_session=True)
        while child.poll() is None:
            if received or monotonic()-start>=seconds:
                reason='interrupted' if received else 'wall-time allowance'
                for sig,grace in ((signal.SIGTERM,.5),(signal.SIGKILL,.5)):
                    if child.poll() is not None:break
                    try:os.killpg(child.pid,sig)
                    except ProcessLookupError:pass
                    try:child.wait(timeout=grace)
                    except subprocess.TimeoutExpired:pass
                break
            sleep(min(.03,max(.001,seconds-(monotonic()-start))))
        code=child.wait()
        return dict(exit_code=code,reason=reason,signal=received[0] if received else None,seconds=monotonic()-start)
    finally:
        if child is not None and child.poll() is None:
            try:os.killpg(child.pid,signal.SIGKILL)
            except ProcessLookupError:pass
            child.wait()
        for sig,handler in prior.items():signal.signal(sig,handler)

def watchdog(source,out,seconds):
    import fcntl
    source=Path(source).resolve();out=Path(out).resolve();out.mkdir(parents=True,exist_ok=True)
    with (out/'.watchdog.lock').open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        # The worker has the same allowance; the parent enforces it even while
        # a native GCD, resultant, or isolation call does not service signals.
        command=[sys.executable,'-B',str(Path(__file__).resolve()),'--worker','--input',str(source),'--out',str(out),'--seconds',str(seconds)]
        measured=bounded_command(command,seconds)
        if not measured['reason'] and measured['exit_code'] in (0,3):return measured['exit_code']
        binding=dict(input_sha256=digest(source),code_identity=identity())
        # Do not overwrite another input's directory after an early rejection.
        statepath=out/'state.json'
        if statepath.exists() and any(read(statepath).get(k)!=v for k,v in binding.items()):
            raise ValueError('Changed checkpoint input/source; original files retained')
        if (out/'result.json').exists():
            try:
                prior=checked_result(out,source)
                if prior:return 0
            except (ValueError,KeyError,OSError):pass
        save(out/'watchdog.json',dict(binding,**measured))
        evidence={p.name:digest(p) for p in out.glob('*.json') if p.name!='result.json'}
        previous_seconds=read(statepath).get('seconds',0) if statepath.exists() else 0
        result=dict(schema='one-parameter-result-v1',**binding,status='open',global_search_complete=False,
            labeled_count=None,domain_removed=False,positive_listing_supported=True,
            reason='Watchdog: '+(measured['reason'] or ('worker exited '+str(measured['exit_code'])))+'; committed checkpoints retained',
            seconds=previous_seconds+measured['seconds'],evidence=evidence)
        save(out/'result.json',result);print(json.dumps(result),flush=True)
        return 128+measured['signal'] if measured['signal'] else 3

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--input',type=Path,required=True);p.add_argument('--out',type=Path,required=True);p.add_argument('--seconds',type=float,default=12);p.add_argument('--worker',action='store_true',help=argparse.SUPPRESS)
    a=p.parse_args()
    if not 0<a.seconds<1e9:p.error('positive finite budget required')
    if not a.worker:raise SystemExit(watchdog(a.input,a.out,a.seconds))
    r=solve(a.input,a.out,a.seconds);print(json.dumps(r),flush=True);raise SystemExit(0 if r['global_search_complete'] else 3)
