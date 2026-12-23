"""Research adapter: complete proper-core cover, finite component extension.

The result covers every restriction of an admissible body to these component
faces. It is NOT a cover of every metric realization: proper-star/core tests
may discard intersecting placements. No closed-body admissibility is inferred.
A missed numerical proposal never removes a domain. Every retained certified
root must be excluded by a necessary component constraint or reconstructed
exactly with every finite extension branch before completion is reported.
"""
from pathlib import Path
from itertools import combinations
import argparse,hashlib,json,math,os,subprocess,sys,time
from flint import arb,ctx
from lifted_closure import Closure,runtime
from lifted_exact_seed import ExactSeedVerifier
from proper_piece_cover import run as cover_run,encode_ball,decode_ball
from closure_root_proposals import RootProposals
import proper_piece_planning,rigid_core_planning
from one_parameter.geometry import enclosure
from one_parameter import metric

KIND='proper_extension_component_cover'
SCHEMA='proper-extension-component-v1'
SCOPE='Every restriction of a proper admissible body to these component faces; not every metric placement; full-body admissibility remains required.'


def digest(value):return hashlib.sha256(json.dumps(value,sort_keys=True,separators=(',',':')).encode()).hexdigest()
def save(path,value):
    path=Path(path);path.parent.mkdir(parents=True,exist_ok=True);temp=path.with_name('.'+path.name+'.tmp')
    temp.write_text(json.dumps(value,separators=(',',':'))+'\n');temp.replace(path)
def remaining(deadline):return max(0.,deadline-time.monotonic())
def check_time(deadline):
    if time.monotonic()>=deadline:raise TimeoutError('Proper component allowance exhausted')


def account_cover_seconds(state,cover):
    """Join a durable cumulative child clock exactly once, including recovery."""
    current=cover.get('seconds',0.);previous=state.get('cover_seconds_accounted',0.)
    if any(type(v)not in(int,float)or not math.isfinite(v)or v<0 for v in(current,previous)):
        raise ValueError('Invalid cumulative proper-cover timing')
    if current+1e-9<previous:raise ValueError('Durable proper-cover clock moved backwards')
    difference=max(0.,current-previous)
    state['seconds']=state.get('seconds',0.)+difference
    state['cover_seconds_accounted']=max(current,previous)
    state['cover_complete']=cover.get('coverage_complete',False)
    return difference


def saved_progress(faces,out,*,binding,selection):
    """Read bound durable timing/progress; never infer completion or replay."""
    out=Path(out);path=out/'state.json'
    if not path.exists():return None
    state=json.loads(path.read_bytes())
    if state.get('identity')!=identity(faces,selection,binding):
        raise ValueError('Changed interrupted proper-component binding')
    result=dict(stage=state.get('stage'),seconds=state.get('seconds',0.),
        cover_seconds_accounted=state.get('cover_seconds_accounted',0.))
    cover_path=out/'cover.json'
    if cover_path.exists():
        cover=json.loads(cover_path.read_bytes());validate_cover(cover,selection,faces)
        account_cover_seconds(state,cover)
        result.update(seconds=state['seconds'],cover_seconds=cover.get('seconds',0.),
            cover_seconds_accounted=state['cover_seconds_accounted'],
            cover_complete=cover.get('coverage_complete',False),
            pending_domains=len(cover.get('frontier',[])),blocked_domains=len(cover.get('blocked_frontier',[])),
            root_neighborhoods=len(cover.get('root_neighborhoods',[])),counts=cover.get('counts',{}))
    return result


from proper_component_planning import select


def identity(faces,selection,binding):
    return dict(schema=SCHEMA,faces_sha256=digest(faces),selection_sha256=digest(selection),
        caller_binding=binding,producer_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        coverage_kind=KIND,context_free=True)


def answer(state):
    bank=state['bank']
    return dict(kind=KIND,coverage_kind=KIND,scope=SCOPE,context_free=True,
        complete=state.get('complete',False),admissible_body=False,bank=bank,
        placements=[[[v,q]for v,q in zip(b['vertex_order'],b['coordinates_exact'])]for b in bank],
        vertex_order=state['vertices'],equivalence='Fixed labels modulo all Euclidean isometries; assembly must retain reflected relative placements.',
        seconds=state.get('seconds',0.),reason=state.get('reason'),
        progress=dict(stage=state['stage'],root_index=state.get('root_index',0),
            root_count=state.get('root_count',0),pending_extension=len(state.get('extension_stack',[]))),
        postprocessing_complete=state.get('postprocessing_complete',False),
        coverage_complete=state.get('cover_complete',False),
        root_accounting=state.get('root_accounting',[]))



def validate_complete(state):
    """Lean completion accounting; no solver or certificate replay."""
    return (state.get('schema')==SCHEMA and state.get('identity',{}).get('coverage_kind')==KIND
        and state.get('complete')is True and state.get('cover_complete')is True
        and state.get('postprocessing_complete')is True and not state.get('extension_stack')
        and state.get('root_index')==state.get('root_count')==len(state.get('root_accounting',[]))
        and all(r.get('status')in('excluded_extension','reconstructed')for r in state.get('root_accounting',[]))
        and all(b.get('kind')=='proper_extension_component_candidate'and b.get('admissible_body')is False for b in state.get('bank',[])))


def validate_selection(faces,selection):
    core=selection['core']
    if core['input_face_sha256']!=digest(faces)or core['core_faces']!=[faces[i]for i in core['core_face_ids']]:
        raise ValueError('Core selection belongs to another component input')
    if core['finite_extension'].get('complete')is not True or selection.get('component_cover_kind')!=KIND:
        raise ValueError('Unsupported finite reconstruction or component scope')
    if selection['recipe']['base_face']!=selection['base_face']:
        raise ValueError('Construction gauge changed')



def validate_cover(cover,selection,extension_faces):
    """Bind the completed producer receipt without replaying its search."""
    if not isinstance(cover,dict):raise ValueError('Missing core cover receipt')
    ident=cover.get('identity',{})
    if ident.get('constraint_scope')!='component_extension' or ident.get('extension_faces')!=extension_faces:
        raise ValueError('Core cover has a different component-extension scope or original face list')
    if ident.get('faces')!=selection['core']['core_faces'] or digest(ident.get('selected_plan'))!=digest(selection['recipe']):
        raise ValueError('Core cover belongs to a different input or construction gauge')
    if ident.get('schema')!='proper-piece-sign-cover-v1':raise ValueError('Unknown proper-core cover producer')
    project=Path(__file__).resolve().parents[3]
    for name,expected in ident.get('sources',{}).items():
        path=(project/name).resolve()
        if not path.is_relative_to(project)or hashlib.sha256(path.read_bytes()).hexdigest()!=expected:
            raise ValueError('Changed proper-core cover source binding')
    if not ident.get('sources'):raise ValueError('Unbound proper-core producer sources')


def omitted_constraints(faces,selection):
    known=set(selection['core']['core_vertices']);rows=[];seen=set()
    for fi in selection['core']['omitted_face_ids']:
        f=faces[fi]
        for i,j in combinations(range(len(f)),2):
            pair=tuple(sorted((f[i],f[j])))
            if not set(pair)<=known:continue
            distance=metric.chord(len(f),j-i);key=(pair,distance.text())
            if key in seen:continue
            seen.add(key);rows.append((pair,distance,fi))
    return rows


def necessary_exclusion(points,requirements):
    for (a,b),distance,fi in requirements:
        value=sum(((x-y)*(x-y)for x,y in zip(points[a],points[b])),arb(0))
        if not (value-enclosure(distance)).contains(0):
            return dict(reason='An omitted original face chord excludes this root neighbourhood',pair=[a,b],face=fi)
    return None


def metric_body(faces,points,deadline):
    check_time(deadline);vertices=sorted({v for f in faces for v in f})
    if set(points)!=set(vertices):raise ValueError('Finite component extension did not cover its vertices')
    runtime._check(faces,points);distances=[]
    for a,b in combinations(vertices,2):
        check_time(deadline);d=metric.norm(metric.sub(points[a],points[b]))
        if d==0:raise runtime.Excluded('Coincident component vertices')
        distances.append(d.text())
    return dict(kind='proper_extension_component_candidate',admissible_body=False,
        vertex_order=vertices,coordinates_exact=[[x.text()for x in points[v]]for v in vertices],
        squared_distances_exact=distances)


def recovery_worker(request_path,result_path):
    """Bounded by the parent process; qqbar verification never blocks it."""
    from lifted_root_recovery import recover_exact_root
    request=json.loads(Path(request_path).read_text());started=time.monotonic()
    try:
        with ctx.workprec(320):
            model=Closure(request['faces'],request['base_face'])
            box=[decode_ball(v)for v in request['box']]
            result=recover_exact_root(model,[float(v.mid())for v in box])
            if result['status']=='EXACT_ROOT':
                if not all(b.contains(enclosure(v))for b,v in zip(box,result['exact_values'])):
                    result=dict(status='OPEN',reason='Recovered root is not inside the requested certified neighbourhood')
                else:
                    result=dict(status='EXACT_ROOT',points=runtime.pack(result['points']),
                        degrees=result['degrees'],original_equations=result['original_equations'],
                        reduced_equations=result['reduced_equations'])
            else:result={k:v for k,v in result.items()if k not in('box','refined_box','exact_values','points')}
    except Exception as error:
        result=dict(status='OPEN',reason=type(error).__name__+': '+str(error))
    result.update(request_sha256=digest(request),seconds=time.monotonic()-started)
    save(result_path,result)


def recover_isolated(out,index,faces,base,root,binding,deadline,maximum=15.):
    folder=Path(out)/'recovery'/('root-'+str(index));folder.mkdir(parents=True,exist_ok=True)
    request=dict(schema='proper-component-root-recovery-v1',faces=faces,base_face=base,
        box=root['box'],binding=binding)
    reqpath=folder/'request.json';respath=folder/'result.json'
    if reqpath.exists()and json.loads(reqpath.read_text())!=request:
        raise ValueError('Root recovery request changed')
    save(reqpath,request)
    if respath.exists():
        result=json.loads(respath.read_text())
        if result.get('request_sha256')!=digest(request):raise ValueError('Root recovery output binding changed')
        if result.get('status')=='EXACT_ROOT':return result
    allowance=min(maximum,remaining(deadline))
    if allowance<=0:return dict(status='OPEN',reason='No time remains for exact root recovery')
    try:
        process=subprocess.run([sys.executable,__file__,'--recover',str(reqpath),str(respath)],
            stdout=subprocess.DEVNULL,stderr=subprocess.PIPE,text=True,timeout=allowance)
    except subprocess.TimeoutExpired:
        return dict(status='OPEN',reason='Bounded exact root recovery timed out',retryable=True)
    if process.returncode or not respath.exists():
        return dict(status='OPEN',reason='Exact recovery child failed: '+process.stderr[-500:],retryable=True)
    result=json.loads(respath.read_text())
    if result.get('request_sha256')!=digest(request):raise ValueError('Root recovery output binding changed')
    return result


def postprocess_roots(faces,out,deadline,*,binding,selection,root_neighborhoods,
                      cover_complete=False,cover_receipt=None,recovery_seconds=15.):
    """Process every root; provisional input cannot produce complete=True.

    Normal callers use run(), which obtains and binds its own COVERED receipt.
    This helper also permits a provisional test bank by leaving cover_complete
    false. No direct call can turn numerical proposals into completion evidence.
    """
    faces=[list(f)for f in faces];out=Path(out);out.mkdir(parents=True,exist_ok=True)
    validate_selection(faces,selection)
    key=identity(faces,selection,binding);path=out/'state.json';started=time.monotonic()
    roots_hash=digest(root_neighborhoods)
    if cover_complete:
        validate_cover(cover_receipt,selection,faces)
        if not cover_receipt or cover_receipt.get('coverage_complete')is not True or cover_receipt.get('status')!='COVERED' or cover_receipt.get('frontier')or cover_receipt.get('blocked_frontier'):
            raise ValueError('Missing complete domain-cover receipt')
        if cover_receipt['identity']['faces']!=selection['core']['core_faces']or cover_receipt['root_neighborhoods']!=root_neighborhoods:
            raise ValueError('Root bank does not belong to the completed core cover')
    if path.exists():
        state=json.loads(path.read_text())
        if state['identity']!=key:raise ValueError('Changed proper-component identity')
    else:state=dict(schema=SCHEMA,identity=key,vertices=sorted({v for f in faces for v in f}),stage='postprocess',bank=[],seconds=0.,complete=False)
    if cover_complete:account_cover_seconds(state,cover_receipt)
    if 'roots_sha256'in state and state['roots_sha256']!=roots_hash:raise ValueError('Completed-cover root bank changed during postprocessing')
    state.update(roots_sha256=roots_hash,root_count=len(root_neighborhoods),cover_complete=cover_complete,
        cover_receipt_sha256=digest(cover_receipt)if cover_receipt is not None else None)
    state.setdefault('root_index',0);state.setdefault('root_accounting',[]);state.setdefault('extension_stack',[])
    state.setdefault('root_leaves',0);state.setdefault('root_excluded_leaves',0)
    def commit():
        nonlocal started
        now=time.monotonic();state['seconds']=state.get('seconds',0.)+now-started;started=now
        save(path,state);save(out/'result.json',answer(state))
    def finish_root(record):
        state['root_accounting'].append(dict(index=state['root_index'],**record));state['root_index']+=1
        state['extension_stack']=[];state['root_recovered']=False;state['root_leaves']=state['root_excluded_leaves']=0;state['reason']=None;commit()
    core=selection['core'];steps=core['finite_extension']['steps']
    if not root_neighborhoods:
        state.update(postprocessing_complete=True,complete=bool(cover_complete),stage='complete'if cover_complete else'provisional_postprocess_complete',reason=None)
        if state.get('complete')and not validate_complete(state):raise ValueError('Empty proper-component accounting failed')
        commit();return answer(state)
    with ctx.workprec(192):
        original=Closure(core['core_faces'],selection['base_face']);requirements=omitted_constraints(faces,selection)
        if cover_complete and cover_receipt['identity'].get('closure_variables')!=[list(v)for v in original.variables]:
            raise ValueError('Certified root coordinates have a different variable map')
        try:
            while state['root_index']<len(root_neighborhoods):
                check_time(deadline);index=state['root_index'];root=root_neighborhoods[index]
                if root.get('metric_existence_unique')is not True:raise ValueError('A root neighbourhood lacks its trusted producer certification')
                if not state.get('root_recovered'):
                    box=[decode_ball(v)for v in root['box']]
                    excluded=necessary_exclusion(original.points(box),requirements)
                    if excluded is not None:finish_root(dict(status='excluded_extension',**excluded));continue
                    state.update(stage='root_recovery',reason=None);commit()
                    result=recover_isolated(out,index,core['core_faces'],selection['base_face'],root,key,deadline,recovery_seconds)
                    if result['status']!='EXACT_ROOT':
                        state['reason']=result.get('reason','Root recovery remains OPEN');commit();return answer(state)
                    state.update(root_recovered=True,extension_stack=[dict(stage=0,points=result['points'])],stage='finite_extension');commit()
                while state['extension_stack']:
                    check_time(deadline);task=state['extension_stack'][-1];points=runtime.unpack(task['points']);stage=task['stage']
                    try:
                        if stage<len(steps):
                            children=runtime.children(faces,points,steps[stage]);state['extension_stack'].pop()
                            state['extension_stack'].extend(dict(stage=stage+1,points=runtime.pack(p))for p in children)
                            if not children:state['root_excluded_leaves']+=1
                        else:
                            body=metric_body(faces,points,deadline)
                            if not any(b['squared_distances_exact']==body['squared_distances_exact']for b in state['bank']):
                                state['bank'].append(dict(body,id=len(state['bank'])+1))
                            state['extension_stack'].pop();state['root_leaves']+=1
                    except runtime.Excluded:
                        state['extension_stack'].pop();state['root_excluded_leaves']+=1
                    except runtime.Unresolved as error:
                        state['reason']='Finite reconstruction branch remains OPEN: '+str(error);commit();return answer(state)
                    commit()
                finish_root(dict(status='reconstructed',metric_leaves=state['root_leaves'],excluded_leaves=state['root_excluded_leaves']))
            state.update(postprocessing_complete=True,complete=bool(cover_complete),
                stage='complete'if cover_complete else'provisional_postprocess_complete',reason=None)
        except TimeoutError as error:state['reason']=str(error)
    if state.get('complete')and not validate_complete(state):raise ValueError('Proper-component completion accounting failed')
    commit();return answer(state)


def run(faces,out,deadline,*,binding,base_face=None,precision=128,scout_seconds=3.,recovery_seconds=15.,piece_workers=1):
    """Normal producer API; never reads external exact seeds or case identifiers."""
    if type(piece_workers)is not int or piece_workers<1:raise ValueError('piece_workers must be a positive integer')
    faces=[list(f)for f in faces];out=Path(out);out.mkdir(parents=True,exist_ok=True)
    path=out/'state.json';selection_path=out/'selection.json'
    if selection_path.exists():selection=json.loads(selection_path.read_text())
    else:
        check_time(deadline);selection=select(faces,base_face=base_face)
        if selection is None:
            return dict(kind=KIND,scope=SCOPE,complete=False,bank=[],placements=[],reason='No supported proper-core construction')
        save(selection_path,selection)
    validate_selection(faces,selection)
    if base_face is not None and base_face!=selection['base_face']:raise ValueError('Requested base differs from persisted selection')
    key=identity(faces,selection,binding)
    if path.exists():
        state=json.loads(path.read_text())
        if state['identity']!=key:raise ValueError('Changed proper-component input/source binding')
        if state.get('complete'):
            if not validate_complete(state):raise ValueError('Completed proper-component accounting changed')
            result=answer(state)
            save(out/'result.json',result)
            return result
    else:
        state=dict(schema=SCHEMA,identity=key,vertices=sorted({v for f in faces for v in f}),stage='scout',bank=[],seconds=0.,cover_seconds_accounted=0.,complete=False,scout_rounds=0,proposals=[]);save(path,state)
    cover_path=out/'cover.json'
    cover=json.loads(cover_path.read_text())if cover_path.exists()else None
    if cover is not None:
        validate_cover(cover,selection,faces)
        account_cover_seconds(state,cover)
        save(path,state)
    if not cover or not cover.get('coverage_complete'):
        check_time(deadline);start=time.monotonic()
        # Fresh bounded proposals on each continuation, as in v75.2. They add
        # certified root neighborhoods without restarting the retained domain.
        with ctx.workprec(precision):
            planning=proper_piece_planning.plan(selection['core']['core_faces'],base_face=selection['base_face'])
            stars=[(row['center'],row['rays'])for row in planning['stars']]
            try:
                model=Closure(selection['core']['core_faces'],selection['base_face'],stars)
                scout=RootProposals(model).scout(seconds=min(scout_seconds,remaining(deadline)),starts=1024,seed=state.get('scout_rounds',0))
            except (StopIteration,ValueError,NotImplementedError) as error:
                scout=dict(proposals=[])
                state['scout_unavailable']=type(error).__name__+': '+str(error)
            # Approximate dedup only limits repeated HINTS. It never removes a
            # domain, candidate realization, or certified metric root.
            for proposal in scout['proposals']:
                if not any(sum((a-b)**2 for a,b in zip(proposal,old))<1e-12 for old in state['proposals']):state['proposals'].append(proposal)
        state['scout_rounds']=state.get('scout_rounds',0)+1
        state['seconds']+=time.monotonic()-start;state['stage']='cover';save(path,state)
        cover=cover_run(selection['core']['core_faces'],cover_path,seconds=remaining(deadline),
            base_face=selection['base_face'],precision=precision,resume=cover_path.exists(),root_proposals=state['proposals'],
            extension_faces=faces,workers=piece_workers)
        account_cover_seconds(state,cover)
        save(path,state)
        if not cover['coverage_complete']:
            state['reason']='Proper-core parameter/sign domain remains OPEN';save(path,state);result=answer(state);save(out/'result.json',result);return result
    return postprocess_roots(faces,out,deadline,binding=binding,selection=selection,
        root_neighborhoods=cover['root_neighborhoods'],cover_complete=True,
        cover_receipt=cover,recovery_seconds=recovery_seconds)


def main():
    p=argparse.ArgumentParser();p.add_argument('--recover',nargs=2,metavar=('REQUEST','RESULT'));args=p.parse_args()
    if args.recover:recovery_worker(*args.recover)
    else:p.error('Use the run() producer API; this entry point owns only isolated recovery workers')

if __name__=='__main__':main()
