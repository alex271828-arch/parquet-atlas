"""Durable exhaustive finite-fold driver. Unsupported routes remain open."""
import argparse
import fcntl
import hashlib
import json
import math
import os
from pathlib import Path
import signal
import subprocess
import sys
import time

ROOT = Path(__file__).resolve().parent
DEFAULT_CATALOGUE = ROOT.parent/'pde-realizations-v1.0/candidates-all'


def save(path, value):
    if path.name=='checkpoint.json':
        from checkpoint_store import write_state
        return write_state(path,value)
    temp = path.with_name('.'+path.name+'.tmp')
    with temp.open('w') as stream:
        json.dump(value, stream, indent=2)
        stream.write('\n')
        stream.flush()
        os.fsync(stream.fileno())
    os.replace(temp, path)


def source_identity():
    return {p.name: hashlib.sha256(p.read_bytes()).hexdigest()
            for p in sorted(ROOT.iterdir()) if p.is_file() and p.suffix in ('.py','.c','.h')
            and not p.name.startswith('test_')}


def expected_binding(input_sha256,runtime_identity,*,interval_full_cover=False):
    binding=dict(input_sha256=input_sha256,source=source_identity(),runtime=runtime_identity)
    if interval_full_cover:binding['interval_full_cover']=True
    return binding


def load_input(args):
    if args.case.startswith('PDE') and args.case[3:].isdigit():
        number = int(args.case[3:])
        manifest = json.loads((args.catalogue/'manifest.json').read_bytes())
        if not 1 <= number <= len(manifest['entries']):
            raise ValueError('PDE index outside catalogue')
        entry = manifest['entries'][number-1]
        if entry['alias'] != args.case:
            raise ValueError('Catalogue alias mismatch')
        raw = (args.catalogue/entry['input']).read_bytes()
        if hashlib.sha256(raw).hexdigest() != entry['input_sha256']:
            raise ValueError('Catalogue input hash mismatch')
    else:
        raw = Path(args.case).read_bytes()
    return json.loads(raw), hashlib.sha256(raw).hexdigest()


def execution_mode(args):
    return ('independent_pieces' if args.independent_pieces else
            'interval_full_cover' if args.interval_full_cover else
            'finite_ports' if args.finite_ports else ('native_prefix' if args.native_prefix else 'auto'))


def remaining_allowance(deadline, maximum=None):
    """Never give a later stage a fresh budget after the shared deadline."""
    remaining=deadline-time.monotonic()
    if remaining<=0:raise TimeoutError('Shared wall allowance exhausted before next operation')
    return remaining if maximum is None else min(maximum,remaining)


def worker(args):
    import runtime
    import structural
    import interval_pruning
    import geometry_pruning
    # Component covers bind the loaded local modules. Import the same prism
    # helpers on resume even though the saved plan skips recognition.
    import prismatic
    request = json.loads((args.out/'request.json').read_bytes())
    requested_mode=execution_mode(args)
    if request.get('execution_mode','auto')!=requested_mode:raise ValueError('Output uses a different route selection')
    deadline = args.deadline
    checkpoint = args.out/'checkpoint.json'
    binding = expected_binding(request['input_sha256'],runtime.identity(),
                               interval_full_cover=args.interval_full_cover)
    if checkpoint.exists():
        from checkpoint_store import read_state
        state = read_state(checkpoint)
        if state['binding'] != binding:
            raise ValueError('Checkpoint belongs to different input or source; use a fresh output directory')
        if state.get('execution_mode','auto')!=requested_mode:raise ValueError('Checkpoint route selection changed')
        if state['status'] == 'complete':
            # Reuse stays read-only for the checkpoint and its audit history.
            save(args.out/'result.json',result(clean_completed_state(state,args.out,binding)))
            return 0
        if state.get('publication_pending') is not None:
            # Coverage and its bank are already committed. Do not re-enter a
            # completed producer merely because orbit publication was stopped.
            complete=publish_if_time(state,args,deadline)
            if complete:state=clean_completed_state(state,args.out,binding)
            save(checkpoint,state);save(args.out/'result.json',result(state))
            return 0 if complete else 2
    else:
        if time.monotonic()>=deadline:return allowance_result(args)
        labels, faces = runtime.normalize(request['input'])
        if time.monotonic()>=deadline:return allowance_result(args)
        patch = None
        ring_plan, poses = prismatic.cover(faces) if requested_mode == 'auto' else (None, None)
        if requested_mode == 'auto' and ring_plan is None:
            import two_rung_patch
            mapping = two_rung_patch.find_embedding(faces)
            if mapping is not None:
                started = time.monotonic()
                try:
                    patch = two_rung_patch.certificate(faces, mapping, binding, deadline)
                except TimeoutError:
                    return allowance_result(args)
            if time.monotonic() >= deadline:
                return allowance_result(args)
        plan = (dict(kind='two_rung_patch', complete=True) if patch is not None
                else ring_plan or structural.plan(faces))
        state = dict(schema='pde-finite-engine-v1', binding=binding, labels=labels, faces=faces,
                     execution_mode=requested_mode,
                     plan=plan, status='running', stack=[], nodes=0, excluded=0,
                     bank=[], open=[], elapsed_seconds=0.0, interval_attempts=0,
                     interval_seconds=0.0, interval_exclusions=[], geometry_attempts=0,
                     geometry_seconds=0.0, geometry_exclusions=[])
        save(args.out/'plan.json', plan)
        state['route']=('independent_pieces' if args.independent_pieces else
                        'one_parameter' if args.interval_full_cover else
                        'finite_port_planning' if args.finite_ports else
                        'native_prefix' if args.native_prefix else
                        'finite' if plan['complete'] else 'finite_port_planning')
        if patch is not None:
            proof_path = args.out / two_rung_patch.ARTIFACT
            save(proof_path, patch)
            state.update(route='two_rung_patch', nodes=patch['intervals_tested'],
                         excluded=patch['excluded_intervals'], elapsed_seconds=time.monotonic()-started,
                         two_rung_state_sha256=hashlib.sha256(proof_path.read_bytes()).hexdigest())
        elif state['route']=='finite':
            if time.monotonic()>=deadline:return allowance_result(args)
            if ring_plan is not None:
                state['placement_ledger']=[]
                state['stack']=[dict(stage=0, points=runtime.pack(poses[i]), word=[i])
                                for i in reversed(range(len(poses)))]
            else:
                state['stack']=[dict(stage=0, points=runtime.pack(runtime.initial(faces,plan['base_face'])), word=[])]
        save(checkpoint,state)
    if time.monotonic()>=deadline:return allowance_result(args,state)
    if state['route']=='two_rung_patch':
        complete = publish_if_time(state, args, deadline)
        if complete:
            state = clean_completed_state(state, args.out, binding)
        save(checkpoint, state)
        save(args.out/'result.json', result(state))
        return 0 if complete else 2
    if state['route']=='independent_pieces':
        return independent_piece_worker(state,args,deadline,binding)
    if state['route']=='finite_port_planning':
        import finite_ports
        started=time.monotonic()
        try:
            selected=state.get('finite_port_selection')
            if selected is None:
                selected=finite_ports.discover(state['faces'],deadline)
                state['finite_port_selection']=selected
        except (TimeoutError,runtime.Unresolved) as error:
            state['finite_port_planning_seconds']=state.get('finite_port_planning_seconds',0)+time.monotonic()-started
            state['status']='open';state['last_unresolved']=str(error)
            save(checkpoint,state);save(args.out/'result.json',result(state))
            return 2
        state['finite_port_planning_seconds']=state.get('finite_port_planning_seconds',0)+time.monotonic()-started
        if selected['supported']:
            state['route']='finite_ports'
        elif args.finite_ports:
            state['status']='open'
            state['last_unresolved']=selected.get('reason') or 'No complete zero-seed port cover'
            save(checkpoint,state);save(args.out/'result.json',result(state))
            return 2
        else:
            state['route']='one_parameter'
        save(checkpoint,state)
    if time.monotonic()>=deadline:return allowance_result(args,state)
    if state['route']=='finite_ports':
        return finite_port_worker(state,args,deadline,binding)
    if state['route']=='native_prefix':
        return native_worker(state,args,deadline,binding)
    if state['route']=='one_parameter':
        import parameter_engine
        # The enclosing checkpoint already binds the input and every selected
        # source. Retain completed positive AND negative planning decisions.
        offers=([state['native_offer_selection']] if 'native_offer_selection' in state else [])
        def native_offer(reason):
            if not offers:
                import native_prefix
                native_prefix.selected(binding)
                import native_planning
                if time.monotonic()>=deadline:return None
                selected=native_planning.select(state['faces'])
                state['native_offer_selection']=selected
                save(checkpoint,state)
                offers.append(selected)
            return offers[0] if offers[0]['supported'] else None
        answer=parameter_engine.run(state['faces'],args.out/'parameter',deadline,binding=binding,
            native_offer=None if args.interval_full_cover else native_offer)
        state['parameter']={key:value for key,value in answer.items() if key!='bank'}
        if answer.get('planning_only')is True:
            if answer['complete']or answer['bank']or (args.out/'parameter/state.json').exists():
                raise ValueError('Pending cost planning cannot own a parameter search or bodies')
            state.pop('parameter_state_sha256',None)
        else:
            state['parameter_state_sha256']=hashlib.sha256((args.out/'parameter/state.json').read_bytes()).hexdigest()
        state['bank']=answer['bank']
        state['elapsed_seconds']=answer['seconds']
        if answer.get('native_fallback'):
            # Keep every prior accepted metric and its producer checkpoint.
            # The parameter tree stays immutable while the native route is active.
            prior,prior_artifacts=prior_parameter_bodies(args.out/'parameter',state['bank'])
            state['prior_parameter']=dict(reason=answer['native_fallback'],
                state_sha256=state['parameter_state_sha256'],seconds=answer['seconds'],bank=prior,artifacts=prior_artifacts)
            state['native_selection']=answer['native_selection']
            state['route']='native_prefix';state['status']='open';state['bank']=prior
            save(checkpoint,state)
            return native_worker(state,args,deadline,binding)
        if answer['complete']:
            publish_if_time(state,args,deadline)
        else:
            state['status']='open'
            state['last_unresolved']=answer['reason']
        if state['status']=='complete':
            state=clean_completed_state(state,args.out,binding)
        save(checkpoint,state)
        save(args.out/'result.json',result(state))
        return 0 if state['status']=='complete' else 2
    elapsed_committed=time.monotonic()
    def commit_finite():
        nonlocal elapsed_committed
        now=time.monotonic()
        state['elapsed_seconds']+=now-elapsed_committed;elapsed_committed=now
        save(checkpoint,state)
    point_cache={}
    faces=state['faces']
    import metric_reuse
    ring_cover='placement_ledger' in state
    distance_cache=({}, {}) if ring_cover else None
    metric_records=[metric_reuse.admissible_record(faces,body,dict(kind='finite_bank',id=body['id']))
                    for body in state['bank']]
    while state['stack'] and time.monotonic()<deadline:
        task=state['stack'][-1]
        key=tuple(task['word'])
        points=point_cache.pop(key,None)
        stage=task['stage']
        replacements=[]
        try:
            remaining_allowance(deadline)
            if points is None:points=runtime.unpack(task['points'])
            remaining_allowance(deadline)
            if stage == len(state['plan']['steps']):
                reused=None if ring_cover else metric_reuse.lookup(faces,points,metric_records,deadline)
                if ring_cover:
                    import geometry_witness
                    verdict,info=geometry_witness.classify_pose(faces,points,deadline,distance_cache=distance_cache)
                elif reused is not None:
                    verdict,info='admissible',reused['body']
                    state.setdefault('metric_reuses',[]).append(dict(word=task['word'],**reused['proof']))
                else:
                    exclusion=geometry_pruning.exclude_transverse_crossing(
                        faces,points,seconds=remaining_allowance(deadline,.2))
                    state['geometry_attempts']+=1
                    state['geometry_seconds']+=exclusion['seconds']
                    if exclusion['excluded']:
                        state['geometry_exclusions'].append(dict(word=task['word'],**exclusion))
                        verdict,info='excluded',exclusion
                    else:
                        commit_finite()
                        remaining_allowance(deadline)
                        verdict, info=runtime.classify(faces,points,deadline)
                if verdict=='open':
                    # Keep the exact pending pose so a larger allowance retries it.
                    state['last_unresolved']=info
                    break
                if verdict=='admissible':
                    if not any(b['squared_distances_exact']==info['squared_distances_exact'] for b in state['bank']):
                        state['bank'].append(dict(info,id=len(state['bank'])+1))
                        body=state['bank'][-1]
                        metric_records.append(metric_reuse.admissible_record(faces,body,dict(kind='finite_bank',id=body['id'])))
                elif verdict=='excluded':
                    state['excluded']+=1
                else:
                    raise ValueError('Unknown geometry verdict')
                if ring_cover:
                    row=dict(placement=task['word'][0],verdict=verdict)
                    if verdict=='admissible':
                        row['body']=next(b['id'] for b in state['bank']
                                         if b['squared_distances_exact']==info['squared_distances_exact'])
                    else:
                        row['reason']=info.get('reason','geometric exclusion')
                    state['placement_ledger'].append(row)
            else:
                step=state['plan']['steps'][stage]
                pruning=interval_pruning.exclude_tail(faces,points,state['plan']['steps'],
                    start=stage,max_nodes=128,seconds=remaining_allowance(deadline,.2))
                state['interval_attempts']+=1
                state['interval_seconds']+=pruning['seconds']
                if pruning['excluded']:
                    state['interval_exclusions'].append(dict(stage=stage,word=task['word'],**pruning))
                    state['excluded']+=1
                else:
                    # Retain measured interval work even if exact arithmetic
                    # on this same pending node is interrupted by the watchdog.
                    commit_finite()
                    remaining_allowance(deadline)
                    children=runtime.children(faces,points,step)
                    replacements=[dict(stage=stage+1,points=runtime.pack(p),word=task['word']+[i])
                                  for i,p in reversed(list(enumerate(children)))]
                    for i,p in enumerate(children):
                        point_cache[tuple(task['word']+[i])]=p
                    if not children:
                        state['excluded']+=1
        except runtime.Excluded:
            if ring_cover: raise
            state['excluded']+=1
        except (runtime.Unresolved,TimeoutError) as exc:
            state['last_unresolved']=dict(reason=str(exc),stage=stage)
            break
        # The pending task stays committed until all its children are ready.
        state['stack'].pop()
        state['stack'].extend(replacements)
        state['nodes']+=1
        commit_finite()
    commit_finite()
    if not state['stack'] and not state['open']:
        publish_if_time(state,args,deadline)
    else:
        state['status']='open'
    if state['status']=='complete':
        state=clean_completed_state(state,args.out,binding)
    save(checkpoint,state)
    save(args.out/'result.json',result(state))
    return 0 if state['status']=='complete' else 2


def prior_parameter_bodies(out,current):
    """Retain accepted outputs from saved attempts without geometry replay."""
    records=list(current);out=Path(out);artifacts=[]
    for path in [out/'state.json',*sorted((out/'attempts').glob('*.json'))]:
        if not path.exists():continue
        raw=path.read_bytes();attempt=json.loads(raw)
        artifacts.append(dict(path=str(path.relative_to(out)),sha256=hashlib.sha256(raw).hexdigest()))
        for branch in attempt.get('branches',[]):
            for row in branch.get('rows',[]):
                for result in row.get('exact_results',[]):
                    records.extend(result.get('bodies',[]))
                    records.extend((result.get('checkpoint')or{}).get('bodies',[]))
    bank=[];seen=set()
    for body in records:
        key=tuple(body['squared_distances_exact'])
        if key not in seen:seen.add(key);bank.append(dict(body,id=len(bank)+1))
    return bank,artifacts


def independent_piece_worker(state,args,deadline,binding):
    import rigid_piece_planning
    import rigid_piece_engine
    selected=state.get('independent_piece_selection')
    if selected is None:
        prepared=rigid_piece_planning.load_prepared(state['faces'],args.out/'planning.json',binding=binding)
        selected=(prepared['selection']if prepared is not None
                  else rigid_piece_planning.discover(state['faces'],deadline))
        if selected is None:
            state['status']='open';state['last_unresolved']='No supported independent-piece decomposition'
            save(args.out/'checkpoint.json',state);save(args.out/'result.json',result(state));return 2
        state['independent_piece_selection']=selected
        save(args.out/'checkpoint.json',state)
    answer=rigid_piece_engine.run(state['faces'],args.out/'pieces',deadline,binding=binding,
                                  selection=selected,piece_workers=args.piece_workers)
    state['independent_pieces']={k:v for k,v in answer.items()if k!='bank'}
    state['independent_pieces_state_sha256']=hashlib.sha256((args.out/'pieces/state.json').read_bytes()).hexdigest()
    state['bank']=answer['bank'];state['elapsed_seconds']=answer['seconds']
    if answer['complete']:
        if publish_if_time(state,args,deadline):state=clean_completed_state(state,args.out,binding)
    else:
        state['status']='open';state['last_unresolved']=answer.get('reason')or'Independent-piece cover remains OPEN'
    save(args.out/'checkpoint.json',state);save(args.out/'result.json',result(state))
    return 0 if state['status']=='complete'else 2


def native_worker(state,args,deadline,binding):
    import native_prefix
    import runtime
    from contracts import prior_parameter_bound
    if not prior_parameter_bound(state,args.out):raise ValueError('Changed retained parameter producer')
    answer=native_prefix.run(state['faces'],args.out/'native',deadline,binding=binding,
        seed_plan=state.get('native_selection',{}).get('plan'))
    state['native']={k:v for k,v in answer.items()if k!='bank'}
    state['native_state_sha256']=hashlib.sha256((args.out/'native/state.json').read_bytes()).hexdigest()
    prior=state.get('prior_parameter',{});prior_bank=prior.get('bank',[])
    state['elapsed_seconds']=prior.get('seconds',0)+answer['seconds']
    bank=list(answer['bank']);seen={tuple(b['squared_distances_exact'])for b in bank}
    missing=[b for b in prior_bank if tuple(b['squared_distances_exact'])not in seen]
    complete=answer['complete'] and not missing
    for body in missing:bank.append(dict(body,id=len(bank)+1))
    state['bank']=bank
    if complete:
        complete=publish_if_time(state,args,deadline)
        if complete:state=clean_completed_state(state,args.out,binding)
    else:
        state['status']='open'
        state['last_unresolved']=('Completed native bank omitted a previously accepted metric'if answer['complete']and missing
                                  else answer.get('reason')or'Native local-prefix route remains open')
    save(args.out/'checkpoint.json',state);save(args.out/'result.json',result(state))
    return 0 if complete else 2


def finite_port_worker(state,args,deadline,binding):
    import finite_ports
    try:
        answer=finite_ports.run(state['faces'],args.out/'ports',deadline,binding=binding,
                                prepared=state.get('finite_port_selection'))
    except TimeoutError:
        # Discovery and coordinator allocation share D; expiry between them
        # may occur before the nested state exists. Retain the outer selection.
        return allowance_result(args,state)
    state['finite_ports']={k:v for k,v in answer.items() if k!='bank'}
    state['finite_ports_state_sha256']=hashlib.sha256((args.out/'ports/state.json').read_bytes()).hexdigest()
    state['bank']=answer['bank']
    state['elapsed_seconds']=state.get('finite_port_planning_seconds',0)+answer['seconds']
    complete=answer['complete']
    if complete:
        complete=publish_if_time(state,args,deadline)
        if complete:state=clean_completed_state(state,args.out,binding)
    else:
        state['status']='open'
        state['last_unresolved']=answer.get('reason') or 'Finite port cover remains open'
    save(args.out/'checkpoint.json',state);save(args.out/'result.json',result(state))
    return 0 if complete else 2


def allowance_result(args,state=None):
    """Report an exhausted invocation without inventing or replacing a frontier."""
    report=(result(state) if state is not None else
            dict(complete=False,status='open',realization_count=None,labeled_metric_count=None,public=None))
    report.update(complete=False,status='open',realization_count=None,labeled_metric_count=None,public=None,
                  last_unresolved='Shared wall allowance exhausted before next stage')
    save(args.out/'result.json',report)
    return 2


def publication_identity(state,out):
    """Bind a trusted completed producer and its bank; no geometry is replayed.

    This receipt is created only at the completed-coverage call sites. The
    ordinary full completion contract still runs after orbit publication.
    """
    if state['stack'] or state['open']:raise ValueError('Publication has a pending outer frontier')
    route=state['route'];sources={}
    if route=='finite':
        import prismatic
        if state['plan'].get('complete') is not True or state['nodes']<=0 or not prismatic.accounted(state):
            raise ValueError('Publication lacks a completed finite cover')
    elif route=='two_rung_patch':
        import two_rung_patch
        if state['bank'] or not two_rung_patch.complete(state, out, state['binding']):
            raise ValueError('Two-rung proof did not establish absence')
        sources[two_rung_patch.ARTIFACT]=state['two_rung_state_sha256']
    else:
        fields={'one_parameter':('parameter','parameter_state_sha256','parameter/state.json'),
                'independent_pieces':('independent_pieces','independent_pieces_state_sha256','pieces/state.json'),
                'native_prefix':('native','native_state_sha256','native/state.json'),
                'finite_ports':('finite_ports','finite_ports_state_sha256','ports/state.json')}
        if route not in fields:raise ValueError('Unsupported publication producer')
        field,hash_field,relative=fields[route]
        if state.get(field,{}).get('complete') is not True:
            raise ValueError('Publication producer is not complete')
        sources[relative]=state[hash_field]
        if route=='one_parameter' and state[field].get('coverage_kind')=='recursive_islands':
            sources['parameter/islands/state.json']=state[field]['island_state_sha256']
        if route=='native_prefix':
            from contracts import prior_parameter_bound
            if not prior_parameter_bound(state,out):raise ValueError('Changed retained parameter producer')
    for relative,digest in sources.items():
        if hashlib.sha256((Path(out)/relative).read_bytes()).hexdigest()!=digest:
            raise ValueError('Changed completed publication producer: '+relative)
    keys=('binding','faces','labels','route','plan','nodes','stack','open','bank','placement_ledger',
          'parameter','parameter_state_sha256','native','native_state_sha256','two_rung_state_sha256',
          'finite_ports','finite_ports_state_sha256','prior_parameter',
          'independent_pieces','independent_pieces_state_sha256','independent_piece_selection')
    # Normalize integer JSON object keys before sorting so live and restored
    # coordinate/proof dictionaries have the same canonical digest.
    material=json.loads(json.dumps({key:state[key] for key in keys if key in state}))
    digest=hashlib.sha256(json.dumps(material,sort_keys=True,separators=(',',':'),
                                   allow_nan=False).encode()).hexdigest()
    return dict(schema='pde-publication-pending-v1',coverage_state_sha256=digest,
                producer_files=sources)


def publish_if_time(state,args,deadline):
    """Commit completed geometry and resume only its pending publication."""
    identity=publication_identity(state,args.out)
    previous=state.get('publication_pending')
    if previous is not None and previous!=identity:
        raise ValueError('Changed pending publication coverage or bank')
    state['publication_pending']=identity;state['status']='open';state.pop('public',None)
    state['last_unresolved']='Geometry complete; public equivalence publication pending allowance'
    save(args.out/'checkpoint.json',state)
    path=args.out/'publication.json'
    if path.exists():
        receipt=json.loads(path.read_bytes())
        if (receipt.get('schema')!='pde-publication-receipt-v1' or receipt.get('binding')!=identity):
            raise ValueError('Changed public-equivalence receipt binding')
        public=receipt['public']
    else:
        if time.monotonic()>=deadline:return False
        import runtime
        public=runtime.publish(state['faces'],state['bank'])
        # Do not lose completed orbit work if final consistency checks or
        # result formatting are interrupted after the publisher returns.
        save(path,dict(schema='pde-publication-receipt-v1',binding=identity,public=public))
    state['public']=public;state['status']='complete';state.pop('publication_pending',None)
    return True


def clean_completed_state(state,out,expected_binding):
    """Clear obsolete display state only after complete coverage is validated.

    Return a shallow copy: reused checkpoints, nested proofs, logs and migration
    provenance remain untouched. Open or inconsistent states are never cleaned.
    """
    from contracts import committed_complete
    if not committed_complete(state,out,expected_binding):
        raise ValueError('Complete checkpoint lacks consistent coverage evidence')
    cleaned=dict(state)
    cleaned.pop('last_unresolved',None)
    return cleaned


def result(state):
    complete=state['status']=='complete'
    return dict(schema='pde-realization-result-v1',complete=complete,
                status='complete' if complete else 'open',route=state.get('route'),
                coverage_kind=('native_local_prefix'if state.get('route')=='native_prefix'else state.get('parameter',{}).get('coverage_kind',state.get('route'))),
                parameter_progress=(state.get('independent_pieces',{}).get('progress')if state.get('route')=='independent_pieces'else
                                    state.get('native',{}).get('stage')if state.get('route')=='native_prefix'else state.get('parameter',{}).get('progress')),
                native_progress=({k:state.get('native',{}).get(k)for k in ('stage','prefix_count','completed_prefixes','unresolved_prefixes','stage_seconds','interrupted_operations')}
                                 if state.get('route')=='native_prefix'else None),
                finite_port_progress=(state.get('finite_ports',{}).get('stage') if state.get('route')=='finite_ports' else None),
                publication_pending=state.get('publication_pending') is not None,
                realization_count=state.get('public',{}).get('count') if complete else None,
                labeled_metric_count=len(state['bank']) if complete else None,
                public=state.get('public') if complete else None,vertex_labels=state['labels'],
                labeled_realizations=state['bank'],nodes=state['nodes'],excluded_branches=state['excluded'],
                finite_cover=state['plan'].get('kind'),placement_ledger=state.get('placement_ledger'),
                pending_nodes=len(state['stack']),open=state['open'],
                last_unresolved=state.get('last_unresolved'),
                elapsed_seconds=state['elapsed_seconds'],
                finite_metric_reuse_count=len(state.get('metric_reuses',[])),
                interval_attempts=state['interval_attempts'],
                interval_seconds=state['interval_seconds'],
                interval_excluded_branches=len(state['interval_exclusions']),
                geometry_attempts=state['geometry_attempts'],
                geometry_seconds=state['geometry_seconds'],
                geometry_excluded_branches=len(state['geometry_exclusions']),
                evidence='Provisional trusted-algorithm output; no independent certificate replay',
                binding=state['binding'])


def listed_owned_group(child,deadline=None):
    """A denied killpg probe alone cannot distinguish a live from absent group.

    Accept absence only after reaping the owned leader AND obtaining a valid
    process-group listing. Listing failure/timeout remains conservative.
    """
    if child.poll() is None:return True
    try:
        remaining=1 if deadline is None else min(1,deadline-time.monotonic())
        if remaining<=0:return True
        listing=subprocess.run(['/bin/ps','-axo','pgid='],capture_output=True,
                               text=True,timeout=remaining,check=True)
        groups=[int(line.strip())for line in listing.stdout.splitlines()if line.strip()]
        if not groups:return True
    except (OSError,ValueError,subprocess.SubprocessError):return True
    return child.pid in groups


def group_exists(child,deadline=None):
    """The worker's new session also owns its inherited native descendants."""
    child.poll()
    try:os.killpg(child.pid,0)
    except ProcessLookupError:return False
    except PermissionError:return listed_owned_group(child,deadline)
    return True


def wait_owned_absence(child, deadline):
    """A denied signal can race with natural exit. Wait only within cleanup.

    Success still requires a reaped leader and a valid listing with no group;
    a live leader, listing failure, or surviving descendant remains failure.
    """
    while True:
        if not listed_owned_group(child,deadline):
            return True
        remaining = deadline - time.monotonic()
        if remaining <= 0:
            return False
        time.sleep(min(.01, remaining))


def stop_owned(child,hard_deadline=None):
    """Retain bounded TERM/KILL cleanup even after the group leader exits."""
    info=dict(term_sent=False,kill_sent=False,cleanup_confirmed=True)
    if child is None:return info
    cleanup_limit=time.monotonic()+2
    hard_deadline=cleanup_limit if hard_deadline is None else min(hard_deadline,cleanup_limit)
    if not group_exists(child,hard_deadline):return info
    try:
        os.killpg(child.pid,signal.SIGTERM);info['term_sent']=True
    except ProcessLookupError:
        pass
    except PermissionError:
        if wait_owned_absence(child,hard_deadline):
            return info
        raise
    # Reserve part of the existing cleanup share for KILL and reaping. An
    # uninterruptible child must produce an explicit failure, never an
    # unbounded wait after the wall allowance has already expired.
    term_deadline=max(time.monotonic(),hard_deadline-.1)
    while group_exists(child,hard_deadline) and time.monotonic()<term_deadline:
        child.poll()
        time.sleep(min(.01,max(0,term_deadline-time.monotonic())))
    if group_exists(child,hard_deadline):
        try:
            os.killpg(child.pid,signal.SIGKILL);info['kill_sent']=True
        except ProcessLookupError:pass
        except PermissionError:
            if not wait_owned_absence(child,hard_deadline):raise
    try:child.wait(timeout=max(0,hard_deadline-time.monotonic()))
    except subprocess.TimeoutExpired:
        info.update(cleanup_confirmed=False,cleanup_error='Owned worker did not exit within cleanup allowance',
                    worker_group=child.pid)
        return info
    while group_exists(child,hard_deadline) and time.monotonic()<hard_deadline:
        time.sleep(min(.01,max(0,hard_deadline-time.monotonic())))
    if group_exists(child,hard_deadline):
        info.update(cleanup_confirmed=False,cleanup_error='Owned descendants remain after cleanup allowance',
                    worker_group=child.pid)
    return info


def run_owned(cmd,log,deadline):
    """One D; receipt share to D+1, then group cleanup within D+2.

    No mathematical callee receives either grace boundary. Cancellation gets
    immediate cleanup. Nonpreemptible calls may finish inside this bounded share.
    """
    child=None;interrupted_signal=None;finalizing=False
    previous={s:signal.getsignal(s) for s in (signal.SIGINT,signal.SIGTERM)}
    def interrupted(signum,frame):
        nonlocal interrupted_signal
        interrupted_signal=signum
        # Record a signal during Popen until its owned handle is assigned.
        if child is not None and not finalizing:raise KeyboardInterrupt
    info=dict(deadline_policy='shared-D-receipt1-total-cleanup2',
              term_sent=False,kill_sent=False,interrupted_signal=None)
    code=2;reason=None
    try:
        for sig in previous:signal.signal(sig,interrupted)
        if interrupted_signal is not None:raise KeyboardInterrupt
        child=subprocess.Popen(cmd,stdout=log,stderr=subprocess.STDOUT,start_new_session=True)
        if interrupted_signal is not None:raise KeyboardInterrupt
        code=child.wait(timeout=max(0,deadline+1-time.monotonic()))
    except subprocess.TimeoutExpired:
        reason='wall allowance exhausted';code=2
    except KeyboardInterrupt:
        reason='interrupted';code=130
    finally:
        finalizing=True
        try:
            info['wait_ended_after_deadline']=time.monotonic()>=deadline
            cleanup_start=time.monotonic()
            try:
                info.update(stop_owned(child,deadline+2))
                if info.get('cleanup_confirmed') is False:
                    code=1;reason='owned worker cleanup incomplete; inspect process group'
            except PermissionError as error:
                # Keep an explicit failure receipt; never infer an empty body
                # or successful cleanup when a live group cannot be stopped.
                info['cleanup_confirmed']=False
                info['cleanup_error']=str(error)
                code=1;reason='owned worker cleanup denied; inspect process group'
                info['worker_group']=child.pid if child is not None else None
            info['cleanup_seconds']=time.monotonic()-cleanup_start
            info['interrupted_signal']=interrupted_signal
        finally:
            for sig,handler in previous.items():signal.signal(sig,handler)
    if interrupted_signal is not None:code=130;reason='interrupted'
    return code,reason,info


def saved_parameter_progress(report,state,out,input_sha256,*,interval_full_cover=False):
    """Expose committed nested progress after worker interruption, not counts."""
    if state.get('route')=='independent_pieces':
        try:
            import runtime
            import rigid_piece_engine
            expected=expected_binding(input_sha256,runtime.identity(),interval_full_cover=interval_full_cover)
            if state.get('binding')!=expected:raise ValueError('Changed interrupted independent-piece binding')
            selected=state.get('independent_piece_selection')
            if selected is None:return
            path=Path(out)/'pieces/state.json'
            saved=rigid_piece_engine.saved_progress(state['faces'],path.parent,binding=expected,selection=selected)
            if saved is None:return
            report['coverage_kind']='independent_rigid_pieces'
            report['parameter_progress']=saved['progress']
            report['independent_piece_progress']=saved
            report['elapsed_seconds']=max(report.get('elapsed_seconds',0.),saved['seconds'])
            report['saved_independent_pieces_state_sha256']=hashlib.sha256(path.read_bytes()).hexdigest()
        except (OSError,KeyError,TypeError,ValueError,AttributeError,ImportError) as error:
            report['saved_progress_error']=type(error).__name__+': '+str(error)
        return
    if state.get('route')=='finite_ports':
        try:
            import runtime
            import finite_ports
            expected=expected_binding(input_sha256,runtime.identity(),interval_full_cover=interval_full_cover)
            if state.get('binding')!=expected:raise ValueError('Changed interrupted finite-port binding')
            path=Path(out)/'ports/state.json'
            if not path.exists():return
            saved=finite_ports.read_state(path)
            finite_ports.check_state(saved,path.parent,finite_ports.identity(state['faces'],expected))
            report['coverage_kind']='finite_ports';report['finite_port_progress']=saved['stage']
            report['saved_finite_ports_state_sha256']=hashlib.sha256(path.read_bytes()).hexdigest()
        except (OSError,KeyError,TypeError,ValueError,AttributeError,ImportError) as error:
            report['saved_progress_error']=type(error).__name__+': '+str(error)
        return
    if state.get('route')=='native_prefix':
        try:
            import runtime
            import native_prefix
            expected=expected_binding(input_sha256,runtime.identity(),interval_full_cover=interval_full_cover)
            if state.get('binding')!=expected:raise ValueError('Changed interrupted native binding')
            path=Path(out)/'native/state.json'
            if not path.exists():return
            saved=json.loads(path.read_bytes())
            native_prefix.check_state(saved,path.parent,native_prefix.identity(state['faces'],expected))
            report['coverage_kind']='native_local_prefix';report['parameter_progress']=saved['stage']
            report['native_progress']={k:saved.get(k)for k in ('stage','prefix_count','completed_prefixes','unresolved_prefixes','stage_seconds','active_operation','interrupted_operations')}
            report['saved_native_state_sha256']=hashlib.sha256(path.read_bytes()).hexdigest()
        except (OSError,KeyError,TypeError,ValueError,AttributeError,ImportError)as error:
            report['saved_progress_error']=type(error).__name__+': '+str(error)
        return
    if state.get('route')!='one_parameter':
        return
    path=Path(out)/'parameter/islands/state.json'
    if not path.exists():
        return
    try:
        import runtime
        import island_contracts
        expected=expected_binding(input_sha256,runtime.identity(),interval_full_cover=interval_full_cover)
        if state.get('binding')!=expected:
            raise ValueError('Saved nested progress belongs to a different implementation')
        islands=json.loads(path.read_bytes())
        identity=island_contracts.binding(state['faces'],Path(out)/'parameter/state.json',expected)
        if islands['binding']!=identity:
            raise ValueError('Saved nested progress lost its fixed parent binding')
        if not isinstance(islands['frontier'],list) or not isinstance(islands['open'],list):
            raise ValueError('Invalid saved nested frontier')
        report['coverage_kind']='recursive_islands'
        report['parameter_progress']=islands.get('progress')
        report['pending_prefixes']=len(islands['frontier'])
        report['unresolved_prefixes']=len(islands['open'])
        report['saved_island_state_sha256']=hashlib.sha256(path.read_bytes()).hexdigest()
    except (OSError,KeyError,TypeError,ValueError,AttributeError) as error:
        report['saved_progress_error']=type(error).__name__+': '+str(error)


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('case',help='PDE identifier or JSON face-list file')
    parser.add_argument('--catalogue',type=Path,default=DEFAULT_CATALOGUE)
    parser.add_argument('--out',type=Path,required=True)
    parser.add_argument('--seconds',type=float,default=60)
    parser.add_argument('--piece-workers',type=int,default=1,
                        help='workers per proper-component cover (default:1)')
    routes=parser.add_mutually_exclusive_group()
    routes.add_argument('--independent-pieces',action='store_true',help='Enumerate independent metric pieces and every relative assembly')
    routes.add_argument('--native-prefix',action='store_true',help='Use a checked local fold prefix and exact native closure stages')
    routes.add_argument('--finite-ports',action='store_true',help='Require a complete finite port cover with no free parameters')
    routes.add_argument('--interval-full-cover',action='store_true',
        help='Use rigorous interval absence covers for full one-circle plans; retain partial exact closures and report survivors OPEN')
    parser.add_argument('--worker',action='store_true',help=argparse.SUPPRESS)
    parser.add_argument('--deadline',type=float,help=argparse.SUPPRESS)
    args=parser.parse_args()
    if args.piece_workers<1:parser.error('--piece-workers must be positive')
    if not math.isfinite(args.seconds) or args.seconds<=0:
        parser.error('--seconds must be finite and positive')
    if args.worker:
        if args.deadline is None or not math.isfinite(args.deadline):
            parser.error('Internal worker requires a finite parent deadline')
    elif args.deadline is not None:parser.error('--deadline is internal to the owned worker')
    args.out=args.out.resolve()
    args.out.mkdir(parents=True,exist_ok=True)
    if args.worker:
        return worker(args)
    def interrupted(signum, frame):
        raise KeyboardInterrupt
    signal.signal(signal.SIGTERM,interrupted)
    with (args.out/'.lock').open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        raw,digest=load_input(args)
        request=dict(input=raw,input_sha256=digest,case=args.case,execution_mode=execution_mode(args))
        path=args.out/'request.json'
        if path.exists():
            previous=json.loads(path.read_bytes())
            if previous['input_sha256']!=digest or previous.get('input')!=raw:
                raise ValueError('Output directory belongs to a different input')
            if previous.get('execution_mode','auto')!=request['execution_mode']:
                raise ValueError('Resume with the same route selection or use a fresh output directory')
        else:
            save(path,request)
        start=time.monotonic();deadline=start+args.seconds
        cmd=[sys.executable,'-B',str(Path(__file__).resolve()),args.case,'--worker',
             '--out',str(args.out),'--seconds',str(args.seconds),'--deadline',repr(deadline),
             '--piece-workers',str(args.piece_workers)]
        if args.native_prefix:cmd.append('--native-prefix')
        if args.independent_pieces:cmd.append('--independent-pieces')
        if args.finite_ports:cmd.append('--finite-ports')
        if args.interval_full_cover:cmd.append('--interval-full-cover')
        with (args.out/'run.log').open('a') as log:
            code,reason,ownership=run_owned(cmd,log,deadline)
        if code not in (0,2,130) and reason is None:
            reason='worker failed; inspect run.log'
        if reason:
            checkpoint=args.out/'checkpoint.json'
            report=dict(complete=False,status='open',realization_count=None,labeled_metric_count=None,public=None)
            if checkpoint.exists():
                try:
                    from checkpoint_store import read_state
                    state=read_state(checkpoint)
                    # Never publish a saved bank or public orbit list until its
                    # input/source/runtime identity matches this invocation.
                    import runtime
                    expected=expected_binding(digest,runtime.identity(),interval_full_cover=args.interval_full_cover)
                    if state.get('binding')!=expected:
                        raise ValueError('Saved checkpoint input/source/runtime binding changed')
                    report=result(state)
                    saved_parameter_progress(report,state,args.out,digest,interval_full_cover=args.interval_full_cover)
                    if state.get('status')=='complete' and code==2:
                        try:
                            completed=clean_completed_state(state,args.out,expected)
                        except ValueError:
                            report.update(complete=False,status='open',realization_count=None,labeled_metric_count=None,public=None)
                        else:
                            # Keep nested progress/provenance already attached
                            # to this report; clear only the obsolete display.
                            report['last_unresolved']=completed.get('last_unresolved')
                            code=0;reason='completion committed at watchdog boundary'
                except Exception as error:
                    # This reporting boundary must also survive unavailable or
                    # incompatible runtime packages after a worker failure.
                    report=dict(complete=False,status='open',realization_count=None,labeled_metric_count=None,public=None,
                                checkpoint_error=type(error).__name__+': '+str(error))
            if code not in (0,2):
                report.update(complete=False,status='open',realization_count=None,labeled_metric_count=None,public=None)
            report['completion_at_watchdog_boundary' if code==0 else 'interruption']=reason
            save(args.out/'result.json',report)
        receipt=dict(exit_code=code,reason=reason,wall_seconds=time.monotonic()-start,
                     requested_seconds=args.seconds,piece_workers=args.piece_workers,**ownership)
        with (args.out/'invocations.jsonl').open('a') as stream:
            stream.write(json.dumps(receipt)+'\n')
        print(json.dumps(receipt),flush=True)
        return code

if __name__=='__main__':
    raise SystemExit(main())
