"""Checkpointed input-derived one-circle solving with exhaustive finite lifting.

A necessary cover is never an accepted realization. Every seed, real root,
exceptional denominator root, and infinity is retained until its original
constraints and closed-kernel admissibility have been decided.
"""
import hashlib
import json
import os
from pathlib import Path
from time import monotonic


def save(path, data):
    temp=path.with_name('.'+path.name+'.pending')
    with temp.open('w') as stream:
        stream.write(json.dumps(data));stream.write('\n');stream.flush();os.fsync(stream.fileno())
    os.replace(temp,path)



def consume_extension_chunks(step, deadline, *, checkpoint=None,
                             on_checkpoint, kind, clock=monotonic):
    """Resume fixed-size extension chunks after committing each full frontier.

    ``step`` keeps the backend's own chunk limit and internal callbacks. The
    shared deadline bounds this loop. Final unknown/terminal results are
    returned unchanged; a no-progress checkpoint is preserved and stays OPEN.
    """
    while True:
        if clock() >= deadline:
            raise TimeoutError(kind+' extension allowance')
        previous_nodes = checkpoint['nodes'] if checkpoint else 0
        decision = step(checkpoint)
        current = decision.get('checkpoint')
        if not current:
            return decision
        # Exact steps also commit per node; retain that callback inside step.
        # This boundary save preserves interval steps and any returned frontier.
        on_checkpoint(current)
        if clock() >= deadline:
            raise TimeoutError(kind+' extension allowance')
        if type(current.get('nodes')) is not int or current['nodes'] <= previous_nodes:
            raise TimeoutError(kind+' extension made no progress')
        checkpoint = current


def run(faces, out, deadline, *, binding, component_mode=False):
    import runtime
    import precompile_cover
    import structural
    import closure_planning
    import symbolic_plan
    import exact_extension
    from flint import ctx
    from one_parameter import geometry
    from closure_compiler_durable import compile_seed
    from durable_projection import ProjectionStore,digest
    from rational_elimination import eliminate
    from factor_root_cover import isolate, select_factors, matching_rows, retain_artifact, verify_artifact
    from one_parameter.roots_exact import real_roots_with_coverage,parse
    from one_parameter.tower import Limit,Singular
    ctx.prec=192
    out=Path(out);out.mkdir(parents=True,exist_ok=True);path=out/'state.json'
    face_hash=hashlib.sha256(json.dumps(faces,separators=(',',':')).encode()).hexdigest()
    state=json.loads(path.read_bytes()) if path.exists() else dict(schema='pde-parameter-state-v1',faces_sha256=face_hash,branches=[],seconds=0)
    if state.get('schema')!='pde-parameter-state-v1' or state['faces_sha256']!=face_hash:
        raise ValueError('Changed parameter input or checkpoint schema')
    if 'component_mode'in state and bool(state['component_mode'])!=component_mode:
        raise ValueError('Changed parameter component mode')
    if component_mode and binding.get('interval_full_cover'):
        raise ValueError('Component solving uses metric-only exact root coverage')
    state['component_mode']=component_mode
    began=monotonic()
    elapsed_committed=began
    def commit():
        nonlocal elapsed_committed
        now=monotonic()
        state['seconds']+=now-elapsed_committed;elapsed_committed=now
        save(path,state)
    def progress(*parts):
        state['progress']=list(parts);commit()
    def time_left():
        if monotonic()>=deadline:raise TimeoutError('one-parameter allowance exhausted')
    reason=None
    try:
        if 'safe_plan' not in state:
            import algebra_planning
            progress('planning')
            discovery=algebra_planning.discover(faces)
            # Retain alternatives once; do not rewrite the full plan pool at every algebraic step.
            save(out/'plans.json',discovery)
            state['planning']={key:value for key,value in discovery.items() if key!='plans'}
            state['planning']['plans_sha256']=hashlib.sha256((out/'plans.json').read_bytes()).hexdigest()
            if not discovery['plans']:
                state['terminal_open']='No one-parameter closure route found; multiparameter execution required'
                commit();raise runtime.Unresolved(state['terminal_open'])
            state['safe_plan']=discovery['plans'][0]
            state['plan']=symbolic_plan.lower(faces,state['safe_plan'])
            commit()
        safe=state['safe_plan'];plan=state['plan']
        if not state.get('seed_coverage',{}).get('complete'):
            progress('finite_seeds')
            def seed_checkpoint(cp):state['seed_checkpoint']=cp;commit()
            seeds,coverage=symbolic_plan.seed_poses(faces,safe,deadline,
                checkpoint=state.get('seed_checkpoint'),on_checkpoint=seed_checkpoint)
            if not coverage['complete']:
                state['seed_coverage']=coverage;commit()
                raise TimeoutError('incomplete finite seed coverage')
            # Coverage and its exact bank become durable in one transaction.
            state['seeds']=[dict(points=runtime.pack(p),word=word) for p,word in seeds]
            state['branches']=[dict(rows=[],complete=False) for _ in seeds]
            state['seed_coverage']=coverage;commit()
        precompile_cover.verify_all(faces,state,out,binding)
        for bi,branch in enumerate(state['branches']):
            if branch['complete']:continue
            if not branch.get('rows') and not branch.get('interval_full_cover'):
                import seed_empty_reuse
                proof=seed_empty_reuse.find(state,bi,deadline)
                if proof is not None:
                    branch.update(complete=True,seed_excluded=True,empty_seed_isometry=proof,
                        exclusion_reason='A congruent labeled seed has a complete empty parameter cover')
                    commit();continue
            if binding.get('interval_full_cover') is True and precompile_cover.supported(faces,plan,state['seeds'][bi]):
                progress('interval_full_cover',bi)
                def interval_progress(summary):
                    branch['interval_progress']=summary;progress('interval_full_cover',bi,summary)
                reference=precompile_cover.run_branch(faces,state,bi,out,deadline,binding,interval_progress)
                branch['interval_full_cover']=reference
                if reference['complete_exclusion']:
                    branch.update(complete=True,seed_excluded=True,exclusion_kind='interval_full_cover',
                        exclusion_reason='Both complete geometric circle charts excluded by original metric constraints and properness')
                    commit();continue
                if precompile_cover.closed_depth_cap(reference):
                    # A bounded necessary cover is inconclusive. This is only a
                    # scheduling boundary; every capped cell remains retained.
                    branch['interval_stop_kind']='depth_cap'
                    branch['terminal_open']='Full-circle interval depth cap retains unresolved cells'
                    commit();raise runtime.Unresolved(branch['terminal_open'])
                commit()
                raise runtime.Unresolved('Full-circle interval frontier remains pending')
            time_left();seed=runtime.unpack(state['seeds'][bi]['points'])
            if 'elimination' not in branch:
                if branch.get('terminal_open'):raise runtime.Unresolved(branch['terminal_open'])
                progress('compile',bi)
                def symbolic_checkpoint(cp):branch['symbolic_checkpoint']=cp;commit()
                seed_identity=dict(branch_index=bi,seed_record_sha256=digest(state['seeds'][bi]),
                    seed_cover_sha256=digest(state['seed_coverage']),external_prefix=bool(state.get('external_prefix')))
                projection_store=ProjectionStore(out/'projection-blobs',dict(binding,seed_identity=seed_identity))
                try:
                    T,K,points,construction,closures=compile_seed(faces,plan,seed,deadline,
                        checkpoint=branch.get('symbolic_checkpoint'),on_checkpoint=symbolic_checkpoint,
                        progress=lambda *items:progress('compile',bi,*items),projection_store=projection_store)
                except runtime.Excluded as error:
                    branch.update(complete=True,seed_excluded=True,exclusion_reason=str(error))
                    commit();continue
                if not any(c['norm'] for c in closures):
                    branch['terminal_open']='Identically zero closure; no finite anchor cover established';commit()
                    raise runtime.Unresolved(branch['terminal_open'])
                progress('eliminate',bi)
                branch['construction']=construction
                branch['elimination']=eliminate(T,K,closures);commit()
                if branch['elimination']['status']!='finite-cover':
                    branch['terminal_open']='Necessary elimination did not provide a finite cover';commit()
                    raise runtime.Unresolved(branch['terminal_open'])
            construction=branch['construction'];elimination=branch['elimination']
            if 'root_cover' not in branch:
                time_left();progress('isolate',bi)
                def root_checkpoint(cp):branch['root_isolation_checkpoint']=cp;commit()
                root_cover=isolate(elimination,deadline,
                    binding=dict(binding,faces_sha256=face_hash,branch_index=bi,
                                 seed_record_sha256=digest(state['seeds'][bi])),
                    checkpoint=branch.get('root_isolation_checkpoint'),on_checkpoint=root_checkpoint,
                    progress=lambda *items:progress('isolate',bi,*items))
                branch['root_cover']=retain_artifact(out,root_cover,branch['root_isolation_checkpoint'],save)
                branch.pop('root_isolation_checkpoint',None);commit()
            else:verify_artifact(out,branch['root_cover'])
            roots=branch['root_cover']['parameters'];req=geometry.requirements(faces)
            if not roots or not roots[-1].get('infinity'):
                raise ArithmeticError('Missing mandatory infinite parameter')
            for ri in range(len(branch['rows']),len(roots)):
                time_left();progress('interval',bi,ri)
                points,why=geometry.initial(faces,plan,seed,construction,roots[ri])
                if why:decision=why
                else:
                    def interval_checkpoint(cp):
                        branch['interval_checkpoint']=cp;commit()
                    decision=consume_extension_chunks(
                        lambda cp:geometry.extend(points,req,deadline,checkpoint=cp,faces=faces),
                        deadline,checkpoint=branch.get('interval_checkpoint'),
                        on_checkpoint=interval_checkpoint,kind='interval')
                branch.pop('interval_checkpoint',None)
                branch['rows'].append(dict(parameter=roots[ri],interval=decision,
                    complete=decision['excluded'],excluded=decision['excluded']))
                commit()
            unresolved=[i for i,row in enumerate(branch['rows']) if not row['complete'] and not row['parameter'].get('infinity')]
            if unresolved and 'factor_cover' not in branch:
                time_left();progress('factor_cover',bi)
                branch['factor_cover']=select_factors(branch['root_cover'],unresolved);commit()
            for fi,factor in enumerate(branch.get('factor_cover',[])):
                if not factor['requires_exact'] or factor.get('exact_complete'):continue
                time_left();progress('exact_factor',bi,fi,factor['degree'])
                values,coverage=real_roots_with_coverage(factor['coefficients'],deadline)
                records=[]
                for value in values:
                    ball=geometry.enclosure(value)
                    overlap=matching_rows(branch['root_cover'],factor,ball)
                    if not overlap:raise ArithmeticError('Exact root missing from interval cover')
                    records.append(dict(value=value.text(),rows=overlap,interval=str(ball)))
                factor.update(exact_complete=True,exact_roots=records,exact_coverage=coverage);commit()
            for ri,row in enumerate(branch['rows']):
                if row['complete']:continue
                if 'exact_values' not in row:
                    if row['parameter'].get('infinity'):row['exact_values']=[None]
                    else:
                        if any(f['requires_exact'] and not f.get('exact_complete') for f in branch['factor_cover']):
                            raise ArithmeticError('Incomplete selected root factors')
                        row['exact_values']=list(dict.fromkeys(r['value'] for f in branch['factor_cover'] if f.get('exact_complete') for r in f['exact_roots'] if ri in r['rows']))
                    row['exact_results']=[];commit()
                for vi in range(len(row['exact_results']),len(row['exact_values'])):
                    time_left();progress('exact_reconstruct',bi,ri,vi)
                    value=row['exact_values'][vi];parameter=parse(value) if value is not None else None
                    def exact_checkpoint(cp):row['exact_checkpoint']=cp;commit()
                    known_bodies=[(body,dict(kind='completed_parameter_result',branch=bj,row=rj,value=vj,body_id=body['id']))
                        for bj,previous_branch in enumerate(state['branches'])
                        for rj,previous_row in enumerate(previous_branch['rows'])
                        for vj,previous in enumerate(previous_row.get('exact_results',[]))
                        if previous.get('complete') is True
                        for body in previous.get('bodies',[])]
                    result=consume_extension_chunks(
                        lambda cp:exact_extension.reconstruct(faces,plan,seed,construction,parameter,deadline,
                            checkpoint=cp,decode_scalar=parse,on_checkpoint=exact_checkpoint,
                            known_bodies=known_bodies,component_mode=component_mode),
                        deadline,checkpoint=row.get('exact_checkpoint'),
                        on_checkpoint=exact_checkpoint,kind='exact')
                    row.pop('exact_checkpoint',None);row['exact_results'].append(result);commit()
                row['complete']=all(r['complete'] for r in row['exact_results'])
                row['excluded']=row['complete'] and not any(r.get('bodies') for r in row['exact_results']);commit()
            branch['complete']=len(branch['rows'])==len(roots) and all(row['complete'] for row in branch['rows']);commit()
    except (TimeoutError,Limit,Singular,runtime.Unresolved) as error:
        reason=type(error).__name__+': '+str(error)
    from contracts import parameter_complete
    for branch in state['branches']:
        root_cover=branch.get('root_cover',{})
        if any(key in root_cover for key in ('factor_isolation_sha256','factor_isolation_artifact','factor_records')):
            verify_artifact(out,root_cover)
    precompile_cover.verify_all(faces,state,out,binding)
    complete=parameter_complete(state)
    bank=[];seen=set()
    for branch in state['branches']:
        for row in branch['rows']:
            for result in row.get('exact_results',[]):
                for body in result.get('bodies',[]):
                    key=tuple(body['squared_distances_exact'])
                    if key not in seen:
                        seen.add(key);bank.append(dict(body,id=len(bank)+1))
    state['reason']=reason;state['complete']=complete;commit()
    return dict(complete=complete,bank=bank,reason=reason,progress=state.get('progress'),
                seed_coverage=state.get('seed_coverage'),branches=len(state['branches']),
                completed_branches=sum(b['complete'] for b in state['branches']),seconds=state['seconds'])
