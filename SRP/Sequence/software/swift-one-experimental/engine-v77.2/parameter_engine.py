"""Try alternative covers after a local closure proves inconclusive.

Each route separately covers every realization, so one completely decided route
is sufficient. An incomplete route supplies no count. Its full checkpoint is
retained before selecting another; timeout alone never discards current work.
"""
from hashlib import sha256
import json
from pathlib import Path
from time import monotonic
import parameter_attempt
from parameter_attempt import save


class IntervalPlanningPending(Exception):
    def __init__(self,progress):
        self.progress=progress
        super().__init__('Interval construction cost selection is unfinished')


def plan_key(plan):
    """Semantic construction identity, excluding diagnostics and timings."""
    fields = {k: plan[k] for k in ('base','seed_vertices','seed_steps','hinge','steps','reached','input_face_sha256')}
    return sha256(json.dumps(fields, sort_keys=True, separators=(',', ':')).encode()).hexdigest()


def terminal_reason(state):
    if state.get('terminal_open'):
        return str(state['terminal_open'])
    for branch in state.get('branches', []):
        if branch.get('terminal_open'):
            return str(branch['terminal_open'])
        for row in branch.get('rows', []):
            for result in row.get('exact_results', []):
                if result.get('terminal_open'):
                    reasons = sorted({r['reason'] if isinstance(r.get('reason'),str) else json.dumps(r.get('reason','unresolved reconstruction'),sort_keys=True) for r in result.get('rows',[]) if r.get('status')=='open'})
                    return '; '.join(reasons) or 'Unresolved exact reconstruction'
    return None


def alternative_order(plans, faces):
    # A chord closing the initial one-circle placement needs no tower of
    # reconstruction radicals. Prefer such finite-prefix opportunities.
    # This only orders independent necessary covers; no candidates are lost.
    from itertools import combinations
    import symbolic_plan
    pairs = {tuple(sorted(q)) for face in faces for q in combinations(face, 2)}
    cheap = []
    for i, candidate in enumerate(plans):
        if candidate['seed']['binary_steps'] != 0:
            continue
        plan = symbolic_plan.lower(faces, candidate)
        seed = set(plan['seed_vertices']); h = plan['hinge']
        used = {q for q in pairs if set(q) <= seed}
        if h['kind'] == 'circle':
            added = {h['vertex']}
            used.update(tuple(sorted((h['vertex'], a))) for a in h['edge'])
        else:
            added = set(faces[h['face']]) - seed
            used.update(tuple(sorted(q)) for q in combinations(faces[h['face']], 2))
        if any(set(q) <= seed | added and set(q) & added for q in pairs - used):
            cheap.append(i)
    original = ([0] + sorted(range(1, len(plans)),
        key=lambda i: (not plans[i]['best']['tail']['complete'], i))) if plans else []
    return cheap + [i for i in original if i not in cheap]


def check_interval_order(receipt,faces,pool,binding,*,seed_labels=None):
    """Data-only order/identity check; no scoring, planning, or geometry."""
    import interval_selection as I
    if Path(I.__file__).resolve()!=Path(__file__).resolve().with_name('interval_selection.py'):
        raise ValueError('Foreign interval plan selector')
    source=sha256(Path(I.__file__).read_bytes()).hexdigest()
    if binding.get('interval_full_cover')is not True or binding.get('source',{}).get('interval_selection.py')!=source:
        raise ValueError('Changed explicit interval selector binding')
    expected=dict(source_sha256=source,caller=binding,faces_sha256=I.face_digest(faces),
                  pool_sha256=I.digest(pool),seed_labels=sorted(seed_labels)if seed_labels is not None else None)
    if receipt['binding']!=expected:raise ValueError('Changed retained interval plan ordering')
    selection=receipt['selection'];order=selection['ordered_indices'];records=selection['records']
    eligible=[i for i,c in enumerate(pool['plans'])if seed_labels is None or set(c['seed']['reached'])==set(seed_labels)]
    if (selection['faces_sha256']!=expected['faces_sha256']or selection['pool_sha256']!=expected['pool_sha256']
        or selection['candidate_count']!=len(pool['plans'])or len(order)!=len(set(order))or set(order)!=set(eligible)
        or any(type(i)is not int for i in order)or selection['selected_index']!=(order[0]if order else None)
        or len(records)!=len(pool['plans'])or [r['candidate_index']for r in records]!=list(range(len(pool['plans'])))
        or any(r['candidate_sha256']!=I.digest(c)for r,c in zip(records,pool['plans']))):
        raise ValueError('Invalid retained interval candidate order')
    if 'coarse_choice'in selection:
        import coarse_plan_choice
        coarse_plan_choice.validate_final(selection,faces,pool,binding,seed_labels)
    return order


def interval_order(faces,pool,out,binding,*,seed_labels=None,deadline=None):
    """Publish one immutable cost order, after any resumable optional pilot."""
    import interval_selection as I
    path=Path(out)/'interval-plan-order.json'
    if path.exists():receipt=json.loads(path.read_bytes())
    else:
        if seed_labels is None and (Path(out)/'state.json').exists():
            raise ValueError('Retained parameter state lacks its final interval order')
        identity=dict(source_sha256=sha256(Path(I.__file__).read_bytes()).hexdigest(),caller=binding,
            faces_sha256=I.face_digest(faces),pool_sha256=I.digest(pool),seed_labels=sorted(seed_labels)if seed_labels is not None else None)
        base_path=Path(out)/'interval-base-order.json'
        if base_path.exists():base=json.loads(base_path.read_bytes())
        else:
            def check_deadline():
                if deadline is not None and monotonic()>=deadline:
                    raise TimeoutError('Interval plan ranking allowance')
            try:
                check_deadline()
                base=dict(binding=identity,selection=I.rank_pool(faces,pool,seed_labels=seed_labels,
                    check_deadline=check_deadline if deadline is not None else None))
            except TimeoutError as error:
                raise IntervalPlanningPending(dict(phase='interval_plan_ranking',seconds=0.0,reason=str(error)))from error
            check_interval_order(base,faces,pool,binding,seed_labels=seed_labels);save(base_path,base)
        check_interval_order(base,faces,pool,binding,seed_labels=seed_labels)
        selection=base['selection']
        # External exact prefixes keep their established seed/label handling.
        # The ordinary driver supplies its single existing absolute deadline.
        if deadline is not None and seed_labels is None:
            import coarse_plan_choice
            selection,progress=coarse_plan_choice.choose(faces,pool,selection,out,deadline,
                binding=binding,seed_labels=seed_labels)
            if selection is None:raise IntervalPlanningPending(progress)
        receipt=dict(binding=identity,selection=selection)
        check_interval_order(receipt,faces,pool,binding,seed_labels=seed_labels);save(path,receipt)
    order=check_interval_order(receipt,faces,pool,binding,seed_labels=seed_labels)
    return order,sha256(path.read_bytes()).hexdigest()


def run(faces, out, deadline, *, binding, native_offer=None):
    import algebra_planning
    import symbolic_plan
    out=Path(out);out.mkdir(parents=True,exist_ok=True)
    pool_path=out/'plans.json';path=out/'state.json';archive=out/'attempts'
    face_hash=sha256(json.dumps(faces,separators=(',',':')).encode()).hexdigest()
    if pool_path.exists():
        discovery=json.loads(pool_path.read_bytes())
        if discovery.get('faces_sha256')!=face_hash:
            raise ValueError('Plan pool input mismatch')
    else:
        discovery=algebra_planning.discover(faces)
        discovery['faces_sha256']=face_hash
        save(pool_path,discovery)
    pool_hash=sha256(pool_path.read_bytes()).hexdigest()
    plans=discovery['plans']
    try:
        order,order_hash=(interval_order(faces,discovery,out,binding,deadline=deadline)if binding.get('interval_full_cover')is True else (alternative_order(plans,faces),None))
    except IntervalPlanningPending as error:
        return dict(complete=False,bank=[],planning_only=True,reason=str(error),
            progress=[error.progress['phase']],coarse_plan_progress=error.progress,
            seed_coverage=None,branches=0,completed_branches=0,seconds=error.progress.get('seconds',0))
    pilot_seconds=0.0
    if order_hash is not None:
        receipt=json.loads((out/'interval-plan-order.json').read_bytes())
        pilot_seconds=receipt['selection'].get('coarse_choice',{}).get('seconds',0.0)
    if not plans:
        reason='No one-parameter closure route found; multiparameter execution required'
        state=dict(schema='pde-parameter-state-v1',faces_sha256=face_hash,branches=[],
                   seconds=0,complete=False,terminal_open=reason,reason=reason)
        save(path,state)
        answer=dict(complete=False,bank=[],reason=reason,progress=['planning'],
                    seed_coverage=None,branches=0,completed_branches=0,seconds=0)
        if native_offer is not None and monotonic()<deadline:
            offer=native_offer('no_one_parameter_plan')
            if offer is not None:answer.update(native_fallback='no_one_parameter_plan',native_selection=offer)
        return answer
    history_path=out/'attempt_history.json'
    history=json.loads(history_path.read_bytes()) if history_path.exists() else []
    state=json.loads(path.read_bytes()) if path.exists() else None
    if state is not None and (state.get('faces_sha256')!=face_hash or
            state.get('planning',{}).get('plans_sha256')!=pool_hash):
        raise ValueError('Current parameter attempt or pool binding mismatch')
    if state is not None and order_hash is not None and state.get('planning',{}).get('interval_order_sha256')!=order_hash:
        raise ValueError('Changed interval plan order for retained attempt')
    def measured(answer, current):
        key=plan_key(current['plan'])
        prior=sum(r.get('seconds',0) for r in history if r['plan_key']!=key)
        answer['current_attempt_seconds']=answer.get('seconds',0)
        answer['archived_attempt_seconds']=prior
        answer['seconds']=answer['current_attempt_seconds']+prior+pilot_seconds
        if pilot_seconds:answer['coarse_plan_seconds']=pilot_seconds
        answer['archived_attempt_count']=len(history)
        answer['selected_plan_index']=current['selected_plan_index']
        return answer
    def islands(current):
        import island_engine
        answer=island_engine.run(faces,path,out/'islands',deadline,binding)
        answer['island_seconds']=answer['seconds']
        answer['parent_attempt_seconds']=current.get('seconds',0)
        answer['seconds']+=answer['parent_attempt_seconds']
        answer['seed_coverage']=current.get('seed_coverage')
        answer['branches']=len(current.get('branches',[]))
        answer['completed_branches']=sum(b.get('complete') is True for b in current.get('branches',[]))
        if not answer['complete'] and not answer.get('reason'):
            answer['reason']='Recursive exact-prefix cover remains open: '+str(answer['prefix_frontier'])+' pending tasks, '+str(answer['other_open'])+' unresolved leaves'
        return measured(answer,current)
    # Once promoted, the parent is immutable. Resume the conditional frontier
    # before entering parameter_attempt, even after an interrupted outer save.
    if (out/'islands'/'state.json').exists():
        if state is None:
            raise ValueError('Recursive island frontier lacks its fixed parent')
        return islands(state)
    while True:
        if state is None:
            selected=None
            for index in order:
                plan=symbolic_plan.lower(faces,plans[index]);key=plan_key(plan)
                if not (archive/(key+'.json')).exists():
                    selected=(index,plan,key);break
            if selected is None:
                raise ArithmeticError('No current state despite exhausted plan pool')
            index,plan,key=selected
            state=dict(schema='pde-parameter-state-v1',faces_sha256=face_hash,branches=[],seconds=0,
                       safe_plan=plans[index],plan=plan,selected_plan_index=index,
                       planning=dict(plans_sha256=pool_hash,retained_count=len(plans)))
            if order_hash is not None:state['planning']['interval_order_sha256']=order_hash
            save(path,state)
        retained=archive/(plan_key(state['plan'])+'.json')
        if binding.get('interval_full_cover')is True and retained.exists():
            # Archive publication can precede current-attempt replacement.
            # Resume that transaction without re-entering the frozen parent.
            archived_state=json.loads(retained.read_bytes())
            if archived_state!=state:raise ValueError('Changed archived interval attempt')
            import precompile_cover
            precompile_cover.verify_all(faces,state,out,binding)
            if terminal_reason(state)is None:raise ValueError('Archived interval attempt has no scheduling obstruction')
            answer=dict(complete=False,bank=[],reason=state.get('reason'),progress=state.get('progress'),
                        seed_coverage=state.get('seed_coverage'),branches=len(state['branches']),
                        completed_branches=sum(b.get('complete')is True for b in state['branches']),seconds=state.get('seconds',0))
        else:
            answer=parameter_attempt.run(faces,out,deadline,binding=binding)
            state=json.loads(path.read_bytes())
        why=terminal_reason(state)
        if answer['complete'] or why is None:
            return measured(answer,state)
        # Preserve an unfinished computation if its allowance ended, even when
        # another branch already encountered a terminal local obstruction.
        if monotonic()>=deadline or str(answer.get('reason','')).startswith(('TimeoutError:','Limit:')):
            answer['reason']=answer.get('reason') or why
            return measured(answer,state)
        # A complete finite cover of fixed partial placements may be continued
        # by another necessary local circle closure. Prefixes are never bodies.
        # Incomplete root/sign accounting leaves the ordinary alternatives live.
        import prefix_cover
        cover=prefix_cover.extract(faces,state,dict(state_sha256=sha256(path.read_bytes()).hexdigest()),validate_exact=False,artifact_directory=out,caller_binding=binding)
        if cover['cover_complete'] and cover['prefixes']:
            return islands(state)
        # This is an explicit scheduling boundary, not an absence conclusion.
        # The caller offers only an input-checked full fold/finite-tail cover.
        # Declining it leaves the unchanged ordinary alternative scheduler live.
        # An identically zero closure provides no restriction on the angle.
        # Try one different full plan before native elimination. Keep the
        # normal archive transaction, budget and terminal coverage checks.
        retry_circle = (native_offer is not None and not history and not answer['bank']
                        and why.startswith('Identically zero closure')
                        and any(plan_key(symbolic_plan.lower(faces,plans[j])) != plan_key(state['plan'])
                                for j in order if j != state['selected_plan_index']))
        if native_offer is not None and not retry_circle and monotonic()<deadline:
            offer=native_offer('terminal_local_obstruction')
            if offer is not None:
                answer.update(native_fallback='terminal_local_obstruction',native_selection=offer)
                return measured(answer,state)
        key=plan_key(state['plan']);archive.mkdir(exist_ok=True)
        archived=archive/(key+'.json')
        if not archived.exists():
            save(archived,state)
        if not any(r['plan_key']==key for r in history):
            history.append(dict(plan_key=key,plan_index=state['selected_plan_index'],reason=why,
                                checkpoint_sha256=sha256(archived.read_bytes()).hexdigest(),
                                seconds=state.get('seconds',0),
                                complete=False))
            save(history_path,history)
        # The archive is durable before replacing the current state. A crash
        # in between safely repeats this decision without erasing a frontier.
        available=False
        for index in order:
            candidate=symbolic_plan.lower(faces,plans[index])
            if not (archive/(plan_key(candidate)+'.json')).exists():
                available=True;break
        if not available:
            answer['reason']='All stored one-parameter plans remain inconclusive: '+why
            # Keep an archived interval parent's bytes fixed, including when
            # the last retained alternative was exhausted.
            if binding.get('interval_full_cover')is not True:
                state['reason']=answer['reason'];save(path,state)
            return measured(answer,state)
        state=None
