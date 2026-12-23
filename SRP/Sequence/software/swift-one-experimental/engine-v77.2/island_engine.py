"""In-process recursive local-closure covers for the normal PDE worker.

The caller owns input normalization, source/runtime binding, its process and
deadline, and public equivalence publication. Fixed prefixes are never bodies.
"""
from hashlib import sha256
import json
from pathlib import Path
from time import monotonic
import parameter_attempt
import prefix_cover
import prefix_empty_reuse

save=parameter_attempt.save


def unique_bodies(bodies):
    result=[];seen=set()
    for body in bodies:
        key=tuple(body['squared_distances_exact'])
        if key not in seen:result.append(dict(body,id=len(result)+1));seen.add(key)
    return result


def terminal_reason(state):
    if state.get('terminal_open'):return str(state['terminal_open'])
    for branch in state.get('branches',[]):
        if branch.get('terminal_open'):return str(branch['terminal_open'])
        for row in branch.get('rows',[]):
            for result in row.get('exact_results',[]):
                if result.get('terminal_open'):
                    reasons=[r.get('reason','unresolved reconstruction')for r in result.get('rows',[])if r.get('status')=='open']
                    return '; '.join(sorted({r if isinstance(r,str)else json.dumps(r,sort_keys=True)for r in reasons}))or 'Unresolved exact reconstruction'
    return None


def answer(state,path):
    return dict(complete=state['complete'],bank=state['bank'],seconds=state['seconds'],progress=state.get('progress'),reason=state.get('reason'),
                coverage_kind='recursive_islands',island_state_sha256=sha256(path.read_bytes()).hexdigest(),
                prefix_frontier=len(state['frontier']),other_open=len(state['open']))


def run(faces,parent_state_path,out,deadline,binding,max_jobs=None):
    # The normal worker owns one shared deadline. A productive frontier must
    # not return OPEN merely because an internal batch reached 100 jobs.
    if max_jobs is not None and (type(max_jobs)is not int or max_jobs<1):
        raise ValueError('Positive optional island job allowance required')
    began=monotonic();out=Path(out);out.mkdir(parents=True,exist_ok=True);path=out/'state.json'
    parent_state_path=Path(parent_state_path).resolve();raw=parent_state_path.read_bytes()
    from island_contracts import binding as checkpoint_binding
    identity=checkpoint_binding(faces,parent_state_path,binding)
    if path.exists():
        state=json.loads(path.read_text())
        if state['binding']!=identity:raise ValueError('Changed island input, immutable parent or source/runtime binding')
        if state.get('complete'):
            from island_contracts import complete
            if not complete(state,out,identity):raise ValueError('Complete island tree lacks associated coverage')
            return answer(state,path)
    else:
        # Source-bound solver output already carries root/sign/leaf coverage.
        # Check that accounting here; initial_job/lower validates exact supplied
        # coordinates when a conditional construction is actually started.
        parent=json.loads(raw);cover=prefix_cover.extract(faces,parent,dict(path=str(parent_state_path),sha256=sha256(raw).hexdigest()),validate_exact=False,artifact_directory=parent_state_path.parent,caller_binding=binding)
        if not cover['cover_complete']:raise ValueError('Cannot promote an incomplete local prefix cover')
        from checkpoint_store import _atomic_write
        _atomic_write(out/'parent-state.json',raw);save(out/'root-prefix-cover.json',cover)
        reference=dict(path='root-prefix-cover.json',sha256=sha256((out/'root-prefix-cover.json').read_bytes()).hexdigest(),cover_complete=True)
        state=dict(schema='pde-island-state-v1',binding=identity,faces=faces,base=parent['plan']['base'],root_cover=reference,
                   frontier=[],open=[],jobs={},bank=unique_bodies([r['body']for r in cover['bodies']]),seconds=0,complete=False)
        for index,prefix in enumerate(cover['prefixes']):
            key=prefix_cover.digest(dict(root=index,prefix=prefix['prefix_sha256']))
            state['frontier'].append(dict(id=key,prefix=prefix,parent=reference,attempt=0,depth=1))
        save(path,state)
    elapsed_committed=began
    def commit():
        nonlocal elapsed_committed
        now=monotonic()
        state['seconds']+=now-elapsed_committed;elapsed_committed=now
        save(path,state)
    import island_empty_reuse
    roots=island_empty_reuse.root_prefixes(state,out)
    empty_records=island_empty_reuse.records(state,out,roots,deadline)
    completed=0;reason=None
    while state['frontier']and monotonic()<deadline and (max_jobs is None or completed<max_jobs):
        task=state['frontier'][-1]
        if task['id']in roots:
            if task['prefix']!=roots[task['id']]or task['parent']!=state['root_cover']or task['depth']!=1:
                raise ValueError('Empty reuse target lost its root-prefix ancestry')
            try:proof=prefix_empty_reuse.lookup(faces,task['prefix'],empty_records,deadline)
            except TimeoutError:proof=None
            if proof is not None:
                island_empty_reuse.validate(state,out,roots,task['id'],task['prefix'],task['parent'],proof)
                state['jobs'][task['id']]=dict(status='excluded_by_empty_prefix',proof=proof,children=[],open=0)
                state['frontier'].pop();completed+=1;commit();continue
        job=out/'jobs'/task['id'];job.mkdir(parents=True,exist_ok=True);pool_path=job/'plans.json'
        if pool_path.exists():pool=json.loads(pool_path.read_text())
        else:
            pool=dict(prefix_sha256=task['prefix']['prefix_sha256'],plans=prefix_cover.candidates(faces,task['prefix']['known'],state['base']))
            save(pool_path,pool)
        if pool['prefix_sha256']!=task['prefix']['prefix_sha256']:raise ValueError('Conditional plan pool changed its prefix')
        if binding.get('interval_full_cover')is True:
            from parameter_engine import interval_order
            order,order_hash=interval_order(faces,pool,job,binding,seed_labels=task['prefix']['known'])
        else:order=list(range(len(pool['plans'])));order_hash=None
        if task['attempt']>=len(order):
            state['open'].append(dict(task=task,reason='Every supported next local closure remains open'))
            state['frontier'].pop();commit();continue
        attempt=job/('attempt-'+str(task['attempt']));attempt.mkdir(exist_ok=True);attempt_path=attempt/'state.json'
        selected_index=order[task['attempt']]
        if not attempt_path.exists():
            initial=prefix_cover.initial_job(faces,task['prefix'],pool['plans'][selected_index],task['parent'])
            if order_hash is not None:initial['interval_plan_selection']=dict(order_sha256=order_hash,candidate_index=selected_index)
            save(attempt_path,initial)
        else:
            current=json.loads(attempt_path.read_text())
            if order_hash is not None and current.get('interval_plan_selection')!=dict(order_sha256=order_hash,candidate_index=selected_index):
                raise ValueError('Changed conditional interval plan selection')
            if current.get('plan',{}).get('external_prefix_sha256')!=task['prefix']['prefix_sha256']or current.get('seeds',[{}])[0].get('points')!=task['prefix']['points']:
                raise ValueError('Conditional attempt lost supplied exact coordinates')
        state['progress']=dict(job=task['id'],attempt=task['attempt'],depth=task['depth'],known=len(task['prefix']['known']));commit()
        local_answer=parameter_attempt.run(faces,attempt,deadline,binding=binding);current_raw=attempt_path.read_bytes();current=json.loads(current_raw)
        child=prefix_cover.extract(faces,current,dict(job=task['id'],attempt=task['attempt'],sha256=sha256(current_raw).hexdigest()),validate_exact=False,artifact_directory=attempt,caller_binding=binding)
        cover_path=attempt/'prefix-cover.json';save(cover_path,child)
        if not child['cover_complete']:
            reason=local_answer.get('reason')or 'Local closure is not yet a finite exact-prefix cover';terminal=terminal_reason(current)
            if terminal and monotonic()<deadline and not str(local_answer.get('reason','')).startswith(('TimeoutError:','Limit:')):
                task['attempt']+=1;state['jobs'][task['id']]=dict(status='trying_alternative',reason=terminal,retained_attempt=str(attempt.relative_to(out)));commit();continue
            state['jobs'][task['id']]=dict(status='pending',reason=reason,retained_attempt=str(attempt.relative_to(out)));commit();break
        reference=dict(path=str(cover_path.relative_to(out)),sha256=sha256(cover_path.read_bytes()).hexdigest(),cover_complete=True)
        children=[];nonprogress=[]
        for index,prefix in enumerate(child['prefixes']):
            if not set(task['prefix']['known'])<set(prefix['known']):
                nonprogress.append(dict(prefix=prefix,reason='Local closure produced no strict known-label growth'));continue
            key=prefix_cover.digest(dict(parent=task['id'],attempt=task['attempt'],child=index,prefix=prefix['prefix_sha256']))
            children.append(dict(id=key,prefix=prefix,parent=reference,attempt=0,depth=task['depth']+1))
        # One durable outer transaction adds all bodies/children/open leaves
        # before the covered parent can disappear from the search frontier.
        state['bank']=unique_bodies(state['bank']+[r['body']for r in child['bodies']])
        state['frontier'].pop();state['frontier'].extend(reversed(children));state['open'].extend(nonprogress)
        state['jobs'][task['id']]=dict(status='expanded'if children else 'decided',cover=reference,children=[t['id']for t in children],open=len(nonprogress))
        completed+=1;commit()
        if task['id']in roots and not children and not nonprogress and not child['bodies']and not child['prefixes']:
            source=island_empty_reuse.direct_source(state,out,task['id'],task['prefix'])
            if source is not None:
                try:
                    record=prefix_empty_reuse.register_empty(faces,task['prefix'],source['job'],
                        source['state_bytes'],source['cover_bytes'],source['reference'],deadline,artifact_directory=source['artifact_directory'],caller_binding=binding)
                except TimeoutError:record=None
                if record is not None:empty_records.append(record)
    if state['frontier'] and max_jobs is not None and completed>=max_jobs:
        reason='Island job allowance; retained frontier requires continuation'
    state['complete']=not state['frontier']and not state['open'];state['reason']=reason
    if state['complete']:
        from island_contracts import complete
        if not complete(state,out,identity):
            state['complete']=False;commit();raise ValueError('Exhausted island tree lacks complete associated coverage')
    commit()
    return answer(state,path)
