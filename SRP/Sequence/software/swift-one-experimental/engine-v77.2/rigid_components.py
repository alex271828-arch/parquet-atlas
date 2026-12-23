"""Independent exact metric covers for open regular-face components.

No component is accepted as a body.  Every retained pose has all prescribed
face chords and distinct labels; intersections and the closed visibility
kernel are checked only on the final assembly.  The metric bank identifies
poses under all isometries, so assembly must allow both relative orientations.
An unresolved root, singular family, or unfinished sign branch remains OPEN.
"""
from hashlib import sha256
import json
from pathlib import Path
from time import monotonic

import parameter_attempt


def digest(value):
    return sha256(json.dumps(value,sort_keys=True,separators=(',',':')).encode()).hexdigest()


def validate_complete(state):
    """Cheap trusted-state accounting; no algebraic certificate replay."""
    if state.get('schema')=='independent-finite-component-v1':
        return (state.get('component_mode')is True and state.get('complete')is True
            and not state.get('stack')and not state.get('open')and state.get('nodes',0)>0
            and state.get('plan',{}).get('complete')is True)
    from contracts import parameter_complete
    return (state.get('component_mode')is True and parameter_complete(state)
        and all(b.get('kind')=='metric_component'and b.get('admissible_body')is False
            for branch in state.get('branches',[])for row in branch.get('rows',[])
            for result in row.get('exact_results',[])for b in result.get('bodies',[])))


def _answer(faces,state,answer):
    answer.update(kind='metric_component_cover',admissible_body=False,
        vertex_order=sorted({v for f in faces for v in f}),
        equivalence='Fixed labels modulo all Euclidean isometries; assembly must include reflected relative poses.')
    answer['placements']=[[[v,xyz]for v,xyz in zip(b['vertex_order'],b['coordinates_exact'])]for b in answer['bank']]
    if answer['complete'] and not validate_complete(state):raise ValueError('Incomplete component branch accounting')
    return answer


def _finite(faces,out,deadline,plan):
    import runtime
    import exact_extension
    path=out/'state.json';began=monotonic()
    if path.exists():state=json.loads(path.read_bytes())
    else:
        try:
            initial=runtime.initial(faces,plan['base_face']);stack=[dict(stage=0,points=runtime.pack(initial))];excluded=0
        except runtime.Excluded:
            stack=[];excluded=1
        state=dict(schema='independent-finite-component-v1',component_mode=True,plan=plan,
            stack=stack,open=[],bank=[],nodes=excluded,excluded=excluded,
            complete=False,seconds=0.0)
        parameter_attempt.save(path,state)
    reason=None
    while state['stack']and monotonic()<deadline:
        task=state['stack'][-1];points=runtime.unpack(task['points']);stage=task['stage']
        try:
            if stage<len(plan['steps']):
                children=runtime.children(faces,points,plan['steps'][stage])
                state['stack'].pop()
                state['stack'].extend(dict(stage=stage+1,points=runtime.pack(p))for p in children)
            else:
                def extension_checkpoint(checkpoint):
                    task['extension_checkpoint']=checkpoint;parameter_attempt.save(path,state)
                result=exact_extension.extend(faces,points,deadline,
                    checkpoint=task.get('extension_checkpoint'),decode_scalar=runtime.parse,
                    on_checkpoint=extension_checkpoint,component_mode=True)
                if not result['complete']:
                    if result.get('checkpoint'):task['extension_checkpoint']=result['checkpoint']
                    reason='Finite component leaf remains unresolved';break
                state['stack'].pop()
                for body in result['bodies']:
                    if not any(b['squared_distances_exact']==body['squared_distances_exact']for b in state['bank']):
                        state['bank'].append(dict(body,id=len(state['bank'])+1))
            state['nodes']+=1
        except runtime.Excluded:
            state['stack'].pop();state['nodes']+=1;state['excluded']=state.get('excluded',0)+1
        except (runtime.Unresolved,TimeoutError)as error:
            reason=type(error).__name__+': '+str(error);break
        parameter_attempt.save(path,state)
    state['seconds']+=monotonic()-began;state['complete']=not state['stack']and not state['open']
    state['reason']=reason;parameter_attempt.save(path,state)
    return _answer(faces,state,dict(complete=state['complete'],bank=state['bank'],seconds=state['seconds'],
        reason=reason,progress=['finite_components',state['nodes']]))


def run(faces,out,deadline,*,binding,construction=None):
    """Resume one complete metric cover using the inherited exact primitives.

    ``construction`` is optional planning information, not a restriction on
    component configurations.  Ordinary component planning is intentionally
    independent of the coordinates or branch selected in another component.
    """
    import algebra_planning
    import symbolic_plan
    import parameter_engine
    import structural
    faces=[list(f) for f in faces];out=Path(out);out.mkdir(parents=True,exist_ok=True)
    pool_path=out/'plans.json';state_path=out/'state.json';history_path=out/'history.json'
    identity=dict(faces_sha256=sha256(json.dumps(faces,separators=(',',':')).encode()).hexdigest(),
        binding=binding,mode='independent_metric_component_v1')
    identity_path=out/'identity.json'
    if identity_path.exists():
        if json.loads(identity_path.read_bytes())!=identity:raise ValueError('Changed component input or source binding')
    else:parameter_attempt.save(identity_path,identity)
    finite_plan=structural.plan(faces)
    if finite_plan['complete']:
        answer=_finite(faces,out,deadline,finite_plan)
        parameter_attempt.save(out/'result.json',answer);return answer
    if pool_path.exists():pool=json.loads(pool_path.read_bytes())
    else:
        pool=algebra_planning.discover(faces)
        pool['faces_sha256']=identity['faces_sha256'];parameter_attempt.save(pool_path,pool)
    history=json.loads(history_path.read_bytes())if history_path.exists()else []
    plans=pool['plans'];order=parameter_engine.alternative_order(plans,faces)
    # Prefer candidates with a fully finite tail.  They still include every
    # singular parameter through the original root/infinity reconstruction.
    order.sort(key=lambda i:not plans[i]['best']['tail']['complete'])
    selected=next((i for i in order if i not in history),None)
    while selected is not None and monotonic()<deadline:
        attempt=out/'attempts'/('attempt-'+str(selected));attempt.mkdir(parents=True,exist_ok=True)
        attempt_state=attempt/'state.json'
        if not attempt_state.exists():
            candidate=plans[selected]
            state=dict(schema='pde-parameter-state-v1',faces_sha256=identity['faces_sha256'],
                branches=[],seconds=0,component_mode=True,safe_plan=candidate,
                plan=symbolic_plan.lower(faces,candidate),selected_plan_index=selected,
                planning=dict(plans_sha256=sha256(pool_path.read_bytes()).hexdigest(),retained_count=len(plans)))
            parameter_attempt.save(attempt_state,state)
        answer=parameter_attempt.run(faces,attempt,deadline,binding=dict(binding,component_mode=True),component_mode=True)
        state=json.loads(attempt_state.read_bytes());parameter_attempt.save(state_path,state)
        answer=_answer(faces,state,answer)
        answer['selected_plan_index']=state['selected_plan_index']
        answer['archived_attempt_seconds']=sum(json.loads((out/'attempts'/('attempt-'+str(i))/'state.json').read_bytes()).get('seconds',0)for i in history)
        answer['seconds']+=answer['archived_attempt_seconds']
        if answer['complete'] or monotonic()>=deadline or not parameter_engine.terminal_reason(state):
            parameter_attempt.save(out/'result.json',answer);return answer
        selected=state['selected_plan_index'];history.append(selected)
        parameter_attempt.save(history_path,history)
        selected=next((i for i in order if i not in history),None)
    answer=dict(kind='metric_component_cover',complete=False,bank=[],placements=[],admissible_body=False,
        reason='No completed finite metric component cover',attempted=len(history),
        seconds=sum(json.loads((out/'attempts'/('attempt-'+str(i))/'state.json').read_bytes()).get('seconds',0)for i in history),
        progress=['component_planning'if not history else 'component_alternatives'],
        vertex_order=sorted({v for f in faces for v in f}))
    if not state_path.exists():parameter_attempt.save(state_path,dict(schema='independent-component-pending-v1',
        complete=False,component_mode=True,reason=answer['reason']))
    parameter_attempt.save(out/'result.json',answer);return answer
