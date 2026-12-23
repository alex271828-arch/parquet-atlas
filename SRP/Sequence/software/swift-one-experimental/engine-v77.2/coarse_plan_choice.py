"""Bounded, resumable cost probes; never a geometric classification receipt.

Every probe grid covers both closed projective charts. Unfinished probes count
as unresolved. The chosen construction is still run on its entire original
seed/sign/parameter domain; every alternative remains in the original order.
"""
from copy import deepcopy
from hashlib import sha256
import json
import math
from pathlib import Path
from time import monotonic
import interval_selection as I
from parameter_attempt import save

SCHEMA='coarse-plan-choice-v1'
DEPTH=6
CELL_NODES=128
TOTAL_SECONDS=60.0
PLAN_SECONDS=10.0
MIN_DEPENDENCY=10
CELL_COUNT=2*(1<<DEPTH)


def _profile(record):
    m=record['metrics'];first=m.get('first_original_constraint')
    if first is None:return None
    return (m['finite_binary_steps'],first['sphere_depth'],
            m['max_sphere_dependency_depth'],first['stage'])


def shortlist(base,pool,seed_labels=None):
    """Existing cost profiles only; ineligible plans remain in the full order."""
    order=base['ordered_indices']
    if seed_labels is not None or not order:return []
    records={r['candidate_index']:r for r in base['records']}
    def eligible(index):
        record=records[index];m=record['metrics'];candidate=pool['plans'][index]
        return (record['compatible_seed_labels'] and m.get('full_tail') is True
            and not m.get('external_prefix_metadata_only') and not m.get('partial_fallback')
            and not candidate['seed']['steps'] and _profile(record) is not None)
    incumbent=order[0]
    if not eligible(incumbent) or records[incumbent]['metrics']['max_sphere_dependency_depth']<MIN_DEPENDENCY:return []
    profiles={}
    for index in sorted(order):
        if eligible(index):profiles.setdefault(_profile(records[index]),index)
    frontier=[key for key in profiles if not any(
        all(x<=y for x,y in zip(other,key)) and any(x<y for x,y in zip(other,key))
        for other in profiles)]
    result=list(dict.fromkeys([incumbent]+sorted(profiles[key]for key in frontier)))
    return result if len(result)>1 else []


def grid():
    """Breadth-spaced order, but the grid itself includes every cell and zero."""
    from fractions import Fraction
    n=1<<DEPTH
    for k in (int(format(i,'0'+str(DEPTH)+'b')[::-1],2)for i in range(n)):
        lo=Fraction(-1)+Fraction(2*k,n);hi=lo+Fraction(2,n)
        for prefix,chart in (('D','direct'),('R','reciprocal')):
            yield prefix+format(k,'0'+str(DEPTH)+'b'),chart,[str(lo),str(hi)]


def identity(faces,pool,base,binding,seed_labels=None):
    here=Path(__file__).resolve().parent
    for name,module in (('interval_selection.py',I),):
        if Path(module.__file__).resolve()!=here/name:raise ValueError('Foreign coarse selector dependency')
    source=sha256(Path(__file__).read_bytes()).hexdigest()
    if binding.get('interval_full_cover')is not True or binding.get('source',{}).get(Path(__file__).name)!=source:
        raise ValueError('Changed coarse selector source binding')
    return dict(schema=SCHEMA,caller=binding,faces_sha256=I.face_digest(faces),pool_sha256=I.digest(pool),
        base_selection_sha256=I.digest(base),seed_labels=sorted(seed_labels)if seed_labels is not None else None,
        depth=DEPTH,cell_nodes=CELL_NODES,total_seconds=TOTAL_SECONDS,plan_seconds=PLAN_SECONDS,
        min_dependency=MIN_DEPENDENCY,shortlist=shortlist(base,pool,seed_labels))


def statistics(row):
    finished=[c for c in row['cells'].values()if not c.get('interrupted',False)]
    excluded=sum(c['status']=='excluded'for c in finished)
    missing=CELL_COUNT-len(finished)
    nodes=sum(c['nodes']for c in row['cells'].values())
    return dict(index=row['index'],visited=len(finished),excluded=excluded,
        unresolved=CELL_COUNT-excluded,missing=missing,nodes=nodes,
        # A missing probe is not optimistically scored as zero work.
        cost_nodes=nodes+missing*CELL_NODES,seconds=row['seconds'],complete=row['complete'],
        reason=row.get('reason'))


def _score(row,base_order):
    return row['unresolved'],row['cost_nodes'],base_order.index(row['index'])


def validate_state(state,expected):
    if state.get('schema')!=SCHEMA or state.get('binding')!=expected:raise ValueError('Changed coarse pilot input/source/pool binding')
    if state.get('phase')not in('running','complete') or not isinstance(state.get('seconds'),(int,float)) or not math.isfinite(state['seconds']) or state['seconds']<0:raise ValueError('Invalid coarse pilot phase/time')
    if [r.get('index')for r in state['rows']]!=expected['shortlist']:raise ValueError('Changed coarse pilot candidate list')
    keys={key for key,_,_ in grid()}
    for row in state['rows']:
        if type(row.get('complete'))is not bool or not isinstance(row.get('seconds'),(int,float)) or not math.isfinite(row['seconds']) or row['seconds']<0:raise ValueError('Invalid coarse candidate time/status')
        if not set(row['cells'])<=keys:raise ValueError('Unknown coarse probe cell')
        for cell in row['cells'].values():
            if (cell.get('status')not in('excluded','pending')or type(cell.get('nodes'))is not int or cell['nodes']<0
                or type(cell.get('interrupted',False))is not bool or cell.get('interrupted',False)and cell['status']!='pending'):
                raise ValueError('Invalid coarse cost probe; interrupted work cannot exclude')
    if state['phase']=='complete'and not all(r['complete']for r in state['rows']):raise ValueError('Published pilot retains unfinished candidate decisions')


def validate_final(selection,faces,pool,binding,seed_labels=None):
    """Cheap receipt consistency; no interval evaluation or proof replay."""
    choice=selection.get('coarse_choice')
    if choice is None:return
    base=deepcopy(selection);base.pop('coarse_choice');base['ordered_indices']=choice['base_order'];base['selected_index']=choice['base_order'][0]
    expected=identity(faces,pool,base,binding,seed_labels)
    if choice.get('binding')!=expected or choice.get('schema')!=SCHEMA or choice.get('cost_only')is not True:raise ValueError('Changed completed coarse choice')
    rows=choice['rows']
    if [r['index']for r in rows]!=expected['shortlist']or any(r.get('complete')is not True for r in rows):raise ValueError('Invalid completed coarse candidate summary')
    for r in rows:
        if not (all(type(r[k])is int and r[k]>=0 for k in ('excluded','visited','missing','unresolved','cost_nodes','nodes'))
                and 0<=r['excluded']<=r['visited']<=CELL_COUNT and r['missing']==CELL_COUNT-r['visited']
                and r['unresolved']==CELL_COUNT-r['excluded']and r['cost_nodes']==r['nodes']+r['missing']*CELL_NODES):
            raise ValueError('Invalid coarse unresolved-cell accounting')
    winner=min(rows,key=lambda r:_score(r,base['ordered_indices']))['index']
    order=[winner]+[i for i in base['ordered_indices']if i!=winner]
    if choice.get('winner')!=winner or selection['ordered_indices']!=order or selection['selected_index']!=winner:raise ValueError('Coarse choice removed or changed an original candidate')


def choose(faces,pool,base,out,deadline,*,binding,seed_labels=None):
    """Return a finalized cost order, or (None, progress) on outer deadline.

    Completed cells are durable individually. A killed in-flight cell can be
    retried; no previously completed probe or final order is restarted.
    """
    indices=shortlist(base,pool,seed_labels)
    if not indices:return base,None
    expected=identity(faces,pool,base,binding,seed_labels);path=Path(out)/'coarse-plan-pilot.json'
    if path.exists():state=json.loads(path.read_bytes());validate_state(state,expected)
    else:
        state=dict(schema=SCHEMA,binding=expected,phase='running',seconds=0.0,
            rows=[dict(index=i,cells={},seconds=0.0,complete=False)for i in indices])
        save(path,state)
    began=monotonic();last=began;active=None;pending_progress=None
    def commit():
        nonlocal last
        now=monotonic();delta=max(0.0,now-last);state['seconds']+=delta
        if active is not None:active['seconds']+=delta
        save(path,state);last=now
    def pending():
        nonlocal pending_progress
        pending_progress=dict(schema=SCHEMA,phase='coarse_plan_choice',seconds=state['seconds'],
            completed_candidates=sum(r['complete']for r in state['rows']),candidate_count=len(indices),
            completed_cells=sum(statistics(r)['visited']for r in state['rows']),state_sha256=sha256(path.read_bytes()).hexdigest())
        return None,pending_progress
    def finish():
        rows=[statistics(row)for row in state['rows']]
        winner=min(rows,key=lambda r:_score(r,base['ordered_indices']))['index']
        answer=deepcopy(base);answer['ordered_indices']=[winner]+[i for i in base['ordered_indices']if i!=winner];answer['selected_index']=winner
        answer['coarse_choice']=dict(schema=SCHEMA,binding=expected,base_order=base['ordered_indices'],winner=winner,
            rows=rows,seconds=state['seconds'],state_sha256=sha256(path.read_bytes()).hexdigest(),cost_only=True,
            scope='Cost choice only. Every original candidate, seed, real sign and full parameter chart remains.')
        validate_final(answer,faces,pool,binding,seed_labels)
        return answer,None
    if state['phase']=='complete':return finish()
    # Import only on the eligible ordinary, elementary-seed path.
    import runtime
    import symbolic_plan as SL
    import precompile_interval as C
    here=Path(__file__).resolve().parent
    for name,module in (('runtime.py',runtime),('symbolic_plan.py',SL),('precompile_interval.py',C)):
        if Path(module.__file__).resolve()!=here/name:raise ValueError('Foreign coarse geometry dependency')
    try:
        for row in state['rows']:
            if row['complete']:continue
            active=row
            commit()
            if monotonic()>=deadline-0.05:return pending()
            if state['seconds']>=TOTAL_SECONDS:
                row.update(complete=True,reason='total pilot cost cap');continue
            if row['seconds']>=PLAN_SECONDS:
                row.update(complete=True,reason='candidate pilot cost cap');continue
            candidate=pool['plans'][row['index']]
            if candidate['seed']['steps']:raise ValueError('Coarse geometry requires an elementary finite seed')
            local_deadline=min(deadline-0.05,monotonic()+TOTAL_SECONDS-state['seconds'],monotonic()+PLAN_SECONDS-row['seconds'])
            try:
                plan=SL.lower(faces,candidate);seed=runtime.initial(faces,plan['base'])
                prepared=C.prepare(faces,plan,seed,local_deadline,runtime=runtime,
                    binding=dict(coarse_choice=expected,candidate_index=row['index']),precision=192,
                    height_options=dict(epsilon='1/100',parts=2,max_lifts=1,require_zero=True))
                commit()
                for key,chart,endpoints in grid():
                    if key in row['cells']and not row['cells'][key].get('interrupted',False):continue
                    if monotonic()>=local_deadline:break
                    ans=C.evaluate_cell(prepared,chart,endpoints,local_deadline,max_nodes=CELL_NODES)
                    interrupted=ans.get('interrupted')is True or str(ans.get('reason','')).startswith('TimeoutError:')
                    if ans['status']not in('excluded','pending')or interrupted and ans['status']!='pending':raise ValueError('Invalid probe result')
                    row['cells'][key]=dict(status=ans['status'],nodes=ans['nodes'],reason=ans['reason'],interrupted=interrupted)
                    commit()
                    if interrupted:break
            except (TimeoutError,ArithmeticError)as error:
                # Arithmetic failure is only unavailable cost information, never
                # an exclusion. Input/source/binding errors are not swallowed.
                row['last_error']=type(error).__name__+': '+str(error);commit()
                if not isinstance(error,TimeoutError):row.update(complete=True,reason='cost probe unavailable')
            if statistics(row)['visited']==CELL_COUNT:row.update(complete=True,reason='entire coarse grid evaluated')
            elif row['seconds']>=PLAN_SECONDS-0.01:row.update(complete=True,reason='candidate pilot cost cap')
            elif state['seconds']>=TOTAL_SECONDS-0.01:row.update(complete=True,reason='total pilot cost cap')
            commit()
            if not row['complete']:
                if monotonic()>=deadline-0.06:return pending()
                # A local arithmetic timeout can occur just before its cap.
                # It is a completed cost decision, not a repeated full probe.
                row.update(complete=True,reason='candidate probe deadline')
            active=None
        state['phase']='complete';commit();validate_state(state,expected)
    finally:
        # Normal Python interruption retains completed cells and elapsed cost.
        commit()
        if pending_progress is not None:
            pending_progress.update(seconds=state['seconds'],state_sha256=sha256(path.read_bytes()).hexdigest())
    return finish()
