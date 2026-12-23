"""Discover executable fold constructions, measure their complete-domain covers, and continue the best."""
import json
from fractions import Fraction
from hashlib import sha256
from pathlib import Path
from time import monotonic
from . import panels,competition
from square.model import recognize
from square import search as square
from disk import engine as disk

PILOT_DEPTH=6
MAX_PANEL_CANDIDATES=8

def write(path,report):
    tmp=path.with_suffix('.writing');tmp.write_text(json.dumps(report,indent=2)+'\n');tmp.replace(path)

def plan(faces):
    candidates=[]
    models=list(recognize(faces))
    if models:
        m=models[0];d=square.describe(m)
        candidates.append(dict(family='panel angle and four-neighbor',construction=d,
                               equations=[d['first'],d['second']],matching_orientations=len(models)))
    seedplans=panels.plans(faces)
    seedplans=[q for q in seedplans if len(q.get('constraint_candidates',q['closing_equations']))>=2]
    def cost(q):
        rows=q.get('constraint_candidates',q['closing_equations'])
        return tuple(sorted((b['prior_spheres'] for b in rows))[:2]+[100,100])[:2]
    seedplans.sort(key=lambda q:(cost(q)[1],cost(q)[0],
                                 -len(q['reached_vertices']),q['signed_spheres']))
    for q in seedplans[:MAX_PANEL_CANDIDATES]:
        candidates.append(dict(family='shared regular panel',construction=q,equations=q.get('constraint_candidates',q['closing_equations'])[:2]))
    d=disk.plan(faces)
    if d:
        candidates.append(dict(family='physical hinges',construction=d,
                               equations='Compile and rank distinct unused distance requirements in the candidate schedules.'))
    return dict(candidates=candidates,shared_panel_charts_considered=len(seedplans),physical_schedules=d['candidate_schedules'] if d else 0,
                scope='Ranking never discards a possible realization. Each executable candidate must cover every required body.')

def prepare_generic(faces,candidates,out):
    indices=[i for i,p in enumerate(candidates) if p['family']=='shared regular panel']
    if not indices:return {}
    seeds=[candidates[i]['construction']['coordinates'] for i in indices]
    key,plans,fns=competition.build(faces,seeds,out/'generated')
    return {i:(fn,dict(input_faces_sha256=sha256(json.dumps(faces,separators=(',',':')).encode()).hexdigest(),kernel=key,seed=seed))
            for i,fn,seed in zip(indices,fns,seeds)}

def advance(input_path,out,workers,candidates,generic,i,depth,seconds):
    p=candidates[i];family=p['family'];where=out/f'candidate-{i}'
    if family=='shared regular panel':
        fn,ident=generic[i]
        r=competition.run(fn,where,ident,depth,workers,seconds)
        return dict(area=r['open_area'],cells=r['remaining'],words=None,depth=r['depth'],complete=r['complete'],seconds=sum(h['seconds'] for h in r['history']),frontier=r['frontier'])
    if family=='panel angle and four-neighbor':
        r=square.run(input_path,where,depth,workers,seconds,750000,automatic_circle=True);h=r['history'][-1]
        return dict(area=r['open_area'],cells=h['remaining_cells'],words=h['remaining_words'],depth=r['depth'],complete=r['complete_absence'],seconds=r['seconds'],frontier=r['file'])
    r=disk.solve(input_path,where,workers,seconds=seconds,depth=depth)
    if r.get('status')=='unsupported':
        return dict(area=1.,cells=None,words=None,depth=0,complete=False,seconds=0.,unsupported=r['reason'])
    status=json.loads((where/'run.json').read_bytes());h=status['history'][-1]
    return dict(area=float(Fraction(h['open_area'])),cells=h['cells'],words=h['words'],depth=h['depth'],
                untested_children=h.get('untested_children',0),complete=status['global_search_complete'],
                seconds=status['elapsed'],frontier=status['frontier'])

def solve(input_path,out,workers,selection,*,max_depth=28,seconds=None):
    begin=monotonic();out.mkdir(exist_ok=True,parents=True)
    faces=json.loads(input_path.read_bytes())['faces'];candidates=selection['candidates'];fprint=sha256(input_path.read_bytes()).hexdigest()
    generic=prepare_generic(faces,candidates,out)
    from .compatibility import solve as compare_diagonals
    joint=compare_diagonals(faces,candidates,generic,out,workers,max_depth=max_depth,
                            seconds=min(20.,seconds) if seconds else 20.)
    if joint:
        joint.update(input_sha256=fprint,seconds_this_call=monotonic()-begin)
        joint['evidence'].append('selector/result.json')
        write(out/'result.json',joint)
        return joint
    pilot_depth=min(PILOT_DEPTH,max_depth)
    file=out/'pilots.json';planhash=sha256(json.dumps(selection,sort_keys=True).encode()).hexdigest()
    if file.exists():
        results=json.loads(file.read_bytes())
        if results['input_sha256']!=fprint or results['plan_sha256']!=planhash:raise ValueError('Pilot inputs changed')
        trials=results['trials']
    else:
        trials=[]
        for i,p in enumerate(candidates):
            t=monotonic();s=advance(input_path,out,workers,candidates,generic,i,pilot_depth,60)
            rank=None
            if p['family']=='panel angle and four-neighbor':
                from .square_rank import witness
                rank=witness(faces)
            elif p['family']=='shared regular panel':
                from .panel_rank import witnesses
                rank=witnesses(faces,p['construction'],seconds=1.5)
                rank['status']='witness' if rank['witnesses'] else 'unwitnessed'
            elif p['family']=='physical hinges':
                native=out/f'candidate-{i}'/'equations.json'
                if native.is_file():
                    conditions=json.loads(native.read_bytes())['selected_closures']
                    w=conditions.get('regular_sheet_rank_witness')
                    rank=dict(status='witness' if w else 'unwitnessed',certificate=w,
                              selected_bars=conditions.get('normalized_input_pairs',conditions['input_labeled_pairs']))
            chosen=p['equations']
            if rank and p['family']=='shared regular panel' and rank.get('witnesses'):
                chosen=rank['witnesses'][0]['pair']
            if rank and p['family']=='physical hinges':
                chosen=rank['selected_bars']
            trials.append(dict(candidate=i,family=p['family'],selected_equations=chosen,pilot=s,rank=rank,
                               reached_lift_limit=p['construction'].get('reached_lift_limit',False),
                               wall_seconds=monotonic()-t))
            if s['complete']:break
        # True open area measures in different coordinate systems are a workload heuristic only.
        # A short successful pilot is decisive even if only a necessary fragment was tested.
        def score(trial):
            s=trial['pilot'];rank=trial.get('rank') or {}
            return (not s['complete'],s['depth']<pilot_depth,trial['reached_lift_limit'],s['area'],
                    rank.get('status')!='witness',trial['wall_seconds'],trial['candidate'])
        trials.sort(key=score)
        results=dict(input_sha256=fprint,plan_sha256=planhash,depth=pilot_depth,trials=trials,
                     score='Prefer completed covers, then trials that reached the comparison depth. Give charts without a truncated lifting schedule the first turn, then compare open area, differential evidence and time.')
        write(file,results)
    # An incorrect speed prediction cannot decide the classification. Give the
    # leading chart the first turn, then time-slice *all* remaining candidates.
    # Native calls can finish their current level past a soft wall limit.
    attempts=[];empty=False;accepted=None;active=[];latest={};spent={}
    for t in trials:
        i=t['candidate'];latest[i]=t['pilot'];spent[i]=0.
        if t['pilot']['complete']:
            accepted=i;empty=True
            attempts.append(dict(candidate=i,family=t['family'],round=0,**t['pilot']))
            break
        if 'unsupported' not in t['pilot']:active.append(t)
    round_number=0
    while active and not empty:
        round_number+=1;next_round=[]
        for t in active:
            i=t['candidate'];family=t['family'];old=latest[i]
            cap=(150. if family=='panel angle and four-neighbor' else 45.) if seconds is None else seconds
            if (old['depth']>=max_depth and not old.get('untested_children')) or (cap and spent[i]>=cap):continue
            allotment=min(16.*2**min(round_number-1,8),cap-spent[i]) if cap else 16.*2**min(round_number-1,8)
            print(f"Trying {family}, pilot open area {t['pilot']['area']:.3%}, round {round_number}.",flush=True)
            started=monotonic()
            s=advance(input_path,out,workers,candidates,generic,i,max_depth,allotment)
            elapsed=monotonic()-started;spent[i]+=elapsed;latest[i]=s
            attempts.append(dict(candidate=i,family=family,round=round_number,wall_seconds=elapsed,**s))
            if s['complete']:
                accepted=i;empty=True;break
            progressed=s['depth']>old['depth'] or s.get('untested_children',0)<old.get('untested_children',0)
            if progressed and (s['depth']<max_depth or s.get('untested_children')) and (not cap or spent[i]<cap):
                next_round.append(t)
        active=next_round
    winner=accepted if empty else next((t['candidate'] for t in trials if 'unsupported' not in t['pilot']),None)
    result=dict(route='discovered fold closures',complete=empty,status='empty' if empty else 'open',global_search_complete=empty,
                accepted_count=0 if empty else None,realizations=[],input_sha256=fprint,pending=0 if empty else latest[winner]['cells'] if winner is not None else None,
                reason='Every signed placement was excluded on a complete fold domain.' if empty else 'Possible placements remain; the current fold bounds do not establish a total.',
                selected_candidate=winner,
                attempts=attempts,seconds_this_call=monotonic()-begin,evidence=['selector/pilots.json','selector/result.json'])
    if winner is not None:
        i=winner;source=out/f'candidate-{i}'/'run.json'
        choice=next(t for t in trials if t['candidate']==i)
        if source.is_file():
            result['selected_frontier_ledger_sha256']=sha256(source.read_bytes()).hexdigest()
            result['evidence'].append(f'selector/candidate-{i}/run.json')
        result['selected_equations']=choice['selected_equations']
        write(out/'choice.json',dict(input_sha256=fprint,model=candidates[i]['construction'],
              equations=choice['selected_equations'],differential=choice.get('rank'),
              pilot=choice['pilot'],complete=empty,whole_domain_attempt=latest[i]))
        result['evidence'].append('selector/choice.json')
    write(out/'result.json',result);return result
