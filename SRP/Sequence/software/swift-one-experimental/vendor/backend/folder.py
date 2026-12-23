"""Discover and race intrinsic equation systems for properly embedded star-shaped SRPs."""
import argparse
import fcntl
import hashlib
import math
import os
from pathlib import Path
import signal
import secrets
import subprocess
import sys
from time import monotonic, sleep

from reference import (HERE, SOFTWARE, EQUIVALENCE, LIST_SCOPE, normalized, read, report,
                       save, software_identity)


from receipts import load_lane
from listed_metrics import reconcile
from completion_eligibility import eligible_charts
from continuation_policy import decide as continuation_decision


def live_members(pgid):
    """Owned, non-zombie processes of this solver job (including grandchildren)."""
    rows=subprocess.check_output(['/bin/ps','-axo','pid=,pgid=,uid=,stat='],text=True)
    return [int(pid) for line in rows.splitlines() if line.strip()
            for pid,group,uid,state in [line.split()]
            if int(group)==pgid and int(uid)==os.getuid() and 'Z' not in state]


def signal_group(proc,sig):
    proc.poll()
    try:os.killpg(proc.pid,sig)
    except ProcessLookupError:return
    except PermissionError:
        # Darwin can report EPERM for an exiting process group. Never
        # mistake a zombie for a live job, or leave other owned members.
        for pid in live_members(proc.pid):
            try:os.kill(pid,sig)
            except ProcessLookupError:pass
            except PermissionError:
                if pid in live_members(proc.pid):raise


def stop_group(proc,paused=False):
    signal_group(proc,signal.SIGTERM)
    if paused:signal_group(proc,signal.SIGCONT)
    try:proc.wait(timeout=1)
    except subprocess.TimeoutExpired:
        signal_group(proc,signal.SIGKILL)
        proc.wait()
    # An exited launcher may have descendants still computing.
    if live_members(proc.pid):signal_group(proc,signal.SIGKILL)


CLASSICAL_HEAD_START=60.

def recognized_classical(faces):
    from selection.panels import seeds
    from selection.compatibility import shared_diagonals
    from general_routes import finite_plan
    from contact_engine import supports
    from square.model import recognize as square_models
    plans=[dict(construction=dict(coordinates=s)) for s in seeds(faces)]
    if (shared_diagonals(faces,plans,range(len(plans))) or finite_plan(faces) is not None
            or next(iter(square_models(faces)),None) is not None or supports(faces)):
        return True
    previous=sys.path[:]
    try:
        sys.path.insert(0,str(SOFTWARE/'regular-face-star-realizer-v16.3.3'))
        from star_geometry.ring_shape import recognize
        return recognize(faces) is not None
    finally:
        sys.path[:]=previous

def classical_pool(names,allocated,n,age,grace,incumbent='classical'):
    """Protect wall-timed classical refinement and give every live job a turn."""
    if not names:return set()
    if incumbent in names:
        other=[name for name in names if name!=incumbent]
        if age<grace or not other:return {incumbent}
        elapsed=age-grace
        # First give the other producers eight seconds, then let the
        # classical job finish an uninterrupted 28s full-pool quantum.
        phase=elapsed%36
        if phase>=8:return {incumbent}
        k=(int(elapsed//36)*4+int(phase//2))%len(other)
        names=other
    else:k=int(age//2)%len(names)
    allowed=set()
    for name in names[k:]+names[:k]:
        if allocated[name]<=n:
            n-=allocated[name];allowed.add(name)
    return allowed


def contact_trial_seconds(history):
    """Budget the next trial from changes in the contact chart's own signed frontier."""
    levels=[r for r in history[-2:] if r.get('parent_words') and r['depth']>=4]
    if len(levels)==2:
        if all(r['words']<r['parent_words'] for r in levels):return 24
        if all(r['words']>=r['parent_words'] for r in levels):return 8
    return 16


def overlap_pool(names,allocated,n,age,contact_seconds,serial_strip):
    """Give both eligible constructions and every other method a bounded turn."""
    allowed=set()
    if 'classical' in names:
        if serial_strip and n>1:
            # The representative strip's wall-timed native traversal uses one core.
            allowed.add('classical')
            n-=1
        else:
            phase=age%96
            if phase<64 or len(names)==1:return {'classical'}
            age=phase-64+32*int(age//96)
    others=[name for name in names if name not in ('classical','contact')]
    if 'contact' in names and (age%32<contact_seconds or not others):
        allowed.add('contact')
        n-=allocated['contact']
    if others:
        k=int(age//2)%len(others)
        for name in others[k:]+others[:k]:
            if allocated[name]<=n:
                allowed.add(name)
                n-=allocated[name]
    return allowed


def independent_charts(out):
    """Retrieve comparable deep.pilot scores already measured by the two planners."""
    deep=out/'classical/extended';focus=out/'focus'
    needed=[deep/'selection.json',deep/'plan.json',focus/'nomination.json',focus/'primary.json']
    if not (deep/'run.json').is_file() or any(not p.is_file() for p in needed):return None
    selector,wide,nom,other=map(read,needed)
    same=(wide['face_ids']==other['face_ids'] and wide['schedule']==other['schedule'] and
          wide.get('extension')==other.get('extension'))
    if same or selector['faces_sha256']!=nom['input_sha256']:return {}
    records=nom['stats']
    a=next((row for row in selector.get('results',[]) if row.get('proposal')==selector.get('selected')),None)
    b=next((row for row in records['pilot_table'] if row['id']==records['winner']),None)
    if not a or not b or 'height_estimated_work' not in a or 'estimated_work' not in a or 'refined_work' not in b or 'coarse_work' not in b:return {}
    values=[a['estimated_work'],a['height_estimated_work'],b['coarse_work'],b['refined_work']]
    if not all(isinstance(x,(float,int)) and math.isfinite(x) and x>0 for x in values):return {}
    return dict(classical=max(values[:2]),focus=max(values[2:]))

def frontier_ratios(out):
    """Only compare fully tested levels in the same numerical regime."""
    focus=out/'focus';cursor=focus/'allocation.json';index=0
    if cursor.is_file():
        count=len(read(focus/'nomination.json')['proposals'])
        if not count:return []
        index=read(cursor)['index']%count
    paths=[out/'classical/extended/run.json',focus/('chart' if not index else 'chart-'+str(index))/'run.json']
    if any(not p.is_file() for p in paths):return []
    a,b=({h['depth']:h for h in read(p)['history']
          if h['depth']>=8 and not h.get('untested_children')} for p in paths)
    shared=[d for d in sorted(a.keys()&b.keys()) if a[d].get('inner_depth') in (4,7) and a[d]['inner_depth']==b[d].get('inner_depth')]
    return [a[d]['cells']/max(1,b[d]['cells']) for d in shared[-2:]]

def trial_pool(names,allocated,n,age,ratios):
    """A 32s cycle reserves at least 8s each for the challenger and discovery."""
    width=16
    if len(ratios)==2:
        if max(ratios)<=.8:width=24
        elif min(ratios)>=1.25:width=8
    others=[name for name in names if name!='classical']
    phase=age%32
    if phase<width or not others:return {'classical'}
    k=int(age//2)%len(others);allowed=set()
    for name in others[k:]+others[:k]:
        if allocated[name]<=n:
            n-=allocated[name];allowed.add(name)
    return allowed

def supervise(a,out,source,labels,start):
    lanes=['reflection','classical','equations','intrinsic']
    lanes.insert(1,'focus')
    from selection.dual_star import candidates
    from island_growth import plan as plan_island
    from regional import plan as plan_regional
    from trivalent_plan import plan as trivalent_plan
    faces=read(source)['faces']
    from disk.reflection_support import eligible as reflection_eligible
    if not reflection_eligible(faces):lanes.remove('reflection')
    first=None
    if next(candidates(faces),None) is not None:
        lanes.insert(1,'dual-star');first='dual-star'
    elif recognized_classical(faces):first='classical'
    island=plan_island(faces)
    if island is not None:
        lanes.insert(0,'island')
        directory=out/'island'
        directory.mkdir(exist_ok=True)
        plan_path=directory/'plan.json'
        if plan_path.exists() and read(plan_path)!=island:
            raise ValueError('The finite island plan differs from the saved construction')
        save(plan_path,island)
        # A small finite construction can list bodies as well as exclude them.
        # Let a cheap existing exclusion go first on a high-branch construction.
        if first is None or island['sphere_count']<=2:
            first='island'
    regional=plan_regional(faces)
    if regional is not None:
        lanes.insert(0,'regional')
        directory=out/'regional'
        directory.mkdir(exist_ok=True)
        plan_path=directory/'plan.json'
        if plan_path.exists() and read(plan_path)!=regional:
            raise ValueError('Regional seed differs from the saved input-derived seed')
        save(plan_path,regional)
        if island is None or island['sphere_count']>2:
            first='regional'
    trivalent=trivalent_plan(faces)
    if trivalent is not None:
        lanes.insert(0,'trivalent')
        directory=out/'trivalent'
        directory.mkdir(exist_ok=True)
        path=directory/'plan.json'
        if path.exists() and read(path)!=trivalent:
            raise ValueError('The trivalent construction differs from the saved plan')
        save(path,trivalent)
        if trivalent['word_count']<=64 or first is None:
            first='trivalent'

    if trivalent is None and island is None and regional is None:
        from rigid_region import plan as region_plan
        if region_plan(faces) is not None:
            lanes.insert(0,'rigid-region')
            if first is None:first='rigid-region'

    # A new reduced cover owns its domain; it never reinterprets an old
    # frontier. Give its first bounded pass priority over generic discovery.
    reflection_first='reflection' in lanes and first is None and not (out/'reflection/result.json').exists()
    if reflection_first:first='reflection'

    active={};finished=set();paused=set(); failures={};lifecycle={}
    report_prior=read(out/'result.json').get('elapsed_search_seconds',0.) if (out/'result.json').exists() else 0.
    next_finish=a.finish_interval if a.finish_interval else float('inf')
    terminal_complete=False
    completion_marker=out/'completion-ready'
    seen_marker=None
    launches={}
    completion_checks=0
    winner=None;candidate_results={};cache={}
    stamp=out/'portfolio.json'
    prior_elapsed=read(stamp).get('cumulative_seconds',0.) if stamp.exists() else 0.
    pilots_at=read(stamp).get('classical_pilots_at') if stamp.exists() else None
    classical_plan=None
    overlap_started=read(stamp).get('overlap_started') if stamp.exists() else None
    serial_strip=False
    contact_seconds=16
    last_contact_stamp=None
    competitors=None;trial_at=None;ratios=[];next_compare=0.
    token=secrets.token_hex(8)
    grant=out/'classical/extended/.workers.json'
    n=a.workers
    # Each live lane runs at least one worker. When there are more lanes
    # than cores, rotate whole process groups fairly, without losing solver state.
    allocated={name:1 for name in lanes}
    allocated['focus']=max(1,n//2)
    if first=='classical':
        allocated[first]=n
        allocated['focus']=max(1,n-2)
    elif first and first not in ('island','regional','trivalent'):allocated[first]=max(1,min(n-allocated['focus'],2))

    def launch(name):
        d=out/name;d.mkdir(exist_ok=True)
        base=[sys.executable,'-B']
        if name=='classical':
            cmd=base+[str(HERE/'reference.py'),'--input',str(source),'--out',str(d),'--workers',str(allocated[name])]
            for field in ('general_seconds','general_depth','general_cells','general_candidates','selector_depth','selector_seconds'):
                if getattr(a,field) is not None:cmd+=['--'+field.replace('_','-'),str(getattr(a,field))]
            if (d/'manifest.json').exists():cmd+=['--resume']
            if a.cartesian:cmd+=['--cartesian']
        elif name=='equations':cmd=base+[str(HERE/'disk/pursuit.py'),str(source),str(d),'--workers',str(allocated[name])]
        elif name=='focus':cmd=base+[str(HERE/'disk/focus.py'),str(source),str(d),'--workers',str(allocated[name])]
        elif name=='reflection':cmd=base+[str(HERE/'disk/reflection.py'),str(source),str(d),'--workers',str(allocated[name])]
        elif name=='intrinsic':cmd=base+[str(HERE/'fold_exact.py'),'--input',str(source),'--out',str(d),'--seconds','0']
        elif name=='island':cmd=base+[str(HERE/'run_island.py'),str(source),str(d)]
        elif name=='regional':cmd=base+[str(HERE/'regional.py'),str(source),str(d)]
        elif name=='rigid-region':cmd=base+[str(HERE/'rigid_region.py'),str(source),str(d),'--workers',str(allocated[name]),'--max-cells',str(a.rigid_region_cells)]
        elif name=='trivalent':cmd=base+[str(HERE/'trivalent.py'),str(source),str(d)]
        elif name=='contact':cmd=base+[str(HERE/'run_contact.py'),str(source),str(d),'--workers',str(allocated[name])]
        else:cmd=base+[str(HERE/'selection/dual_star.py'),'--input',str(source),'--out',str(d),'--workers',str(allocated[name])]
        with (out/(name+'.log')).open('a') as log:
            env=os.environ.copy()
            if a.finish_interval and name in ('focus','equations'):
                env['SRP_COMPLETION_MARKER']=str(completion_marker)
            if name=='regional':env['SRP_REGIONAL_JOB']='1'
            if first is None and name=='classical' and n>1:
                env.update(SRP_NATIVE_GRANT=str(grant),SRP_NATIVE_TOKEN=token,SRP_NATIVE_MAX=str(n))
            active[name]=subprocess.Popen(cmd,stdout=log,stderr=subprocess.STDOUT,start_new_session=True,env=env)
            launches[name]=launches.get(name,0)+1
    def lane(name,*,fresh=False):
        # Atomic producer updates change these file identities. Always do a
        # fresh integrity check when deciding on the final public listing.
        files=['result.json']
        if name=='intrinsic':files+=['state.json']
        if name in ('classical','island','regional','contact','trivalent'):files+=['realizations.json']
        if name=='regional':files+=['work/candidate-000/checkpoint.json']
        if name=='trivalent':files+=['coverage.json']
        def marker(path):
            try:v=path.stat()
            except FileNotFoundError:return None
            return v.st_ino,v.st_size,v.st_mtime_ns
        signature=tuple(marker(out/name/f) for f in files)
        if fresh or name not in cache or cache[name][0]!=signature:
            cache[name]=(signature,load_lane(out,name))
        return cache[name][1]
    last_snapshot=-10.
    print('Searching with '+', '.join(lanes)+'. Progress is saved in portfolio.json.',flush=True)
    def snapshot(winner_lane=None):
        progress={}
        for lane in ('reflection','focus','equations'):
            item=read(out/lane/'result.json') if (out/lane/'result.json').exists() else None
            if item:progress[lane]={k:item[k] for k in ('turn','proposals','candidate','depth','remaining','branching') if k in item}
        save(stamp,dict(lanes=lanes,finished=sorted(finished),active=list(active),errors=failures,
                        seconds=monotonic()-start,cumulative_seconds=prior_elapsed+monotonic()-start,
                        workers=allocated,launches=launches,lifecycle=lifecycle,completion_checks=completion_checks,first_test=first,classical_pilots_at=pilots_at,
                        overlap_started=overlap_started,contact_trial_seconds=contact_seconds if 'contact' in lanes else None,
                        chart_trial=dict(scores=competitors,started=trial_at,relative_frontiers=ratios),
                        progress=progress,winner_lane=winner_lane,
                        winner=candidate_results[winner_lane].get('route',winner_lane) if winner_lane else None))
    try:
        while True:
            elapsed=monotonic()-start
            route=out/'classical/plan.json'
            if classical_plan is None and route.is_file():
                classical_plan=read(route)
                if classical_plan.get('contact_alternative'):
                    from reference import representative_strip_overlap
                    serial_strip=representative_strip_overlap(classical_plan) and not a.cartesian
                    if serial_strip:allocated['classical']=1
                    lanes.append('contact')
                    allocated['contact']=n-1 if serial_strip and n>1 else n
                    if overlap_started is None:overlap_started=prior_elapsed+elapsed
                    print('Both structural and contact folds are eligible; each keeps its own frontier.',flush=True)
            for name in lanes:
                r=lane(name)
                if r and r['complete']:
                    winner=name
                    break
                proc=active.get(name)
                if proc is not None and proc.poll() is not None:
                    rc=proc.returncode;stop_group(proc,name in paused);del active[name];paused.discard(name)
                    # The producer can commit its final stop reason between the
                    # earlier read and process exit. Classify that final record.
                    r=lane(name,fresh=True)
                    decision=continuation_decision(name,rc,r)
                    lifecycle[name]=dict(action=decision.action,reason=decision.reason)
                    if decision.action=='finish':
                        winner=name;break
                    if decision.action=='error':failures[name]=f'exit {rc}; see {name}.log'
                    if decision.action!='resume':finished.add(name)
            if winner is not None:break
            if a.seconds and elapsed>=a.seconds:break
            mark=completion_marker.stat().st_mtime_ns if a.finish_interval and completion_marker.exists() else None
            completion_due=elapsed>=next_finish or mark!=seen_marker
            if completion_due:
                seen_marker=mark
                # No worker pause or snapshot when the finisher supports no chart.
                completion_due=bool(eligible_charts(out,len(labels)))
                if not completion_due:next_finish=monotonic()-start+a.finish_interval
            if completion_due:
                # Freeze producers while committing a consistent completion input.
                # Keep their processes alive: an unfinished exact query is not a checkpoint.
                for name,proc in active.items():
                    if name not in paused:
                        signal_group(proc,signal.SIGSTOP);paused.add(name)
                snapshot()
                rows={name:r for name in lanes if (r:=lane(name,fresh=True))}
                report(out,labels,dict(route='automatic equation search',global_search_complete=False,
                       realizations=reconcile(rows,None,len(labels)),reason='Periodic completion check',
                       pending='Retained solver processes and frontiers',evidence=['portfolio.json']),start,previous_elapsed=report_prior)
                sys.path.insert(0,str(HERE/'batch'))
                from finish_fold_cells import finish
                terminal_complete=finish(out,a.input.resolve())['global_search_complete']
                completion_checks+=1
                next_finish=monotonic()-start+a.finish_interval
                if terminal_complete:break

            if first=='classical' or 'contact' in lanes:
                names=[name for name in lanes if name not in finished]
                if not names:break
                age=elapsed+prior_elapsed;grace=CLASSICAL_HEAD_START
                if classical_plan and classical_plan['route']=='fold portfolio':
                    # The incumbent's first native pass has a 16s clock.
                    # Protect a complete pass after comparison pilots.
                    if pilots_at is None and (out/'classical/selector/pilots.json').is_file():
                        pilots_at=age
                    grace=min(120.,max(grace,pilots_at+24.)) if pilots_at is not None else 120.
                if 'contact' in lanes:
                    checkpoint=out/'contact/contact/run.json'
                    if checkpoint.is_file():
                        mtime=checkpoint.stat().st_mtime_ns
                        if mtime!=last_contact_stamp:
                            contact_seconds=contact_trial_seconds(read(checkpoint)['history'])
                            last_contact_stamp=mtime
                    allowed=overlap_pool(names,allocated,n,age-overlap_started,contact_seconds,serial_strip)
                else:allowed=classical_pool(names,allocated,n,age,grace)
                # Release capacity before starting or resuming any other job.
                for name in active:
                    if name not in allowed and name not in paused:
                        signal_group(active[name],signal.SIGSTOP);paused.add(name)
                for name in names:
                    if name not in allowed:continue
                    if name not in active:launch(name)
                    elif name in paused:
                        signal_group(active[name],signal.SIGCONT);paused.remove(name)
                if elapsed-last_snapshot>=3:
                    snapshot();last_snapshot=elapsed
                sleep(.12);continue
            if first is None and n>1 and 'classical' in active and elapsed>=next_compare:
                next_compare=elapsed+2.
                if competitors is None:competitors=independent_charts(out)
                if competitors:
                    ratios=frontier_ratios(out)
                    faster=len(ratios)==2 and max(ratios)<=.8
                    if trial_at is None and (competitors['classical']<=.9*competitors['focus'] or faster):
                        trial_at=elapsed;allocated['classical']=n
            if trial_at is not None and 'classical' in active:
                names=[name for name in lanes if name not in finished]
                allowed=trial_pool(names,allocated,n,elapsed-trial_at,ratios)
                for name in active:
                    if name not in allowed and name not in paused:
                        signal_group(active[name],signal.SIGSTOP);paused.add(name)
                # The grant changes only this ongoing native chart. Every
                # future lease with classical active reserves its whole pool.
                if 'classical' in allowed and not (grant.exists() and read(grant).get('token')==token):
                    save(grant,dict(token=token,workers=n))
                for name in names:
                    if name not in allowed:continue
                    if name not in active:launch(name)
                    elif name in paused:
                        signal_group(active[name],signal.SIGCONT);paused.remove(name)
                if elapsed-last_snapshot>=3:snapshot();last_snapshot=elapsed
                sleep(.12);continue
            for name in lanes:
                if name in active or name in finished:continue
                spare_island=(name=='island' and first=='dual-star' and allocated[first]<n)
                head_start = CLASSICAL_HEAD_START if first in ('regional','trivalent') else 30. if first=='reflection' else 15.
                priority_age=elapsed if first=='reflection' else prior_elapsed+elapsed
                if first and first not in finished and name!=first and priority_age<head_start and not spare_island:continue
                if name=='intrinsic' and len(faces)>12 and elapsed+prior_elapsed<min(60,len(faces)) and active:continue
                launch(name)
            if not active and set(lanes)<=finished:break
            names=[name for name in lanes if name in active]
            if n==1 and first in ('regional','trivalent') and first in names:
                allowed=classical_pool(names,allocated,n,elapsed+prior_elapsed,60.,first)
                for name in names:
                    pause=name not in allowed
                    if pause!=(name in paused):
                        signal_group(active[name],signal.SIGSTOP if pause else signal.SIGCONT)
                        if pause:paused.add(name)
                        else:paused.discard(name)
                if elapsed-last_snapshot>=3:snapshot();last_snapshot=elapsed
                sleep(.12);continue
            # Reserve capacity for the measured first choice, but always
            # leave a turn for every other job, including the exact query.
            allowed=set();available=n
            finite_first='trivalent' if first=='trivalent' and 'trivalent' in names else 'regional'
            if n>=2 and finite_first in names:
                allowed.add(finite_first);available-=1
            if n>=2 and 'focus' in names and allocated['focus']<available:
                allowed.add('focus');available-=allocated['focus']
            # Finite island growth is single-threaded. Let it finish a whole-body
            # predicate without pauses when another slot remains for discovery.
            others=[name for name in names if name!='island' and name not in allowed]
            if 'island' in names and available>=2 and all(allocated[name]<available for name in others):
                allowed.add('island');available-=1
            rotating=[name for name in names if name not in allowed]
            if rotating:
                k=int(elapsed//2)%len(rotating)
                for name in rotating[k:]+rotating[:k]:
                    if allocated[name]<=available:
                        allowed.add(name);available-=allocated[name]
            # An already recognized exact structural recipe (e.g. a ring)
            # gets a short uninterrupted turn before running speculative jobs.
            structural=out/'classical/plan.json'
            if first not in ('regional','trivalent') and 'classical' in active and elapsed+prior_elapsed<36 and structural.exists() and read(structural).get('route')=='structural folds':
                allowed={'classical'}
            for name in names:
                pause=name not in allowed
                if pause!=(name in paused):
                    signal_group(active[name],signal.SIGSTOP if pause else signal.SIGCONT)
                    if pause:paused.add(name)
                    else:paused.discard(name)
            if elapsed-last_snapshot>=3:
                snapshot();last_snapshot=elapsed
            sleep(.12)
    finally:
        for name,proc in active.items():
            try:stop_group(proc,name in paused)
            except OSError as err:failures[name]='Job cleanup failed: '+str(err)
        active.clear()
        snapshot()
    if terminal_complete:return 0
    for name in lanes:
        rr=lane(name,fresh=True)
        if rr:candidate_results[name]=rr
    winners=[name for name,r in candidate_results.items() if r['complete']]
    winner=winner if winner in winners else next(iter(winners),None)
    bodies=reconcile(candidate_results,winner,len(labels))
    snapshot(winner)
    if winner:
        r=candidate_results[winner]
        result=dict(route=r.get('route',winner),global_search_complete=True,realizations=bodies,
                    accepted_count=len(bodies),reason=r.get('reason'),pending=0,
                    evidence=['portfolio.json',winner+'/result.json',*[winner+'/'+f for f in r.get('evidence',[])]])
    else:
        saved=[name+'/result.json' for name in candidate_results if (out/name/'result.json').is_file()]
        result=dict(route='automatic equation search',global_search_complete=False,realizations=bodies,
                    reason='Time allowance reached' if a.seconds and monotonic()-start>=a.seconds else 'All available solvers stopped inconclusively',
                    pending='See the equation queue, retained frontiers and intrinsic solver state.',
                    evidence=['portfolio.json',*saved])
        if failures:print('Lane errors:',failures,flush=True)
    result['evidence']=list(dict.fromkeys(result['evidence']))
    return report(out,labels,result,start,previous_elapsed=report_prior)


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--input',required=True,type=Path);ap.add_argument('--out',required=True,type=Path)
    ap.add_argument('--workers',type=int,default=4);ap.add_argument('--seconds',type=float,default=0,
                         help='total wall allowance for this invocation; default runs until completion')
    ap.add_argument('--resume',action='store_true');ap.add_argument('--plan-only',action='store_true')
    ap.add_argument('--finish-interval',type=float,default=0,help='check exact sheet completion periodically without restarting workers')
    ap.add_argument('--rigid-region-cells',type=int,default=65536,help='Retained rigid-region cell limit; raise explicitly to continue a capped frontier')
    ap.add_argument('--cartesian',action='store_true',help='also authorize the legacy whole-body Cartesian route')
    for field,typ in [('general-seconds',float),('general-depth',int),('general-cells',int),('general-candidates',int),
                      ('selector-depth',int),('selector-seconds',float)]:
        ap.add_argument('--'+field,type=typ,help='limit for the preserved v1.4 lane')
    a=ap.parse_args();src=a.input.resolve();out=a.out.resolve()
    if a.workers<1 or a.rigid_region_cells<1 or a.seconds<0 or not math.isfinite(a.finish_interval) or a.finish_interval<0 or out==HERE or out.is_relative_to(SOFTWARE) or out.is_relative_to(HERE/'examples'):ap.error('Invalid run directory or resource limits')
    start=monotonic()
    def interrupt(signum,frame):raise KeyboardInterrupt
    signal.signal(signal.SIGTERM,interrupt)
    try:
        out.mkdir(parents=True,exist_ok=True)
        with (out/'.lock').open('a') as lock:
            try:fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
            except BlockingIOError:raise ValueError('This run directory has an active writer')
            if not (out/'manifest.json').exists() and (a.resume or any(p.name!='.lock' for p in out.iterdir())):
                raise ValueError('Choose a fresh output directory')
            from input_policy import configure
            configure(src,out)
            labels,faces=normalized(read(src));source=out/'input.json'
            import json
            data=(json.dumps({'faces':faces},separators=(',',':'))+'\n').encode()
            manifest=dict(version='2.2.7',input_sha256=hashlib.sha256(data).hexdigest(),original_labels=labels,
                          program_sha256=software_identity(),scope=LIST_SCOPE,equivalence=EQUIVALENCE)
            f=out/'manifest.json'
            from checkpoint_compatibility import publish_compatibility
            publish_compatibility(out)
            if f.exists():
                if not a.resume or read(f)!=manifest or source.read_bytes()!=data:raise ValueError('Use --resume with the identical input and source')
                if (out/'result.json').exists():
                    r=read(out/'result.json')
                    if r['global_search_complete']:
                        if hashlib.sha256((out/'realizations.json').read_bytes()).hexdigest()!=r['realizations_sha256']:raise ValueError('Changed realization list')
                        listing=read(out/'realizations.json')
                        w=read(out/'portfolio.json').get('winner_lane')
                        checked=load_lane(out,w) if w in ('equations','classical','focus','dual-star','intrinsic','island','regional','contact','trivalent','rigid-region','reflection') else None
                        if not checked or not checked['complete'] or checked['realizations']!=listing['realizations'] or len(checked['realizations'])!=r['accepted_count']:
                            raise ValueError('Completed public listing differs from its winning receipt')
                        print('Completed:',r['status'],r['accepted_count']);return 0
            else:
                source.write_bytes(data);save(f,manifest)
            if a.plan_only:
                from reference import prepared
                from selection.dual_star import candidates
                from island_growth import plan as plan_island
                from regional import plan as plan_regional
                from trivalent import ROUTE,plan as plan_trivalent
                island=plan_island(faces)
                regional=plan_regional(faces)
                tri=plan_trivalent(faces)
                from rigid_region import plan as region_plan
                region=region_plan(faces) if tri is None and island is None and regional is None else None
                if tri is not None and tri['word_count']<=64:
                    save(out/'plan.json',dict(route=ROUTE,selected=tri))
                elif regional is not None and (island is None or island['sphere_count']>2):
                    save(out/'plan.json',dict(route='rigid islands and connecting belts',selected=regional))
                elif region is not None:
                    save(out/'plan.json',dict(route='finite rigid region and exterior fold',selected=region))
                elif island is None:
                    prepared(source,out,faces)
                else:
                    save(out/'plan.json',dict(route='finite island growth',selected=island))
                save(out/'automatic-plan.json',dict(input_sha256=manifest['input_sha256'],intrinsic_tree_hinges=len(faces)-1,
                     finite_island=island,regional_seed=regional,trivalent=tri,rigid_region=region,
                     two_pin_candidates=list(candidates(faces)),catalogue='Whole-body, seed prefixes, balanced disks, alternate orders and measured pivots.',
                     selection='Rank structural support and pilot the alternatives during search.'))
                print('Declared families in automatic-plan.json; actual equations are selected during search.');return 0
            return supervise(a,out,source,labels,start)
    except KeyboardInterrupt:ap.exit(130,'Interrupted. Resume from the same directory.\n')
    except (ValueError,RuntimeError,KeyError,OSError,ArithmeticError) as e:ap.exit(2,str(e)+'\n')


if __name__=='__main__':raise SystemExit(main())
