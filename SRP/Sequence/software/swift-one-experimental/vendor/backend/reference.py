"""Discover fold equations from cyclic faces and search for all properly embedded star-shaped realizations."""
import argparse
import fcntl
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
from time import monotonic

HERE = Path(__file__).resolve().parent
SOFTWARE = HERE/'software'
LIST_SCOPE = 'Unit regular faces, proper embedding and a nonempty closed visibility kernel.'
EQUIVALENCE = 'Fixed vertex labels up to Euclidean isometry, including reflection.'


def save(path, value):
    tmp = path.with_name('.'+path.name+'.tmp')
    tmp.write_text(json.dumps(value,indent=2)+'\n')
    tmp.replace(path)


def read(path):
    return json.loads(path.read_bytes())


def normalized(raw):
    cycles = raw['faces'] if isinstance(raw,dict) else raw
    if not isinstance(cycles,list) or not cycles:
        raise ValueError('Supply a nonempty list of cyclic polygon faces')
    for f in cycles:
        if (not isinstance(f,list) or len(f)<3 or any(type(v) not in (int,str) for v in f)
            or len(set(f))!=len(f)):
            raise ValueError('Each face needs at least three distinct integer or string labels')
    labels=sorted({v for f in cycles for v in f},key=lambda v:(isinstance(v,str),v))
    ix={v:i for i,v in enumerate(labels)}
    faces=[[ix[v] for v in face] for face in cycles]
    uses={}
    fans=[{} for _ in labels]
    for i,f in enumerate(faces):
        for j,v in enumerate(f):
            w=f[(j+1)%len(f)]
            uses.setdefault(tuple(sorted((v,w))),[]).append((i,v<w))
            fans[v].setdefault(f[j-1],[]).append(w)
            fans[v].setdefault(w,[]).append(f[j-1])
    if any(len(rows)!=2 for rows in uses.values()) or len(labels)-len(uses)+len(faces)!=2:
        raise ValueError('The faces must form a closed sphere: every edge occurs twice and V−E+F=2')
    for adj in fans:
        if any(len(v)!=2 for v in adj.values()):
            raise ValueError('Vertex link is not a cycle')
        found=set();todo=[next(iter(adj))]
        while todo:
            i=todo.pop()
            if i not in found:
                found.add(i);todo.extend(adj[i])
        if len(found)!=len(adj):
            raise ValueError('Disconnected vertex link')
    adj=[[] for f in faces]
    for (i,d),(j,e) in uses.values():
        adj[i].append((j,d==e));adj[j].append((i,d==e))
    flips={0:False};todo=[0]
    while todo:
        i=todo.pop()
        for j,change in adj[i]:
            reverse=flips[i]^change
            if j in flips and flips[j]!=reverse:
                raise ValueError('Surface is not orientable')
            if j not in flips:
                flips[j]=reverse;todo.append(j)
    if len(flips)!=len(faces):raise ValueError('Disconnected surface')
    return labels,[list(reversed(f)) if flips[i] else f for i,f in enumerate(faces)]


def software_identity():
    # Check the complete implementation before using its reviewed checkpoint identity.
    from checkpoint_compatibility import software_identity as compatible_identity
    return compatible_identity()


def run_tool(args, log, valid=(0,)):
    with log.open('a') as output:
        p=subprocess.run([sys.executable,'-B',*map(str,args)],stdout=output,stderr=subprocess.STDOUT)
    if p.returncode not in valid:
        tail=log.read_text().splitlines()[-6:]
        raise RuntimeError('Backend failed. See '+str(log)+'\n'+'\n'.join(tail))
    return p.returncode


def prepared(input_file, out, faces):
    source=out/'equations.json'
    if not source.exists():
        print('Searching the face list for folds, shared constructions and unused closing bars.',flush=True)
        temp=out/'.equations-building.json'
        if temp.exists():temp.unlink()
        run_tool([SOFTWARE/'c50-closure-search/find_pairs.py',input_file,temp],out/'planning.log')
        temp.replace(source)
    survey=read(source)
    if survey['input_sha256']!=hashlib.sha256(input_file.read_bytes()).hexdigest():
        raise ValueError('Equation report belongs to another input')
    stage=out/'plan.json'
    if stage.is_file():
        decision=read(stage)
        if decision['survey_sha256']!=hashlib.sha256(source.read_bytes()).hexdigest():
            raise ValueError('The discovery report no longer matches the selected construction')
        return decision
    route='general folds';details=None
    if any(len(f)==5 for f in faces):
        code=legacy_call(input_file,out,plan_only=True)
        structural=read(out/'structural/plan.json')
        if code==0 and structural.get('route') not in (None,'unsupported'):
            route='structural folds';details=structural
    if route=='general folds' and survey['contact_equations']:
        route='contact folds';details=survey['contact_equations']
    if route=='general folds':
        import general_routes
        details=general_routes.plan(faces)
        full=set().union(*map(set,faces))
        if not any(general_routes.covers_body(c,full) for c in details):
            from selection import portfolio
            choices=portfolio.plan(faces)
            if choices['candidates']:
                route='fold portfolio'; details=choices
                survey['executable_candidates']=choices
                save(source,survey)
    plan=dict(route=route, selected=details, equations_file=source.name,
              survey_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),
              physical_hinge_pairs=survey['physical_hinge_pairs'],
              candidate_schedules=survey['schedules_with_two_targets'])
    if route=='structural folds' and survey['contact_equations']:
        plan['contact_alternative']=True
    save(stage,plan)
    return plan


def legacy_call(source, out, plan_only=False, cartesian=False):
    destination=out/('algebraic' if cartesian else 'structural')
    args=[SOFTWARE/'regular-face-star-realizer-v16.3.3/folder.py','--input',source,'--out',destination,'--include-all-degree-five']
    if cartesian:args.append('--cartesian')
    if plan_only:args.append('--plan-only')
    return run_tool(args,out/('algebraic.log' if cartesian else 'structural.log'),(0,3,4))


def report(out, labels, result, started, *, previous_elapsed=None):
    complete=bool(result['global_search_complete'])
    rows=result.get('realizations',[])
    if not isinstance(rows,list):raise ValueError('Invalid backend realization list')
    count=len(rows) if complete else None
    if complete and result.get('accepted_count') not in (None,count):
        raise ValueError('Complete count and coordinate list disagree')
    listing={'equivalence':EQUIVALENCE,'vertex_order':labels,'count_is_complete':complete,'realizations':rows}
    save(out/'realizations.json',listing)
    prior=0.
    if previous_elapsed is not None:prior=previous_elapsed
    elif (out/'result.json').exists():prior=float(read(out/'result.json').get('elapsed_search_seconds',0.))
    evidence=[name for name in result['evidence'] if (out/name).exists()]
    record=dict(status='empty' if complete and not count else 'complete' if complete else 'open',
        global_search_complete=complete,accepted_count=count,found_count=len(rows),scope=LIST_SCOPE,
        equivalence=EQUIVALENCE,solver_route=result['route'],reason=result.get('reason'),
        pending=result.get('pending'),evidence=evidence,realizations_file='realizations.json',
        realizations_sha256=hashlib.sha256((out/'realizations.json').read_bytes()).hexdigest(),
        verification='provisional computational result; no independent certificate replay',
        invocation_seconds=monotonic()-started,elapsed_search_seconds=prior+monotonic()-started)
    if 'selected_equations' in result:record['selected_equations']=result['selected_equations']
    save(out/'result.json',record)
    print(f"{record['status'].upper()} | route: {record['solver_route']} | "
          f"complete list: {count if complete else 'unknown'} | {record['invocation_seconds']:.2f}s",flush=True)
    return 0 if complete else 3


def contact_search(source,out,workers):
    from auxiliary import build
    from contact_engine import solve
    print('Building the independent fold chart from these faces.',flush=True)
    grid=build(source,out/'auxiliary',workers)
    print('Searching both contact-fold circles.',flush=True)
    raw=solve(source,out/'contact',grid,workers)
    return dict(route='contact folds',global_search_complete=raw['global_search_complete'],realizations=[],
                reason=raw.get('stop_reason'),pending=raw.get('pending_words'),evidence=['auxiliary','contact/run.json'])


def representative_strip_overlap(plan):
    selected=plan.get('selected')
    return (plan.get('contact_alternative') is True and plan.get('route')=='structural folds' and
            selected.get('route')=='seven-bar strip' and not selected['strip']['frame_cycle'])


def general_search(faces,selection,out,args):
    import general_routes
    raw=general_routes.solve(faces,selection,out/'general',seconds=args.general_seconds,max_depth=args.general_depth,
                             max_cells=args.general_cells,max_candidates=args.general_candidates)
    return dict(route=raw.get('route','general folds'),global_search_complete=raw.get('complete',False),
                realizations=raw.get('realizations',[]),reason=raw.get('reason'),pending=raw.get('open_obligations'),
                evidence=['general/result.json',*['general/'+f for f in raw.get('evidence',[])]])


def execute(a, source, out):
    start=monotonic()
    labels,faces=normalized(read(source))
    data=(json.dumps({'faces':faces},separators=(',',':'))+'\n').encode()
    stamp=dict(version='2.2-reference',input_sha256=hashlib.sha256(data).hexdigest(),original_labels=labels,
               program_sha256=software_identity(),scope=LIST_SCOPE,equivalence=EQUIVALENCE)
    marker=out/'manifest.json';input_file=out/'input.json'
    if marker.exists():
        if not a.resume:raise ValueError('An existing run requires --resume, or choose a fresh --out directory')
        if read(marker)!=stamp:raise ValueError('The input, labels, program, or scope differs from the saved run')
        if not input_file.exists() or input_file.read_bytes()!=data:raise ValueError('Run input changed')
        if (out/'result.json').exists() and read(out/'result.json')['global_search_complete']:
            result=read(out/'result.json')
            listing=out/'realizations.json'
            if not listing.is_file() or hashlib.sha256(listing.read_bytes()).hexdigest()!=result['realizations_sha256']:
                raise ValueError('The completed realization list is missing or has changed')
            print(f"Completed run: {result['status']}, {result['accepted_count']} labeled realizations.")
            return 0
    else:
        if a.resume or any(p.name not in ('.lock','tmp') for p in out.iterdir()):
            raise ValueError('Start with an empty --out directory; --resume requires an engine-owned run')
        input_file.write_bytes(data)
        save(marker,stamp)
    plan=prepared(input_file,out,faces)
    route=plan['route']
    print(f'Selected {route}. Equations: {out/"equations.json"}',flush=True)
    if a.plan_only:return 0
    if representative_strip_overlap(plan) and not a.cartesian:
        a.workers=1
    if route=='contact folds':
        result=contact_search(input_file,out,a.workers)
    elif route=='fold portfolio':
        from selection.portfolio import solve
        result=solve(input_file,out/'selector',a.workers,plan['selected'],max_depth=a.selector_depth,seconds=a.selector_seconds)
    elif route=='structural folds':
        legacy_call(input_file,out)
        raw=read(out/'structural/result.json')
        result=dict(route=raw['solver_route'],global_search_complete=raw['global_search_complete'],reason=raw['reason'],
                    realizations=read(out/'structural/realizations.json')['realizations'],accepted_count=raw['accepted_count'],
                    evidence=['structural/plan.json','structural/result.json','structural/label-recovery.json'])
    else:
        result=general_search(faces,plan['selected'],out,a)
    if not result['global_search_complete'] and route!='general folds':
        import general_routes
        alternatives=general_routes.plan(faces)
        all_vertices=set().union(*map(set,faces))
        full_charts=[s for s in alternatives if general_routes.covers_body(s,all_vertices)]
        if full_charts:
            print('Testing the full construction with exact fold equations.',flush=True)
            alternate=general_search(faces,full_charts,out,a)
            if alternate['global_search_complete'] or not result['realizations']:
                alternate['evidence']=[*result['evidence'],*alternate['evidence']]
                result=alternate
    if not result['global_search_complete'] and route!='fold portfolio':
        from selection.portfolio import plan as propose, solve as search_portfolio
        choices=propose(faces)
        if choices['candidates']:
            decision=out/'additional-folds.json';save(decision,choices)
            print('Trying alternative face-derived closures on the open input.',flush=True)
            alt=search_portfolio(input_file,out/'selector',a.workers,choices,max_depth=a.selector_depth,seconds=a.selector_seconds)
            if alt['global_search_complete'] and result['realizations']:
                raise ArithmeticError('An empty fold cover conflicts with an already established admissible metric')
            if alt['global_search_complete'] or not result['realizations']:
                alt['evidence']=[*result['evidence'],decision.name,*alt['evidence']]
                result=alt
            else:result['evidence']+= [decision.name,*alt['evidence']]
    if not result['global_search_complete'] and not result['realizations'] and len(labels)<=64:
        from disk.deep import solve as search_extended
        print('Testing wider disks with a third local coordinate at uncertain sphere intersections.',flush=True)
        extra=search_extended(input_file,out/'extended',a.workers,max_depth=a.selector_depth,seconds=a.selector_seconds)
        evidence=[*result['evidence'],*['extended/'+f for f in extra['evidence']]]
        if extra['status']!='unsupported':
            result=extra
        result['evidence']=evidence
    if not result['global_search_complete'] and a.cartesian:
        print('Running the explicitly requested whole-body algebraic search.',flush=True)
        legacy_call(input_file,out,cartesian=True)
        exact=read(out/'algebraic/result.json')
        result=dict(route='whole-body exact arithmetic after '+route, global_search_complete=exact['global_search_complete'],
                    reason=exact['reason'],realizations=read(out/'algebraic/realizations.json')['realizations'],
                    accepted_count=exact['accepted_count'],evidence=[*result['evidence'],'algebraic/result.json','algebraic/label-recovery.json'])
    return report(out,labels,result,start)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input',type=Path,required=True,help='JSON cyclic face list or object with a faces field')
    parser.add_argument('--out',type=Path,required=True,help='fresh run directory')
    parser.add_argument('--workers',type=int,default=4)
    parser.add_argument('--plan-only',action='store_true')
    parser.add_argument('--general-seconds',type=float,default=0,help='time allowance for a general fold solve, 0 for unlimited')
    parser.add_argument('--general-depth',type=int,default=12,help='maximum dyadic depth for a general fold chart')
    parser.add_argument('--general-cells',type=int,default=65536,help='per-pass generic subdivision allowance')
    parser.add_argument('--general-candidates',type=int,default=512,help='per-pass candidate allowance for a general algebraic fold solve')
    parser.add_argument('--selector-depth',type=int,choices=range(1,29),default=28,help='maximum fold-portfolio subdivision depth, up to 28')
    parser.add_argument('--selector-seconds',type=float,default=None,help='per-candidate refinement time; 0 for unlimited time')
    parser.add_argument('--cartesian',action='store_true',help='explicitly allow whole-body exact real arithmetic if the fold route stays open')
    parser.add_argument('--resume',action='store_true',help='continue only this engine\'s own run with the same input')
    a=parser.parse_args()
    if a.workers<1 or a.general_seconds<0 or a.general_depth<0 or a.general_cells<1 or a.general_candidates<1 or (a.selector_seconds is not None and a.selector_seconds<0):
        parser.error('Worker and candidate counts must be positive; time and depth must be nonnegative')
    source=a.input.resolve();out=a.out.resolve()
    if out==HERE or out.is_relative_to(SOFTWARE) or out.is_relative_to(HERE/'examples'):
        parser.error('Choose a run directory outside the solver sources and inputs')
    try:
        out.mkdir(parents=True,exist_ok=True)
        with (out/'.lock').open('a') as lock:
            try:fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
            except BlockingIOError:raise ValueError('This run already has an active writer')
            if not (out/'manifest.json').exists() and (a.resume or any(p.name!='.lock' for p in out.iterdir())):
                raise ValueError('Choose an empty run directory. --resume requires an engine-owned manifest.')
            from input_policy import configure
            configure(source,out)
            rc=execute(a,source,out)
    except KeyboardInterrupt:
        parser.exit(130,'Interrupted. Completed stages are saved in the run directory.\n')
    except (ValueError,RuntimeError,KeyError,OSError,ArithmeticError) as e:parser.exit(2,str(e)+'\n')
    return rc


if __name__=='__main__':
    raise SystemExit(main())
