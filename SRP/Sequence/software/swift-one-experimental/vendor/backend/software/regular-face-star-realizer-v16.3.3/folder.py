"""List fixed-label SRP bodies from cyclic faces using one relabeling rule."""
import argparse
import fcntl
from hashlib import sha256
from itertools import combinations
import json
import math
from pathlib import Path
import subprocess
import sys
from time import monotonic

sys.dont_write_bytecode=True
HERE=Path(__file__).resolve().parent
OUTPUTS=HERE.parent
V14=OUTPUTS/'regular-face-panel-folder-v14'
sys.path.append(str(V14))
from planner import find_fragments, topology
from cover.geometry import validate
from read_policy import ProjectInputs
from relabeling import FaceAction

CENSUS=OUTPUTS/'srp-census-realizer-v12/inputs/pass81-candidates.jsonl'
EQUIVALENCE='fixed vertex labels modulo Euclidean isometries including reflection'
SCOPE='Properly embedded unit regular-panel spheres with nonempty closed visibility kernel; interior vertices are allowed.'


def write(path,value):
    tmp=path.with_suffix(path.suffix+'.new')
    tmp.write_text(json.dumps(value,indent=2)+'\n')
    tmp.replace(path)


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def sources():
    from tools.package_sources import program_sources
    return {str(p.relative_to(OUTPUTS)):digest(p) for p in sorted(program_sources())}


def load_faces(path,case):
    if case is not None:
        with path.open() as f:
            for i,line in enumerate(f,1):
                if i==int(case[1:]):return json.loads(line)['faces']
        raise ValueError('No such census case')
    value=json.loads(path.read_text())
    return value['faces'] if isinstance(value,dict) else value


def normalize(faces):
    if not isinstance(faces,list) or not faces or any(not isinstance(f,list) for f in faces):
        raise ValueError('Expected nonempty cyclic face lists')
    if any(type(v) not in (int,str) for f in faces for v in f):
        raise ValueError('Vertex labels must be integers or strings')
    labels=sorted({v for f in faces for v in f},key=lambda v:(isinstance(v,str),v))
    index={v:i for i,v in enumerate(labels)}
    normalized=[[index[v] for v in f] for f in faces]
    oriented,stars,_=topology(normalized)
    return labels,oriented,stars


def general_pair(faces,action):
    prescribed={tuple(sorted((i,j))) for f in faces for i,j in combinations(f,2)}
    for pair in combinations(action.labels,2):
        if pair not in prescribed and len(action.pair_orbit(pair))>1:return pair
    return None


def rule_for(faces,action,strip):
    from strip_router import choose_pair
    pair=choose_pair(strip,action) if strip is not None else None
    if pair is None:pair=general_pair(faces,action)
    if pair is None:return None
    return dict(pair=list(pair),orbit=[list(p) for p in action.pair_orbit(pair)])


def encode_value(x):
    if hasattr(x,'text'):return x.text()
    if hasattr(x,'sexpr'):return x.sexpr()
    return str(x)


def recover(action,labels,rule,items,matrices,compare,out,complete):
    """Publish exact labeled metric images and the permutation-to-output map."""
    if len(items)!=len(matrices):raise ValueError('Missing metric for a certified body')
    identity=tuple(range(len(labels)))
    to_source=[];reps=[]
    for D in matrices:
        if rule and not action.maximal(D,rule['pair'],compare=compare):
            perm,rep=action.maximizer(D,rule['pair'],compare=compare)
        else:
            perm,rep=identity,D
        to_source.append(perm);reps.append(rep)
    images,table=action.restore_partition(reps,compare=compare)
    classes=[]
    for i,(source,p,D) in enumerate(images,1):
        perm=[to_source[source][k] for k in p]
        xyz=items[source]['coordinates_exact']
        classes.append(dict(id=i,source_body=source+1,source_vertex_indices=perm,
                            coordinates_exact=[xyz[str(k)] for k in perm],
                            squared_distances_exact=[[encode_value(v) for v in row] for row in D]))
    write(out/'bodies.json',dict(normalized_indices=list(action.labels),original_labels=labels,bodies=items))
    write(out/'label-recovery.json',dict(labels=labels,convention='Pullback: target vertex i receives source vertex p[i].',
         permutations=action.permutations,representative_to_source=to_source,
         output_ids_by_representative_and_permutation=[[i+1 for i in row] for row in table],
         distinct_images_per_representative=[len(set(row)) for row in table],
         representative_orbit_values_exact=[[encode_value(D[a][b]) for a,b in rule['orbit']]
                                             for D in reps] if rule else [],
         group_order=len(action.permutations),maximal_pair=rule))
    write(out/'realizations.json',dict(count_is_complete=complete,equivalence=EQUIVALENCE,
                                      vertex_order=labels,realizations=classes))
    return len(classes)


def paired_backend(faces,selection,out,seconds,*,pairs_only=False,depth=None):
    from paired.driver import run
    return run(faces,selection,out,depth=depth,seconds=seconds,pairs_only=pairs_only)


def solve(raw,out,args):
    start=monotonic()
    def left():
        return max(.001,args.seconds-(monotonic()-start)) if args.seconds else 0
    def expired():
        return bool(args.seconds and monotonic()-start>=args.seconds)
    labels,faces,stars=normalize(raw)
    face_hash=sha256(json.dumps(raw,separators=(',',':')).encode()).hexdigest()
    manifest=dict(version='16.3.3',base='15.1',scope=SCOPE,faces_sha256=face_hash,include_all_degree_five=args.include_all_degree_five,
                  search_mode='cartesian' if args.cartesian else 'auto',
                  sources=sources())
    manifest_path=out/'manifest.json'
    if manifest_path.exists():
        saved=json.loads(manifest_path.read_text())
        if saved.get('search_mode')!=manifest['search_mode']:
            raise ValueError('Fold and direct Cartesian searches use separate run directories; choose a fresh --out for this mode')
        if saved!=manifest:raise ValueError('Input, scope or source changed; choose a fresh output directory')
    else:
        if any(p.name not in ('.writer.lock','strip') for p in out.iterdir()):
            raise ValueError('Choose an empty v16.3.3 output directory')
        if (out/'strip').exists() and not (out/'strip/manifest.json').is_file():
            raise ValueError('Unbound strip workspace')
        write(manifest_path,manifest)
    for name,obj in [('input.json',{'faces':raw}),('normalized.json',{'faces':faces})]:
        path=out/name
        if path.exists() and json.loads(path.read_text())!=obj:raise ValueError('Changed run input')
        if not path.exists():write(path,obj)
    result_path=out/'result.json'
    if result_path.is_file():
        prior=json.loads(result_path.read_text())
        if prior['global_search_complete'] or prior['status']=='skipped':
            if any(digest(out/n)!=h for n,h in prior['evidence_sha256'].items()):raise ValueError('Changed result evidence')
            return prior
    action=FaceAction(faces)
    rule=None
    def publish(status,reason,method,items=(),matrices=(),compare=None,continuation=None):
        complete=status in ('absent','enumerated')
        count=recover(action,labels,rule,items,matrices,compare,out,complete)
        if complete and (count==0)!=(status=='absent'):
            raise ValueError('Status and restored count disagree')
        rows=json.loads((out/'label-recovery.json').read_text())['output_ids_by_representative_and_permutation']
        orbits=sorted({tuple(sorted(set(row))) for row in rows})
        if sorted(i for orbit in orbits for i in orbit)!=list(range(1,count+1)):
            raise ArithmeticError('The labeling orbits do not partition the list.')
        write(out/'orbits.json',dict(count_is_complete=complete,fixed_label_ids_by_orbit=orbits,
              equivalence='Euclidean isometry including reflection and face relabeling'))
        files=['manifest.json','input.json','normalized.json','plan.json','bodies.json','label-recovery.json','realizations.json','orbits.json']
        for path in (out/'strip/result.json',out/'strip/manifest.json',out/'strip/checkpoint.json',
                     out/'strip/whole-domain/result.json',out/'strip/whole-domain/checkpoint.json',out/'ring/producer/result.json',
                     out/'ring/producer/ring-proof.json',out/'ring/producer/assemblies.json',
                     out/'ring/producer/realizations.json',out/'ring/producer/docking.json',
                     out/'paired/result.json',out/'cartesian/state.json'):
            if path.is_file():files.append(str(path.relative_to(out)))
        r=dict(version='16.3.3',base='15.1',scope=SCOPE,status=status,reason=reason,solver_route=method,faces_sha256=face_hash,global_search_complete=complete,
               accepted_count=count if count or complete else None,group_order=len(action.permutations),
               unlabeled_count=len(orbits) if count or complete else None,
               equivalence=EQUIVALENCE,classification_status='provisional',independent_certificate_replay=False,
               realizations_file=str(out/'realizations.json'),wall_seconds=monotonic()-start,
               evidence_sha256={n:digest(out/n) for n in files})
        stages=sorted((out/'strip').glob('stage-*-commit.json'))
        if stages:
            commits=[json.loads(p.read_text()) for p in stages]
            r['committed_strip_seconds']=sum(c['raw_cells']['seconds']+sum(f['seconds'] for f in c['filters']) for c in commits)
        if method=='seven-bar strip':
            checkpoints=[out/'strip/checkpoint.json',out/'strip/whole-domain/checkpoint.json']
            checkpoint=next((p for p in checkpoints if p.is_file()),None)
            if checkpoint:
                c=json.loads(checkpoint.read_text())
                r['strip_frontier']=dict(stage=c['stage'],pending=c['pending'],checkpoint=str(checkpoint.relative_to(out)))
        if status=='open' and method!='whole-body Cartesian':
            r['continuation']=continuation or 'Repeat the normal command to continue the specialized search, or use --cartesian with a fresh --out for exact whole-body enumeration.'
            print(r['continuation'],file=sys.stderr,flush=True)
        write(result_path,r);return r
    if all(len(s)==5 for s in stars.values()) and not args.include_all_degree_five:
        write(out/'plan.json',dict(skipped='all vertices have degree five'))
        return publish('skipped','all vertices have degree five','scope')
    from ring_backend import recognize_ring
    from strip_router import plan_strip,solve_strip
    ring=None if args.cartesian else recognize_ring(faces)
    paired=[];strip=None
    if not args.cartesian and ring is None:
        candidates,counts=find_fragments(faces)
        for candidate in candidates:
            try:
                validate(faces,candidate)
            except ValueError:
                continue
            paired.append(candidate)
        if not paired and len(labels)<=64 and any(len(f)==5 for f in faces):
            strip=plan_strip(faces)
    route=('whole-body Cartesian' if args.cartesian else 'two pentagon rings' if ring else
           'paired-contact folds' if paired else 'seven-bar strip' if strip else 'unsupported')
    if route!='unsupported':
        rule=rule_for(faces,action,strip)
    write(out/'plan.json',dict(route=route,vertex_labels=labels,group_order=len(action.permutations),rule=rule,
                ring=ring,paired_plans=paired,strip=strip))
    if route=='unsupported':
        reason='No supported fold route for this face list'
        if args.plan_only:return publish('planned',reason,route)
        return publish('open',reason,route,continuation=reason+'. Search stopped after planning. '
                       'Whole-body enumeration requires --cartesian and a fresh --out.')
    if args.plan_only:return publish('planned','discovered from cyclic faces',route)
    if args.pairs_only and not paired:return publish('open','no finite paired-contact chart on this route',route)
    if expired():return publish('open','time allowance reached during planning',route)
    print(f'Searching with {route}. Run directory: {out}',file=sys.stderr,flush=True)
    if ring:
        from ring_backend import solve as solve_ring
        complete,items,matrices=solve_ring(faces,out/'ring',seconds=left(),plan=ring)
        return publish(('enumerated' if items else 'absent') if complete else 'open',
                       'exhaustive signed ring construction' if complete else 'unresolved ring assemblies',route,items,matrices)
    if paired:
        r,items=paired_backend(faces,dict(**paired[0],search=counts),out/'paired',left(),pairs_only=args.pairs_only,depth=args.depth)
        if items:
            from exact_backend import compare,metric
            return publish(r['status'],r['reason'],route,items,[metric(item) for item in items],compare,continuation=r.get('continuation'))
        return publish(r['status'],r['reason'],route,continuation=r.get('continuation'))
    if strip:
        # An open strip can resume its own frontier. A direct whole-body
        # enumeration has a different domain and a separate run directory.
        allowance=left() if args.seconds else 600
        s=solve_strip(faces,out/'strip',rule,seconds=allowance,plan=strip)
        if s is None:raise ValueError('Strip compiler no longer recognizes its planned fragment')
        if s['global_search_complete']:
            if s['status']!='absent' or s['accepted_count']!=0:raise ValueError('Invalid strip disposition')
            return publish('absent',s['reason'],route)
        return publish('open',s['reason'],route)
    if args.cartesian:
        from exact_backend import compare,metric,enumerate_representatives
        complete,items,reason=enumerate_representatives(faces,action,rule,out/'cartesian',left())
        return publish(('enumerated' if items else 'absent') if complete else 'open',reason,route,
                       items,[metric(item) for item in items],compare)
    raise AssertionError('Selected route has no solver')


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    src=ap.add_mutually_exclusive_group(required=True)
    src.add_argument('--input',type=Path);src.add_argument('--case',type=str.upper)
    ap.add_argument('--out',type=Path)
    ap.add_argument('--seconds',type=float,default=0,help='Soft computation allowance; zero for unlimited')
    ap.add_argument('--depth',type=int,help='Maximum paired-fold depth (default starts at 30 and advances on resume)')
    mode=ap.add_mutually_exclusive_group()
    mode.add_argument('--plan-only',action='store_true');mode.add_argument('--pairs-only',action='store_true')
    mode.add_argument('--cartesian',action='store_true',help='Direct exact whole-body enumeration in a separate run directory')
    ap.add_argument('--include-all-degree-five',action='store_true')
    args=ap.parse_args()
    if not math.isfinite(args.seconds) or args.seconds<0 or (args.depth is not None and not 1<=args.depth<=48):ap.error('Invalid time allowance or depth')
    if args.case and (not args.case.startswith('C') or not args.case[1:].isdecimal() or int(args.case[1:])<1):
        ap.error('Expected a case ID such as C39')
    if not args.case and not args.out:ap.error('--input requires --out')
    if args.input:source=args.input.resolve()
    else:
        local=HERE/'inputs'/f'{args.case}.json'
        source=local if local.is_file() else CENSUS
    default_run=(args.case+'-cartesian' if args.cartesian else args.case) if args.case else None
    out=(args.out or HERE/'runs'/default_run).resolve()
    try:
        if out.is_relative_to(OUTPUTS):
            raise ValueError('Choose an output directory outside the packaged solver sources')
        out.mkdir(parents=True,exist_ok=True)
        with (out/'.writer.lock').open('a') as lock:
            fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
            guard=ProjectInputs(OUTPUTS.parent,source,out)
            with guard:result=solve(load_faces(source,args.case if source==CENSUS else None),out,args)
            log=out/'invocation-inputs.json'
            write(out/'last-invocation-inputs.json' if log.exists() else log,guard.record())
    except (ValueError,ArithmeticError,OSError,subprocess.CalledProcessError) as error:
        ap.exit(2,f'{ap.prog}: {error}\n')
    print(json.dumps({k:result[k] for k in ('status','reason','solver_route','global_search_complete','accepted_count',
                                           'unlabeled_count','group_order','wall_seconds','realizations_file')},indent=2))
    if result['status']=='skipped':return 4
    return 0 if result['global_search_complete'] or result['status'] in ('planned','pairs_exhausted') else 3


if __name__=='__main__':raise SystemExit(main())
