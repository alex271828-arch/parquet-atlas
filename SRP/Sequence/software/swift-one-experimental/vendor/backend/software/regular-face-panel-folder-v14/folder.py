"""Discover a necessary panel fragment, enumerate its fold pairs from scratch, and extend them."""
import argparse
import csv
import fcntl
from fractions import Fraction
from hashlib import sha256
import json
import math
from pathlib import Path
import re
import subprocess
import sys
from time import monotonic

sys.dont_write_bytecode=True
from read_policy import ProjectInputs

HERE=Path(__file__).resolve().parent
WORKSPACE=HERE.parents[1]
CENSUS=HERE.parent/'srp-census-realizer-v12/inputs/pass81-candidates.jsonl'
STRIP=HERE/'experiments/C37-strip'
# The strip proves absence. Give the whole-body enumerator a turn if it stays open.
STRIP_SECONDS=600


def write(path,obj):
    tmp=path.with_name(path.name+'.new')
    tmp.write_text(json.dumps(obj,indent=2)+'\n')
    tmp.replace(path)


def content_hash(obj):
    return sha256(json.dumps(obj,separators=(',',':')).encode()).hexdigest()


def file_hash(path):
    return sha256(path.read_bytes()).hexdigest()


def pair_table(path,records):
    ordered=sorted(records,key=lambda r:tuple(Fraction(a) for a,_ in r['intervals']))
    tmp=path.with_name(path.name+'.new')
    with tmp.open('w',newline='') as f:
        writer=csv.writer(f,delimiter='\t')
        writer.writerow(['index','u_approx','v_approx','u_lower','u_upper','v_lower','v_upper','sign_word'])
        for i,r in enumerate(ordered,1):
            bounds=[[Fraction(a),Fraction(b)] for a,b in r['intervals']]
            mid=[format(float((a+b)/2),'.17g') for a,b in bounds]
            writer.writerow([i,*mid,*bounds[0],*bounds[1],r['word']])
    tmp.replace(path)


def code_identity(*, legacy=False, before_order=False):
    # Bind actual algorithms. No previous census result, root bank or classification enters this signature.
    paths=sorted(p for p in HERE.glob('*.py') if not p.name.startswith('test_'))
    paths+=sorted(p for p in (HERE/'cover').iterdir() if p.suffix in ('.py','.cpp','.hpp'))
    v13=HERE.parent/'regular-face-panel-folder-v13'
    v12=HERE.parent/'regular-face-fold-intersections-v12'
    paths += [v13/n for n in ('roots.py','root_worker.py','fixed_seed.py','compiler.py','schedule.py',
                                'univariate.py','twofold.py','rim_pins.py')]
    paths += [v12/'experiments/panel-strategy/incidence.py',v12/'planner/plan.py',
              v12/'experiments/pentagon-fragment/plan_fragment.py',v12/'exact_pair.py',v12/'cover/search.py',
              v12/'experiments/pentagon-fragment/fold_fragment.py',v12/'experiments/contact-algebra/contact_bridge.py',
              HERE.parent/'regular-face-structural-v11/signs.py', HERE.parent/'regular-face-structural-v11/algebra/fold_circuit.py',
              HERE.parent/'regular-face-structural-v11/algebra/obstruction.py',
              HERE.parent/'regular-face-algebraic-v10/frames/holonomy.py']
    paths += sorted((v12/'assembly').glob('*.py'))
    paths+=list((HERE.parent/'regular-face-staged-runner-adaptive-v7/native').glob('*kernel.hpp'))
    for name in ('regular-face-enumerator-v8','regular-face-enumerator-v9'):
        paths+=sorted((HERE.parent/name).glob('*.py'))
    paths+=sorted((HERE.parent/'regular-face-enumerator-v8/universal_exact').glob('*.py'))
    paths += [HERE.parent/p for p in ('srp-realizations-v0.1/exact_model.py','srp-realizations-v0.1/numerical_search.py',
                                      'srp-realizations-v0.1/admissibility.py','srp-projection-experiment/endpoints.py',
                                      'regular-face-staged-runner-adaptive-v7/metric_forms.py')]
    if not legacy:
        paths += [STRIP/n for n in ('solve.py','plan.py','sample.py','compat.py','transfer.hpp','tail.cpp',
                                    'height_geometry.cpp.in','height_main.cpp.in')]
        paths += [HERE/'experiments/C37-fragment'/n for n in ('orbit.py','frame_tail.cpp','smooth_native.py','smooth_motion.cpp')]
        paths += [HERE/'experiments/C37-metric/link_ranges.py']
        paths += [v12/'experiments'/n for n in ('contact-seed-patch/two_contacts.py','contact-seed-patch/certify.py',
                  'pentagon-assembly/strips.py','pentagon-assembly/release/recognize.py','pentagon-assembly/release-proper/strip_cover.cpp')]
    # Only the dispatcher and its input guard changed. Rebuild the old identity
    # with every numerical source still hashed from disk before accepting an old run.
    previous_hashes = {
        HERE/'folder.py':'a8df53163d48eafea308f6b168b2708bf4b67fa2fc474bbdf71c33bce066c1d6',
        HERE/'read_policy.py':'cc0a215246c5d928e5589d8ea6fd6e4c19eb309d69886bf8f77dec67c6bb6f54',
    } if legacy else {}
    if before_order:
        previous_hashes = {
            HERE/'folder.py':'285317a79f0d953917783e7fac5576e3cf13162fa501df84e51d1ff53ff17eaf',
            STRIP/'solve.py':'ddc41b3760bf9e0ea21576e95f3493060bad22c6b449183620e9166725d0e888',
        }
    return content_hash([(str(p.relative_to(HERE.parent)),previous_hashes.get(p) or file_hash(p)) for p in sorted(set(paths))])


def try_strip(source,out,seconds,plan_only,faces_sha):
    # The strip compiler and the general solver have different modules named
    # "plan". Keep the compiler, its audit log and its checkpoints in their own process.
    cmd=[sys.executable,'-B',str(STRIP/'solve.py'),'--input',str(source),'--out',str(out),'--seconds',str(seconds)]
    if plan_only:cmd.append('--plan-only')
    child=subprocess.run(cmd,stdout=subprocess.PIPE,text=True)
    if child.returncode not in (0,3):
        raise ValueError(f'Strip search failed (exit {child.returncode})')
    record=json.loads((out/'result.json').read_text())
    # Completed historical results keep their exact bytes. The child supplies
    # current discovery fields separately without rewriting that evidence.
    reported=json.loads(child.stdout)
    if any(record[k]!=reported[k] for k in ('faces_sha256','status','global_search_complete','accepted_count','checkpoint')):
        raise ValueError('Strip output differs from its published result')
    record.update(strip_supported=reported['strip_supported'],order_available=reported['order_available'])
    if record['faces_sha256']!=faces_sha or record['global_search_complete']!=(record['status']=='absent'):
        raise ValueError('Strip result does not match this face list or completion status')
    if record['global_search_complete']:
        cp=record['checkpoint']
        committed=json.loads((out/'checkpoint.json').read_text())
        if record['accepted_count']!=0 or cp!=committed or cp['pending']!=0 or (out/cp['frontier']).stat().st_size:
            raise ValueError('Strip absence requires an empty committed frontier')
    return record


def load_faces(source,case):
    if case:
        with source.open() as f:
            for i,line in enumerate(f,1):
                if i==int(case[1:]):return json.loads(line)['faces']
        raise ValueError('Case outside the census; supply your own --input')
    raw=json.loads(source.read_text())
    return raw['faces'] if isinstance(raw,dict) else raw


def solve(faces,out,args):
    from planner import find_fragments, topology
    from cover.geometry import validate
    from cover.search import enumerate_pairs
    from extension import extend
    begin=monotonic()
    oriented,stars,_=topology(faces)
    def remaining():
        return max(.000001,args.seconds-(monotonic()-begin)) if args.seconds else 0
    def timed_out():
        return bool(args.seconds and monotonic()-begin>=args.seconds)
    manifest=dict(schema='face-list-panel-folder-v14',faces_sha256=content_hash(faces),source_sha256=code_identity(),
                  include_all_degree_five=args.include_all_degree_five)
    previous=out/'manifest.json'
    prior=json.loads(previous.read_text()) if previous.exists() else None
    migrating=prior is not None and prior!=manifest
    migration=None
    if migrating:
        if prior==dict(manifest,source_sha256=code_identity(legacy=True)):
            migration='strip'
        elif prior==dict(manifest,source_sha256=code_identity(before_order=True)):
            migration='order'
        else:
            raise ValueError('Input, implementation or scope changed; use a fresh output directory')
    canonical_input=out/'input.json'
    if canonical_input.exists() and json.loads(canonical_input.read_text())!={'faces':faces}:
        raise ValueError('The output belongs to different face incidences')
    if not previous.exists() and not canonical_input.exists() and any(p.name!='.writer.lock' for p in out.iterdir()):
        raise ValueError('Use a fresh output directory for v14')
    if not canonical_input.exists():write(canonical_input,{'faces':faces})
    if not previous.exists():write(previous,manifest)
    top=out/'result.json'
    old=None
    if top.exists():
        old=json.loads(top.read_text())
        if old['global_search_complete'] or old['status']=='skipped':
            listing=json.loads((out/'realizations.json').read_text())
            if old['faces_sha256']!=manifest['faces_sha256'] or listing['count_is_complete']!=old['global_search_complete']:
                raise ValueError('Inconsistent cached run')
            for relative,expected in old['evidence_sha256'].items():
                if file_hash(out/relative)!=expected:
                    raise ValueError('A recorded result file has changed: '+relative)
            return old
    if migrating:
        write(out/f'manifest-before-{migration}.json',prior)
        if old is not None:write(out/f'result-before-{migration}.json',old)
        write(previous,manifest)
    info={}
    def publish(status,reason,items=None):
        items=[] if items is None else items
        complete=status in ('absent','enumerated')
        if status=='absent' and items:raise ArithmeticError('Absence conflicts with existing body')
        listing=out/'realizations.json'
        write(listing,dict(count_is_complete=complete,realizations=items))
        files=[listing]+[Path(v) for k,v in info.items() if k.endswith('_file')]
        result=dict(status=status,reason=reason,accepted_count=len(items) if (complete or items) else None,
                    global_search_complete=complete,faces_sha256=manifest['faces_sha256'],
                    classification_status='provisional' if status!='skipped' else 'outside_current_scope',
                    independent_certificate_replay=False,realizations_file=str(listing),
                    evidence_sha256={str(p.relative_to(out)):file_hash(p) for p in files},
                    dispatch_seconds=monotonic()-begin,**info)
        write(top,result);return result

    if all(len(s)==5 for s in stars.values()) and not args.include_all_degree_five:
        return publish('skipped','all vertices have degree five')

    plans,counts=find_fragments(faces)
    candidates=[]
    for plan in plans:
        # Validate each discovered operation graph independently before using the specialized chart.
        try:
            validate(faces,plan)
        except ValueError:
            continue
        candidates.append(plan)
    discovery=dict(counts=counts,validated_candidates=len(candidates),candidates=candidates)
    write(out/'discovery.json',discovery)
    info['discovery_file']=str(out/'discovery.json')
    if candidates:
        selected=dict(**candidates[0],search=counts)
        path=out/'selection.json'
        if path.exists():
            saved=json.loads(path.read_text())
            # Descriptive counts of explored walks have no effect on the construction or the cover.
            if {k:v for k,v in saved.items() if k!='search'}!={k:v for k,v in selected.items() if k!='search'}:
                raise ValueError('The stored fragment differs from the freshly selected incidence circuit')
            selected=saved
        else:write(path,selected)
        info['selection_file']=str(path)
        if args.plan_only:return publish('planned','discovered the pentagon fragment and two closure equations')
        if timed_out():return publish('open','time allowance reached during incidence discovery')
        cover_path=out/'cover/result.json'
        if old and old.get('fold_cover_file'):
            cover_path=Path(old['fold_cover_file']).resolve()
            if not cover_path.is_relative_to(out):raise ValueError('Unrelated run in the frontier record')
        cover=enumerate_pairs(faces,selected,cover_path.parent,depth=args.depth,seconds=remaining())
        if old and old.get('fold_cover_file') and not cover['global_search_complete'] and cover['unresolved_source_cells'] and not timed_out():
            from cover.resume import resume_pairs
            stage=1
            while (out/f'cover-stage-{stage}').exists():stage+=1
            next_dir=out/f'cover-stage-{stage}'
            depth=max(args.depth,cover['base_cover']['deepest'],cover['base_cover']['pending_levels'][1])
            cover=resume_pairs(faces,selected,cover_path.parent,next_dir,depth=depth,seconds=remaining())
            cover_path=next_dir/'result.json'
        table=out/'fold-pairs.tsv'
        pair_table(table,cover['roots'])
        info.update(fold_cover_file=str(cover_path),fold_pairs_file=str(table),patch_search_complete=cover['global_search_complete'],
                    fold_pair_count=cover['root_count'],cover_seconds=cover.get('cumulative_seconds',cover['seconds']))
        if not cover['global_search_complete']:return publish('open','the fold cover has unexhausted cells or indistinguishable pairs')
        if args.pairs_only:return publish('pairs_exhausted','all relevant fold pairs were isolated')
        if timed_out():return publish('open','time allowance reached after fold exhaustion')
        body=extend(faces,cover_path,out/'extension',seconds=remaining())
        info['extension_file']=str(out/'extension/result.json')
        info['extension_seconds']=body['seconds']
        if not timed_out() and not body['global_search_complete'] and body.get('reason')=='no complete whole-body schedule on these folds':
            from fallback import general
            body=general(faces,out/'general',remaining())
            info['fallback_directory']=str(out/'general')
    else:
        if timed_out():return publish('open','time allowance reached after incidence discovery')
        # Two distinct alternating contacts are necessary for the seven-bar chart.
        contacts=sum(tuple(len(oriented[i]) for _,_,i in star) in ((3,5,3,5),(5,3,5,3)) for star in stars.values())
        if contacts>=2 and len(stars)<=64 and all(len(f) in (3,5) for f in oriented):
            strip_dir=out/'strip'
            window=min(STRIP_SECONDS,remaining()) if args.seconds else STRIP_SECONDS
            print('Testing the seven-bar strip from the face list.',file=sys.stderr,flush=True)
            strip=try_strip(canonical_input,strip_dir,window,args.plan_only or args.pairs_only,manifest['faces_sha256'])
            if strip['strip_supported']:
                info.update(solver_route='seven-bar strip',strip_result_file=str(strip_dir/'result.json'),
                            strip_manifest_file=str(strip_dir/'manifest.json'),strip_model_file=str(strip_dir/'model.json'))
                discovery['strip']={k:strip[k] for k in ('mapped_strips','extension_steps','five_cycle_available')}
                discovery['strip']['order_available']=strip.get('order_available',False)
                write(out/'discovery.json',discovery)
                if args.plan_only:return publish('planned','discovered a seven-bar strip')
                if args.pairs_only:return publish('open','the seven-bar strip does not produce a finite fold-pair list')
                if strip['global_search_complete']:
                    info['strip_checkpoint_file']=str(strip_dir/'checkpoint.json')
                    info['strip_frontier_file']=str(strip_dir/strip['checkpoint']['frontier'])
                    return publish('absent',strip['reason'])
                if timed_out():return publish('open',strip['reason'])
                info['solver_route']='seven-bar strip then whole-body solver'
        if args.plan_only or args.pairs_only:
            return publish('planned' if args.plan_only else 'open','no eligible optimized two-closure fragment')
        if timed_out():return publish('open','time allowance reached after incidence discovery')
        from fallback import general
        body=general(faces,out/'general',remaining())
        info['fallback_directory']=str(out/'general')

    listing=json.loads(Path(body['realizations_file']).read_text())
    if bool(listing['count_is_complete'])!=bool(body['global_search_complete']):
        raise ArithmeticError('Result and realization list disagree about completeness')
    items=listing['realizations']
    status=('enumerated' if items else 'absent') if body['global_search_complete'] else 'open'
    return publish(status,body.get('reason') or body.get('status'),items)


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    src=ap.add_mutually_exclusive_group(required=True)
    src.add_argument('--case',help='Bundled census face-list selector, e.g. C35')
    src.add_argument('--input',type=Path,help='JSON face list, or an object with a faces list')
    ap.add_argument('--out',type=Path)
    mode=ap.add_mutually_exclusive_group()
    mode.add_argument('--plan-only',action='store_true')
    mode.add_argument('--pairs-only',action='store_true')
    ap.add_argument('--depth',type=int,default=30,help='Square subdivision depth before alternate-coordinate tests')
    ap.add_argument('--seconds',type=float,default=0,help='Soft overall time allowance, zero for unlimited')
    ap.add_argument('--include-all-degree-five',action='store_true')
    args=ap.parse_args()
    case=args.case.upper() if args.case else None
    if case and not re.fullmatch(r'C[1-9][0-9]*',case):ap.error('Expected a census ID such as C35')
    if not (math.isfinite(args.seconds) and args.seconds>=0 and 1<=args.depth<=48):ap.error('Invalid time or depth')
    if not args.out and not case:ap.error('--input requires an output directory')
    local=HERE/'inputs'/f'{case}.json' if case else None
    source=(local if local.is_file() else CENSUS) if case else args.input.resolve()
    out=(args.out or HERE/'runs'/case).resolve()
    try:
        out.mkdir(parents=True,exist_ok=True)
        with (out/'.writer.lock').open('a') as lock:
            try:
                fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
            except BlockingIOError:
                raise ValueError('Another solver process is already using '+str(out)) from None
            inputs=ProjectInputs(WORKSPACE,source,out)
            with inputs:
                result=solve(load_faces(source,case if source==CENSUS else None),out,args)
            # Keep the original provenance record; a check of a finished run has its own log.
            log=out/'invocation-inputs.json'
            write(out/'last-invocation-inputs.json' if log.exists() else log,inputs.record())
    except (ValueError,OSError,ArithmeticError) as err:
        ap.exit(2,f'{ap.prog}: {err}\n')
    print(json.dumps({k:result[k] for k in ['status','reason','solver_route','global_search_complete','accepted_count','realizations_file','fold_pair_count'] if k in result},indent=2))
    if result['status']=='skipped':return 4
    return 0 if result['global_search_complete'] or result['status'] in ('planned','pairs_exhausted') else 3


if __name__=='__main__':
    raise SystemExit(main())
