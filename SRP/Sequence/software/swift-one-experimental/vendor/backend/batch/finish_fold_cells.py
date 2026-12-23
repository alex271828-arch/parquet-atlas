"""Finish a saved two-fold search when exact trial poses fill every possible sheet."""
import argparse
import fcntl
from hashlib import sha256
from itertools import combinations, product
import json
from pathlib import Path
import sys
from time import monotonic

ENGINE = Path(__file__).resolve().parents[1]
MODULES = ENGINE / 'batch/terminal'
sys.path[:0] = [str(MODULES), str(ENGINE)]
from reference import normalized, read, save, software_identity
from completion_eligibility import eligible_charts


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def version():
    files = [Path(__file__), ENGINE/'completion_eligibility.py', *sorted(MODULES.glob('*.py'))]
    from checkpoint_compatibility import finisher_identity
    return finisher_identity(sha256(''.join(digest(f) for f in files).encode()).hexdigest())



def proposals(faces):
    from cupola import cap_belt, coordinates
    from crown import recognize, construct
    try:
        recipe = cap_belt(faces)
    except ValueError:
        recipe = None
    if recipe:
        for side in (1,-1):
            yield f'cupola {side}', coordinates(recipe,side)
    try:
        recognize(faces)
    except ValueError:
        return
    for a,b in product((1,-1),repeat=2):
        pts,_ = construct(faces,a,b)
        yield f'crown {a} {b}',pts


def evaluate(faces, pts):
    from cupola import empty_parallel_bounds
    from crown import crossing
    from trivalent_geometry import classify_pose
    from trivalent_metric import norm, sub, chord
    if set(pts) != set().union(*map(set,faces)):
        raise ValueError('Trial pose has missing vertices')
    for face in faces:
        for i,j in combinations(range(len(face)),2):
            if norm(sub(pts[face[i]],pts[face[j]])) != chord(len(face),j-i):
                raise ValueError('Trial pose failed a face chord')
    obstruction = [empty_parallel_bounds(faces,pts,ori) for ori in (-1,1)]
    if all(obstruction):
        return 'excluded',dict(reason='inconsistent oriented kernel halfspaces',bounds=obstruction)
    hit = crossing(faces,pts)
    if hit:
        return 'excluded',hit
    return classify_pose(faces,pts,monotonic()+25)


def sheet_key(cell,signs):
    return (tuple(cell['chart']), tuple(cell.get('hull_indices',cell['indices'])), tuple(cell.get('upper_indices',cell['indices'])), cell['depth'], tuple(signs))


def finish(directory, source):
    if not __debug__:
        raise ValueError('The terminal proof checks require Python with assertions enabled')
    t = monotonic()
    public = read(directory/'result.json')
    manifest = read(directory/'manifest.json')
    ids,faces = normalized(read(source))
    if (manifest['program_sha256']!=software_identity() or ids!=manifest['original_labels'] or
            digest(directory/'input.json')!=manifest['input_sha256'] or read(directory/'input.json')['faces']!=faces):
        raise ValueError('Run does not match this face list and engine')
    listing=directory/public['realizations_file']
    if digest(listing)!=public['realizations_sha256']:
        raise ValueError('Published listing digest does not match')
    recorded=read(listing)
    if (recorded['vertex_order']!=ids or len(recorded['realizations'])!=public['found_count'] or
            recorded['count_is_complete']!=public['global_search_complete']):
        raise ValueError('Published labeled listing does not match the case result')
    if public['global_search_complete']:
        if public['pending'] or public['accepted_count']!=public['found_count']:
            raise ValueError('Inconsistent complete result')
        return public
    dest = directory/'terminal'; dest.mkdir(exist_ok=True)
    signature = dict(input_sha256=manifest['input_sha256'],engine_sha256=manifest['program_sha256'],finisher_sha256=version())
    final = dest/'result.json'
    if final.exists():
        old=read(final)
        if all(old.get(k)==v for k,v in signature.items()) and old.get('global_search_complete') and digest(dest/'realizations.json')==old['realizations_sha256'] and all(digest(dest/name)==value for name,value in old.get('evidence_sha256',{}).items()):
            return old
    charts = eligible_charts(directory,len(ids))
    if not charts:
        return public
    from binding import CompiledBindings
    from uniqueness import run as test_uniqueness
    from fixed_sheet import at_fixed_folds
    from prefix import shared_fold_pair
    candidates = [(name,pts,*evaluate(faces,pts)) for name,pts in proposals(faces)]
    seed_bodies = {}
    for _,_,status,body in candidates:
        if status=='admissible':
            seed_bodies.setdefault(tuple(body['squared_distances_exact']),body)
    prior=recorded
    from listed_metrics import metric
    prior_metrics={metric(r,len(ids)) for r in prior['realizations']}
    for chart in charts:
        path=dest/('focus-'+chart.name if chart.parent.name=='focus' else chart.name);path.mkdir(exist_ok=True)
        bodies=dict(seed_bodies)
        attempt=path/'attempt.json'
        key=dict(**signature,ledger_sha256=digest(chart/'run.json'))
        past=read(attempt) if attempt.exists() else {}
        if past.get('identity')==key and not past.get('complete') and not past.get('retry'):
            continue
        proof_file=path/'uniqueness.json'
        # A change of proposal strategy does not invalidate an existing bound.
        # Bind the receipt to the same producer, ledger, mapping and checker.
        previous=past.get('identity',{})
        reuse=(all(previous.get(k)==key[k] for k in ('input_sha256','engine_sha256','ledger_sha256'))
               and proof_file.is_file() and digest(proof_file)==past.get('uniqueness_sha256'))
        if reuse:
            from checkpoint_compatibility import default_compiler_compatible
            proof=read(proof_file)
            reuse=(proof.get('program_sha256')==digest(MODULES/'uniqueness.py')
                   and proof.get('action_index_sha256')==digest(chart/'chart-indices.json')
                   and default_compiler_compatible(proof.get('compiler_sha256')))
        if not reuse:
            save(proof_file,test_uniqueness(chart))
        binder=CompiledBindings(chart,proof_file,directory/'input.json')
        upper={}; open_sheet=False
        for cell in binder.cells:
            for row in cell['decisions']:
                if row['status']=='at_most_one':upper[sheet_key(cell,row['signs'])]=(cell,row['signs'])
                elif row['status']!='excluded':open_sheet=True
        covered={}; bindings=[]; credited=set(); anchors=[]; extra_poses=[]
        retry=any(v=='open' for _,_,v,_ in candidates)
        if not open_sheet:
            for name,pts,verdict,detail in candidates:
                if verdict not in ('admissible','excluded'):continue
                for mirror in (1,-1):
                    reflected={v:(x,y,z*mirror) for v,(x,y,z) in pts.items()}
                    try:
                        matches=binder.bind_all(reflected)
                    except ValueError:
                        continue
                    for row in matches:
                        sk=sheet_key(row,row['signs'])
                        if sk not in upper:continue
                        covered[sk]=name
                        anchors.append((sk,row,reflected))
                        if verdict=='admissible':credited.add(tuple(detail['squared_distances_exact']))
                        bindings.append(dict(witness=name,reflection=mirror,verdict=verdict,binding=row))
            for target in sorted(upper.keys()-covered.keys()):
                hull,signs=upper[target]
                for first,source_row,reflected in anchors:
                    if first[:-1]!=target[:-1]:continue
                    proof=shared_fold_pair(binder,hull,source_row['signs'],signs)
                    if proof is None:continue
                    try:
                        status,data=at_fixed_folds(binder,reflected,signs)
                    except ValueError:
                        continue
                    if status=='metric':
                        pts=data
                        verdict,detail=evaluate(faces,pts)
                        if verdict not in ('admissible','excluded'):continue
                        try:
                            matches=binder.bind_all(pts)
                        except ValueError:
                            continue
                        if not any(sheet_key(m,m['signs'])==target for m in matches):continue
                        if verdict=='admissible':
                            metric_key=tuple(detail['squared_distances_exact'])
                            bodies[metric_key]=detail;credited.add(metric_key)
                        extra_poses.append(dict(name='fixed fold',coordinates_exact=[[x.text() for x in pts[v]] for v in range(len(ids))],
                                                verdict=verdict,evidence=detail))
                        data=dict(verdict=verdict,bindings=matches)
                    elif status!='excluded':continue
                    bindings.append(dict(derivation='unique shared fold pair',source=source_row,signs=signs,
                                         transfer=proof,disposition=status,evidence=data))
                    covered[target]='fixed fold'
                    break
        from recover_folds import recover
        for target in sorted(upper):
            if target in covered:
                continue
            hull,signs=upper[target]
            for pts in recover(binder,hull,signs):
                try:
                    matches=binder.bind_all(pts)
                except ValueError:
                    continue
                if not any(sheet_key(m,m['signs'])==target for m in matches):
                    continue
                verdict,detail=evaluate(faces,pts)
                retry |= verdict=='open'
                if verdict not in ('admissible','excluded'):
                    continue
                name=f'recovered fold {len(extra_poses)+1}'
                extra_poses.append(dict(name=name,coordinates_exact=[[x.text() for x in pts[v]]
                                        for v in range(len(ids))],verdict=verdict,evidence=detail))
                if verdict=='admissible':
                    metric_key=tuple(detail['squared_distances_exact'])
                    bodies[metric_key]=detail
                    credited.add(metric_key)
                mirrors={v:(x,y,-z) for v,(x,y,z) in pts.items()}
                try:
                    mirror_matches=binder.bind_all(mirrors)
                except ValueError:
                    mirror_matches=[]
                for reflection,rows in ((1,matches),(-1,mirror_matches)):
                    for m in rows:
                        key_sheet=sheet_key(m,m['signs'])
                        if key_sheet in upper:
                            covered[key_sheet]=name
                            bindings.append(dict(witness=name,reflection=reflection,verdict=verdict,binding=m))
                break
        prior_preserved=prior_metrics<={metric(body,len(ids)) for body in bodies.values()}
        complete = not open_sheet and upper.keys()==covered.keys() and prior_preserved and credited==set(bodies)
        save(attempt,dict(identity=key,upper_sheets=len(upper),covered_sheets=len(covered),open_sheet=open_sheet,
                          complete=complete,retry=retry,uniqueness_sha256=digest(proof_file),bindings=bindings))
        if not complete:continue
        # A matched sheet is exhausted by its unique fold pair and complete signed reconstruction.
        # Preserve all exact whole-body witnesses, even when a construction puts one on a chart boundary.
        poses=[dict(name=name,coordinates_exact=[[x.text() for x in pts[v]] for v in range(len(ids))],
                    verdict=status,evidence=body) for name,pts,status,body in candidates]
        save(path/'poses.json',dict(original_labels=ids,poses=poses+extra_poses))
        accepted=[dict(row,id=i+1) for i,row in enumerate(bodies.values())]
        listing=dict(equivalence=manifest['equivalence'],vertex_order=ids,count_is_complete=True,realizations=accepted)
        save(dest/'realizations.json',listing)
        elapsed=monotonic()-t
        outcome=dict(**signature,status='complete' if accepted else 'empty',global_search_complete=True,accepted_count=len(accepted),
                     found_count=len(accepted),pending=0,equivalence=manifest['equivalence'],scope=manifest['scope'],
                     solver_route='complete two-fold frontier with exact witnesses',reason='Every signed sheet was excluded or exhausted at exact folds',
                     realizations_file='realizations.json',realizations_sha256=digest(dest/'realizations.json'),
                     verification='provisional computational result; no independent certificate replay',
                     public_elapsed_seconds=public['elapsed_search_seconds'],terminal_seconds=elapsed,
                     elapsed_search_seconds=public['elapsed_search_seconds']+elapsed,chart=str(chart.relative_to(directory)),
                     evidence=[str(f.relative_to(dest)) for f in (attempt,proof_file,path/'poses.json')])
        outcome['evidence_sha256']={name:digest(dest/name) for name in outcome['evidence']}
        save(final,outcome);return outcome
    return public


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input',required=True,type=Path)
    parser.add_argument('--run',required=True,type=Path)
    args=parser.parse_args()
    with (args.run/'.lock').open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        result=finish(args.run.resolve(),args.input.resolve())
    print(result['status'],result['accepted_count']);return 0 if result['global_search_complete'] else 3

if __name__=='__main__':
    raise SystemExit(main())
