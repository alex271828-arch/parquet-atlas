"""Bind published child conclusions to this input and their saved proof outputs."""
from functools import lru_cache
from hashlib import sha256
from io import BytesIO
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent


def digest(data):
    return sha256(data).hexdigest()


def read(path):
    return json.loads(path.read_bytes())


def require(condition, message):
    if not condition:
        raise ValueError('Invalid lane receipt: ' + message)


def local(base, relative):
    path = (base / relative).resolve()
    require(not Path(relative).is_absolute() and path.is_relative_to(base.resolve()), 'external evidence path')
    return path


def bound_file(path, expected):
    data = path.read_bytes()
    require(digest(data) == expected, 'changed '+path.name)
    return data


def empty_array(data):
    import numpy as np
    with np.load(BytesIO(data), allow_pickle=False) as z:
        require(z['rows'].shape == (0, 5), 'final frontier contains rows')


def classical(base, report, manifest):
    m = read(base/'manifest.json')
    require(m['input_sha256'] == manifest['input_sha256'] and
            m['program_sha256'] == manifest['program_sha256'], 'different classical input or program')
    data = local(base, report['realizations_file']).read_bytes()
    complete = report['global_search_complete']
    if digest(data) != report['realizations_sha256'] and not complete:
        # The writer replaces the listing before publishing the *next* report.
        return None
    require(digest(data) == report['realizations_sha256'], 'changed classical listing')
    listing = json.loads(data)
    rows = listing['realizations']
    require(isinstance(rows, list) and report['found_count'] == len(rows) and
            listing['count_is_complete'] is complete and
            report['accepted_count'] == (len(rows) if complete else None), 'classical count mismatch')
    return dict(complete=complete, realizations=rows, route=report['solver_route'],
                reason=report.get('reason'), evidence=['result.json', *report['evidence']])


def contact_agenda(parent, manifest, data):
    """Bind the race to the existing face-only structural plan and equation survey."""
    base=parent/'classical'
    stamp=read(base/'manifest.json')
    require(stamp['input_sha256']==manifest['input_sha256']==digest(data) and
            stamp['program_sha256']==manifest['program_sha256'],'different contact input or software')
    raw=(base/'plan.json').read_bytes()
    plan=json.loads(raw)
    require(plan.get('contact_alternative') is True and plan['route']=='structural folds' and
            plan['selected'].get('route') not in (None,'unsupported') and
            plan['selected']==read(base/'structural/plan.json'),'no competing structural construction')
    survey=json.loads(bound_file(local(base,plan['equations_file']),plan['survey_sha256']))
    require(survey['input_sha256']==digest(data) and survey['contact_equations'],'no bound contact construction')
    return digest(raw)


def contact(base, report, manifest, data):
    record=classical(base,report,manifest)
    if record is None:return None
    require(not record['realizations'] and record['route']=='contact folds','unexpected positive contact result')
    require(read(base/'manifest.json')['plan_sha256']==contact_agenda(base.parent,manifest,data),
            'contact plan changed')
    hashes=read(base/'evidence.json')
    require(set(hashes)=={'contact/run.json'} and 'evidence.json' in report['evidence'] and
            'contact/run.json' in report['evidence'],'missing native contact evidence')
    raw=(base/'contact/run.json').read_bytes()
    if not record['complete'] and digest(raw)!=hashes['contact/run.json']:
        return None  # A resumed producer can advance before publishing its next result.
    require(digest(raw)==hashes['contact/run.json'],'changed native contact ledger')
    state=json.loads(raw)
    complete=record['complete']
    require(state['config']['input_sha256']==digest(data) and
            state['config']['protocol']==digest((HERE/'contact_engine.py').read_bytes()) and
            state['global_search_complete'] is complete and state['realizations']==[] and
            state['count']==(0 if complete else None),'inconsistent native contact result')
    history=state['history']
    require(history[0]['depth']==0 and history[0]['rectangles']==4 and history[0]['words']==128,
            'incomplete contact domain')
    for parent,child in zip(history,history[1:]):
        require(child['depth']==parent['depth']+1 and child['parent_words']==parent['words'] and
                child['child_words']==4*parent['words'] and 0<=child['words']<=child['child_words'],
                'incomplete contact subdivision')
    last=history[-1]
    require(state['depth']==last['depth'] and state['frontier']==f"depth-{last['depth']}.npz" and
            state['frontier_sha256']==last['frontier_sha256'] and state['pending_words']==last['words']==report['pending']
            and state['pending_rectangles']==last['rectangles'] and (last['rectangles']==0)==complete and
            (last['words']==0)==complete,'inconsistent contact frontier')
    frontier=bound_file(local(base/'contact',state['frontier']),state['frontier_sha256'])
    if complete:empty_array(frontier)
    return record


def finite_island(base, report, manifest, faces):
    record = classical(base, report, manifest)
    if record is None:
        return None
    hashes = read(base/'manifest.json')['evidence_sha256']
    evidence = {'plan.json', 'work/coverage.json'}
    require(set(hashes) == set(report['evidence']) == evidence, 'missing finite island evidence')
    files = {name:local(base, name).read_bytes() for name in evidence}
    if not all(digest(data) == hashes[name] for name, data in files.items()):
        if not record['complete']:
            return None  # A resumed writer can advance its OPEN checkpoint first.
        raise ValueError('Changed finite island evidence')
    plan = json.loads(files['plan.json'])
    state = json.loads(files['work/coverage.json'])
    require(plan['faces_sha256'] == digest(json.dumps(faces,separators=(',',':')).encode()) and
            state['selection'] == plan and state['bodies'] == record['realizations'],
            'different island plan or listing')
    from island_growth import verify_partition
    verify_partition(state)
    require(record['complete'] == (not state['frontier'] and not state['unresolved']),
            'inconsistent island completion status')
    return record


def regional_state(base, report, manifest, faces):
    """Check the saved branch partition; never rerun a geometry predicate."""
    from regional import CHECKPOINT, ROUTE
    stamp=read(base/'manifest.json')
    require(stamp['input_sha256']==manifest['input_sha256'] and
            stamp['program_sha256']==manifest['program_sha256'],'different regional input or program')
    plan=json.loads(bound_file(base/'plan.json',stamp['plan_sha256']))
    state=read(base/CHECKPOINT)
    checksum=state.pop('sha256',None)
    require(digest(json.dumps(state,sort_keys=True,separators=(',',':')).encode())==checksum,
            'changed regional checkpoint')
    require(state['faces']==faces and state['input_sha256']==digest(json.dumps(faces,separators=(',',':')).encode())
            and state['leaf_policy']=='fixed labels; closed kernel; reflection included','different regional scope')
    bodies=state['bodies']
    complete=report is not None and report['global_search_complete'] is True
    if not complete:
        return dict(complete=False,realizations=bodies,route=ROUTE,reason='Regional branch work remains',
                    evidence=['plan.json',CHECKPOINT])

    record=classical(base,report,manifest)
    require(state['stage']=='complete' and not state['queue'] and not state['pending']
            and record['realizations']==bodies,'incomplete regional checkpoint')
    hashes=read(base/'evidence.json')
    require(set(hashes)==set(report['evidence'])-{'evidence.json'} and
            {'plan.json',CHECKPOINT,'work/candidate-000/seed.json','work/candidate-000/result.json'}<=set(hashes),
            'missing regional evidence')
    for name,h in hashes.items():
        bound_file(local(base,name),h)
    native=read(base/'work/candidate-000/result.json')
    require(native['complete'] is True and native['pending_branches']==0 and
            native['equivalence']==state['leaf_policy'] and native['input_sha256']==state['input_sha256'] and
            native['source_sha256']==state['source_sha256'] and native['realizations']==bodies and
            native['terminal_branches']==state['terminal_branches'],'inconsistent native regional completion')
    for exclusion in state['exclusions']:
        if exclusion.get('stage')=='complete regional exclusion':
            name='work/candidate-000/'+Path(exclusion['proof_file']).name
            require(name in hashes,'missing branch-local exclusion proof')
            proof=read(local(base,name))
            require(proof.get('scope')=='anchored parent branch' and proof.get('complete') is True and
                    proof.get('branch')==exclusion['branch'] and proof.get('proof'),'invalid branch-local exclusion')
    seed=read(base/'work/candidate-000/seed.json')
    require(seed['exhaustive'] is True and seed['face_indices']==plan['seed']['face_indices'],
            'incomplete regional seed')
    roots=state['seed_branches']
    todo=set(roots)
    stats=state['statistics']['seed']
    require(len(todo)==len(roots)==stats.get('proper_seed_representatives',0) and
            todo<={'S'+p['id'] for p in seed['poses']} and len(seed['poses'])==stats['metric_poses'] and
            len(roots)+stats.get('mirror_partners_deferred',0)+stats.get('seed_geometric_exclusions',0)
            ==len(seed['poses']),'incomplete regional seed partition')
    for row in state['history']:
        parent=row['branch']
        require(parent in todo,'unreachable regional parent')
        if row.get('class_excluded'):
            name='work/candidate-000/class-exclusion.json'
            require(name in hashes,'missing class-wide exclusion proof')
            proof=read(base/name)
            discarded=set(row['discarded_branches'])
            require(proof==state.get('class_exclusion') and proof.get('scope')=='combinatorial class' and
                    proof.get('complete') is True and proof.get('proof') and proof.get('branch')==parent and
                    proof.get('discarded_branches')==row['discarded_branches'] and
                    proof.get('discarded_queued_branches')==len(discarded)==len(row['discarded_branches']) and
                    parent in discarded and discarded<=todo and not bodies,'invalid class-wide exclusion')
            todo-=discarded
        else:
            todo.remove(parent)
            children=row['child_branches']
            require(len(set(children))==len(children)==row['retained_children'] and
                    all(c.startswith(parent+'.') for c in children),'invalid regional subdivision')
            todo.update(children)
    accepted=set()
    for leaf in state['terminal_branches']:
        branch=leaf['branch']
        require(branch in todo and leaf['embedding']['proper_embedding'] is True,'invalid regional leaf')
        todo.remove(branch)
        if leaf['status']=='admissible':accepted.add(leaf['pose'])
        elif leaf['status']=='duplicate':require(leaf['pose'] in accepted,'unknown regional duplicate')
        else:require(leaf['status']=='excluded' and 'evidence' in leaf,'untested regional leaf')
    require(not todo and accepted=={b['id'] for b in bodies},'unsettled regional branch or metric')
    return record


@lru_cache(maxsize=1)
def intrinsic_program():
    files = [HERE/'fold_exact.py', HERE/'software/regular-face-enumerator-v8/exact.py',
             HERE/'software/regular-face-enumerator-v8/runtime.py',
             HERE/'software/regular-face-enumerator-v8/universal_exact/model.py',
             HERE/'software/regular-face-star-realizer-v16.3.3/star_geometry/closed_kernel.py']
    h = sha256()
    for f in files:
        h.update(f.read_bytes())
    return h.hexdigest()


def intrinsic(base, result, faces):
    state = read(base/'state.json')
    checksum = state.pop('sha256', None)
    payload = json.dumps(state, sort_keys=True, separators=(',', ':')).encode()
    require(checksum == digest(payload) and state['program_sha256'] == intrinsic_program(),
            'changed intrinsic state or program')
    require(state['faces_sha256'] == digest(json.dumps(faces, separators=(',', ':')).encode()),
            'different intrinsic face list')
    rows = [r['body'] for r in state['records']]
    if result is not None:
        # State commits first. An older OPEN publication may be an exact prefix.
        previous = result['realizations']
        require(isinstance(previous, list) and rows[:len(previous)] == previous,
                'intrinsic listing differs from accepted records')
        if result['complete']:
            require(state['complete'] and len(previous) == len(rows), 'inconsistent intrinsic completion')
    return dict(complete=state['complete'], global_search_complete=state['complete'], realizations=rows,
                route='exact dual-tree folds', reason=state.get('reason'), evidence=['state.json'])


def native_absence(base, name, result, expected):
    winners = [e for e in result['evidence'] if e.endswith('/run.json')]
    require(len(winners) == 1, 'missing or ambiguous winning disk ledger')
    chart = local(base, winners[0]).parent
    ledger = read(chart/'run.json')
    require(ledger['faces_sha256'] == expected and ledger['global_search_complete'] is True and
            ledger['status'] == 'absent', 'unbound disk absence')
    selection = json.loads(bound_file(chart/'selection.json', ledger['selection_sha256']))
    require(selection['faces_sha256'] == expected and selection['kernel_sha256'] == ledger['kernel_sha256'],
            'disk selection does not match ledger')
    bound_file(chart/'plan.json', ledger['plan_sha256'])
    bound_file(chart/'equations.json', ledger['equations_sha256'])
    if name == 'equations':
        winner = result['winner']
        require(chart == local(base, 'charts/'+winner) and read(base/'queue.json')['input'] == expected,
                'different equation winner')
        bound_file(local(base, 'plans/'+winner+'.json'), selection['proposal_sha256'])
    else:
        nomination = read(base/'nomination.json')
        require(nomination['input_sha256'] == expected and
                selection['proposal_sha256'] in nomination['proposals'].values(), 'different focus nomination')
        for filename, h in nomination['proposals'].items():
            if h == selection['proposal_sha256']:
                bound_file(local(base, filename), h)
                break
    for filename, h in ledger.get('companion_receipts', {}).items():
        r = json.loads(bound_file(local(chart, filename), h))
        require(r['input_sha256'] == expected and r['source_plan_sha256'] == ledger['plan_sha256'],
                'different companion input or plan')
    history = ledger['history']
    require(history[0]['depth'] == 0 and history[0]['cells'] == 4, 'incomplete initial torus')
    for prev, h in zip(history, history[1:]):
        require(h['depth'] == prev['depth']+1 and h['offered'] == 4*prev['words'] and
                h['checked_cells'] == 4*prev['cells'] and h.get('untested_children', 0) == 0,
                'incomplete disk partition')
    require(history[-1]['cells'] == 0 and history[-1]['words'] == 0, 'nonempty final disk ledger')
    for level in history:
        record=level.get('reconstruction')
        if not record:continue
        decision=json.loads(bound_file(local(chart,record['file']),record['sha256']))
        require(decision['input_sha256']==expected and decision['plan_sha256']==ledger['plan_sha256']
                and decision['depth']==level['depth'] and decision['excluded']==record['excluded']
                and decision['offered']-decision['excluded']==decision['retained']==level['cells'],
                'different reconstruction decision')
        buf=bound_file(local(chart,decision['input_frontier']),decision['frontier_sha256'])
        import numpy as np
        with np.load(BytesIO(buf),allow_pickle=False) as table:
            source=table['rows']
            require(source.shape==(decision['offered'],5),'wrong reconstruction source')
            excluded=np.zeros(len(source),dtype=bool)
            for hull in decision['excluded_hulls']:
                patch=(source[:,:2]==hull['chart']).all(axis=1)
                inside=patch & (source[:,2:4]>=hull['lower']).all(axis=1) & (source[:,2:4]<=hull['upper']).all(axis=1)
                require(int(inside.sum())==hull['rows'] and not np.any(inside&excluded),'inconsistent reconstruction hull')
                excluded|=inside
            require(int(excluded.sum())==decision['excluded'],'inconsistent reconstruction exclusion count')
    empty_array(bound_file(local(chart, ledger['frontier']), ledger['frontier_sha256']))


def pinned_absence(base, result, expected, faces):
    from contact_engine import dependencies
    import selection.competition as competition
    from flint import ctx
    from selection.dual_star import candidates, generate
    winners = [e for e in result['evidence'] if e.endswith('/run.json')]
    finished = [h['chart'] for h in result['charts'] if h['remaining'] == 0]
    require(len(finished) == 1, 'missing or ambiguous two-pin winner')
    winner = f'star-{finished[0]}/run.json'
    require(winners.count(winner) == 1, 'missing or repeated winning two-pin ledger')
    chart = local(base, winner).parent
    ledger = read(chart/'run.json')
    identity = ledger['identity']
    require(identity['input_sha256'] == expected and ledger['complete'] is True and ledger['remaining'] == 0,
            'unbound two-pin absence')
    plan = read(chart/'plan.json')
    spec = identity['stars']
    require(any(candidate == spec for candidate in candidates(faces)), 'ineligible two-pin stars')
    # The original two-pin receipt binds its generated C++ rather than an
    # independent JSON plan hash. Rebuild only the symbolic description.
    with ctx.workprec(192):
        code, described = generate(faces, spec)
    labels = sorted(set().union(*faces))
    require(plan == json.loads(json.dumps({'plan':described, 'labels':labels})), 'different two-pin plan')
    source = (chart/'equations.cpp').read_bytes()
    require(source == code.encode(), 'different generated two-pin equations')
    program = source+(HERE/'selection/pinned_rotation.hpp').read_bytes()
    program += b''.join(p.read_bytes() for p in sorted(dependencies(competition.ARM)))
    require(identity['kernel'] == digest(program), 'changed two-pin equations')
    history = ledger['history']
    require(history[0]['depth'] == 0 and history[0]['remaining'] == 4, 'incomplete two-pin torus')
    for prev,h in zip(history, history[1:]):
        require(h['depth'] == prev['depth']+1 and h['offered'] == 4*prev['remaining'] and
                h.get('untested_children',0) == 0, 'incomplete two-pin partition')
    require(history[-1]['remaining'] == 0 and ledger['depth'] == history[-1]['depth'], 'open two-pin ledger')
    empty_array(bound_file(local(chart, ledger['frontier']), ledger['sha256']))


def reflection_absence(base, result, expected, faces):
    """Check stored domain accounting and bindings, without replaying geometry."""
    selection=read(base/'selection.json')
    from disk.reflection_support import implementation_identity,native_identity
    from checkpoint_compatibility import reflection_implementation_compatible,reflection_native_checkpoint_key
    require(selection['schema']=='proper-reflection-cover-v1' and selection['input_sha256']==expected,
            'different reflection selection input')
    require(reflection_implementation_compatible(selection['implementation'],implementation_identity()),'different reflection implementation')
    selected=[row for row in selection['plans'] if row['file']==result['winner']]
    require(len(selected)==1,'ambiguous reflection winner')
    row=selected[0];plan=json.loads(bound_file(local(base,row['file']),row['sha256']))
    from disk.canonical import canonicalize
    require(plan['whole_body_faces']==canonicalize(faces)[0],'different reflected face list')
    cover=local(base,result['cover'])
    require(cover==local(base,f"chart-{row['original_rank']}/coverage.json"),'different reflection chart winner')
    state=json.loads(bound_file(cover,result['coverage_sha256']))
    binding=state['binding'];dims=binding['fold_variables'];bits=binding['tracked_signs']
    require(state['schema']==selection['schema'] and state['complete'] is True and
            binding['input_sha256']==expected and binding['plan_sha256']==row['sha256'] and
            binding['implementation']==selection['implementation'] and
            binding['native_key']==reflection_native_checkpoint_key(native_identity(),binding['native_key']) and binding['max_depth']==28,
            'unbound reflection cover')
    meta=plan['proper_reflection']
    require(0<=dims<=2 and 0<=bits<=6 and dims==meta['fold_count']==row['fold_count'] and
            bits==meta['tracked']==row['tracked'] and meta['sphere_count']==row['sphere_count'] and
            bool(meta['reductions']) and state['initial_charts']==2**dims and
            state['initial_sign_mask']==(1<<(1<<bits))-1,'incomplete reflected chart/sign domain')
    history=state['history']
    require(history and history[0]['depth']==0 and history[0]['offered']==2**dims,
            'missing initial reflected circle cover')
    for previous,current in zip(history,history[1:]):
        require(current['depth']==previous['depth']+1 and
                current['offered']==previous['remaining']*(2**dims),'incomplete reflected subdivision')
    for level in history:
        require(0<=level['depth']<=28 and level['checked']==level['offered'] and
                level['untested']==0 and 0<=level['remaining']<=level['offered'],
                'untested reflected cells')
    require(state['phase']=='ready' and state['cursor']==0 and state['array_rows']==0 and
            state['remaining']==history[-1]['remaining']==0 and state['depth']==history[-1]['depth'],
            'nonempty reflected final domain')
    empty_array(bound_file(local(cover.parent,state['frontier']),state['frontier_sha256']))


def load_lane(out, name):
    """Read atomically committed results. No geometric predicate is replayed."""
    out = Path(out)
    base = out/name
    f = base/'result.json'
    result = read(f) if f.is_file() else None
    if name=='rigid-region':
        if result is None:return None
        from rigid_region import validate_receipt
        if not validate_receipt(base,result,read(out/'manifest.json')):return None
        return result
    if name=='trivalent':
        from trivalent import ROUTE,checksum,restore,validate_partition
        if not (base/'coverage.json').is_file():return None
        manifest=read(out/'manifest.json')
        faces=json.loads(bound_file(out/'input.json',manifest['input_sha256']))['faces']
        stamp=read(base/'manifest.json')
        chart=read(base/'plan.json')
        require(stamp['input_sha256']==manifest['input_sha256'] and stamp['program_sha256']==manifest['program_sha256']
                and stamp['plan_sha256']==checksum(chart) and
                chart['faces_sha256']==digest(json.dumps(faces,separators=(',',':')).encode()),'different trivalent plan or input')
        state=restore(base,chart)
        pending=validate_partition(state,chart)
        if result is None:
            return dict(complete=False,realizations=state['bodies'],route=ROUTE,reason='Trivalent enumeration underway',
                        evidence=['plan.json','coverage.json'])
        record=classical(base,result,manifest)
        require(record['realizations']==state['bodies'] and record['complete']==(pending==0) and
                result['pending']==pending,'inconsistent trivalent listing or coverage')
        return record
    if name=='regional':
        from regional import CHECKPOINT
        if not (base/CHECKPOINT).is_file():return None
        manifest=read(out/'manifest.json')
        faces=json.loads(bound_file(out/'input.json',manifest['input_sha256']))['faces']
        return regional_state(base,result,manifest,faces)
    if result is None and (name != 'intrinsic' or not (base/'state.json').is_file()):
        return None
    manifest = read(out/'manifest.json')
    data = bound_file(out/'input.json', manifest['input_sha256'])
    if name == 'intrinsic':
        return intrinsic(base, result, json.loads(data)['faces'])
    if name == 'contact':
        return contact(base,result,manifest,data)
    if name == 'classical':
        return classical(base, result, manifest)
    if name == 'island':
        return finite_island(base, result, manifest, json.loads(data)['faces'])
    require(name in ('equations','focus','dual-star','reflection') and result['realizations'] == [],
            'unexpected listing from a necessary filter')
    if name == 'dual-star':
        require(result['input_sha256'] == manifest['input_sha256'], 'different two-pin input')
    if result['complete']:
        if name == 'reflection':
            reflection_absence(base,result,manifest['input_sha256'],json.loads(data)['faces'])
        elif name == 'dual-star':
            pinned_absence(base, result, manifest['input_sha256'], json.loads(data)['faces'])
        else:
            native_absence(base, name, result, manifest['input_sha256'])
    return result
