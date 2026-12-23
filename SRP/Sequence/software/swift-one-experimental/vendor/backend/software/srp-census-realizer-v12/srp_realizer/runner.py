"""Census input, resumable branch work, and certified output accounting."""
from collections import Counter
from pathlib import Path
from datetime import datetime, timezone
import hashlib
import json
import time
import sympy as S
from .arithmetic import ExactArithmetic, Undecided, encode_points, decode_points
from .result_contracts import require_complete
from .congruence import topology_certificate, validate_body, classify, CongruenceUndecided
from .growth import augment
from .seeds import find_seed
from .visibility import certify_embedding as certify, certify_closed, compact

FIXED_LABEL_POLICY = 'fixed labels; closed kernel; reflection included'


def json_value(value):
    if isinstance(value,S.Basic):
        return S.sstr(value,order='none')
    if isinstance(value,dict):
        return {str(k):json_value(v) for k,v in value.items()}
    if isinstance(value,(tuple,list)):
        return [json_value(x) for x in value]
    return value


def atomic_json(path,value):
    path = Path(path)
    temporary = path.with_suffix(path.suffix+'.tmp')
    temporary.write_text(json.dumps(json_value(value),indent=2)+'\n')
    temporary.replace(path)


def _state_digest(state):
    data = json.dumps(state,sort_keys=True,separators=(',',':')).encode()
    return hashlib.sha256(data).hexdigest()


def _write_checkpoint(path,state):
    if state.get('leaf_policy') == FIXED_LABEL_POLICY:
        payload = json_value(state)
        payload['sha256'] = _state_digest(payload)
        atomic_json(path,payload)
    else:
        atomic_json(path,state)


def source_fingerprint():
    root = Path(__file__).resolve().parent
    digest = hashlib.sha256()
    # The isolated construction support is part of the mathematical engine.
    # Changing a nested module must invalidate an older checkpoint too.
    paths = sorted(root.rglob('*.py')) + [root.parent/'realize.py']
    for path in paths:
        digest.update(str(path.relative_to(root.parent)).encode())
        digest.update(path.read_bytes())
    return digest.hexdigest()


class UnresolvedCase(RuntimeError):
    """A required exact decision failed; no remaining branch may run."""
    def __init__(self,candidate,branch,operation,reason,checkpoint):
        self.candidate = candidate
        self.branch = branch
        self.operation = operation
        self.reason = reason
        self.checkpoint = str(checkpoint)
        label = f'C{candidate}' if candidate is not None else 'Census'
        where = f' at branch {branch}' if branch is not None else ''
        super().__init__(f'{label} stopped{where} during {operation}: {reason}. '
                         f'Exact failing work saved in {self.checkpoint}.')


def _read_checkpoint(checkpoint, identity, fingerprint, resume, number):
    """Validate existing work before callers change run metadata."""
    if not checkpoint.exists():
        return None
    if not resume:
        raise ValueError(f'{checkpoint} already exists; use --resume or a new --out directory')
    state = json.loads(checkpoint.read_text())
    if state.get('leaf_policy') == FIXED_LABEL_POLICY:
        checksum = state.pop('sha256',None)
        if checksum != _state_digest(state):
            raise ValueError('Damaged fixed-label regional checkpoint')
    if state['input_sha256'] != identity or state['source_sha256'] != fingerprint:
        raise ValueError('Checkpoint input/source mismatch; use a new output directory')
    if state['stage'] == 'halted' or state.get('pending'):
        failure = state.get('halt') or state['pending'][0]
        raise UnresolvedCase(number,failure.get('branch'),failure.get('operation','saved unresolved work'),
                             failure.get('reason','An exact decision remains unresolved'),checkpoint)
    return state


def preflight_candidate(candidate, number, out, *, resume=False, fingerprint=None):
    """Check resumability without modifying an existing candidate or summary."""
    faces = [list(map(int,f)) for f in candidate['faces']]
    topology_certificate(faces)
    identity = hashlib.sha256(json.dumps(faces,separators=(',',':')).encode()).hexdigest()
    return _read_checkpoint(Path(out)/f'candidate-{number:03d}'/'checkpoint.json',
                            identity, fingerprint or source_fingerprint(), resume, number)


def _mirror_representative(points,arithmetic):
    # Both seed backends fix their gauge in z=0. Reflection preserves every
    # constraint. Selecting a positive first nonzero z takes exactly one of
    # each reflection pair; final chirality processing restores enantiomers.
    for v in sorted(points):
        sign = arithmetic.sign(points[v][2])
        if sign:
            return sign > 0
    return True


class GenericSeedBackend:
    def __init__(self,seconds):
        self.seconds = seconds

    def find_seed(self,faces,progress=None):
        from itertools import combinations
        from .polynomial import solve_fragment
        from .seeds import _connected_subsets, _classify_flexible_core, _edge
        # Connected subsets suffice: disconnected components can move relative
        # to the gauge component. Reuse the all-realization flex proofs before
        # invoking elimination, rather than solving known flexible stars again.
        faces = [list(f) for f in faces]
        sets = list(map(set,faces))
        adjacency = [{j for j in range(len(faces)) if j != i and sets[i] & sets[j]}
                     for i in range(len(faces))]
        proper_pair_incidence = True
        for i,j in combinations(range(len(faces)),2):
            common = sets[i] & sets[j]
            if len(common)>2 or (len(common)==2 and not (
                    _edge(faces[i],*common) and _edge(faces[j],*common))):
                proper_pair_incidence = False
                break
        skipped = Counter()
        examined = Counter()
        solves = Counter()
        unknown = []

        def discovery():
            return dict(method='increasing-size connected-subset search with proved-flexibility pruning',
                        proper_pair_incidence=proper_pair_incidence,
                        connected_subsets_examined=dict(examined),
                        algebraic_solves_by_size=dict(solves),
                        proved_flexible_skips=dict(skipped),
                        disconnected_case='Disconnected components can move relative to each other.',
                        flexibility_proof='docs/MINIMUM-PROOF.txt')

        for size in range(2,len(faces)+1):
            if progress:
                progress('generic seed size',face_count=size,
                         proved_flexible_skips=dict(skipped),algebraic_solves=sum(solves.values()))
            for chosen in _connected_subsets(adjacency,size):
                if len(chosen)!=size:
                    continue
                chosen = tuple(sorted(chosen))
                examined[size] += 1
                # The shared-incidence precondition is part of the proof that
                # these metric motions preserve properness near every proper
                # realization. An unsupported incidence disables the shortcut.
                if proper_pair_incidence:
                    if any(len(sets[i] & set.union(*(sets[j] for j in chosen if j!=i))) <= 2
                           for i in chosen):
                        skipped['movable_face'] += 1
                        continue
                    kind = _classify_flexible_core(faces,sets,chosen)
                    if kind is not None:
                        skipped[kind] += 1
                        continue
                if progress:
                    progress('generic seed solve',faces=list(chosen))
                solves[size] += 1
                result = solve_fragment(faces,list(chosen),max_seconds=self.seconds)
                if result['status'] in ('finite', 'empty'):
                    require_complete(result, 'Generic seed enumeration')
                if result['status'] == 'finite' and result['poses']:
                    return dict(face_indices=list(chosen),poses=result['poses'],exhaustive=True,
                        minimum_proved=not any(len(x['face_indices'])<size for x in unknown),
                        discovery=discovery(),
                        proof=result.get('proof'),earlier_undecided=unknown)
                if result['status'] == 'undecided':
                    unknown.append(dict(face_indices=list(chosen),result=result))
                # Empty subsets contain no realization of C, so C is excluded.
                if result['status'] == 'empty':
                    return dict(face_indices=list(chosen),poses=[],exhaustive=True,
                        minimum_proved=False,discovery=discovery(),
                        proof=result.get('proof'))
        return dict(exhaustive=False,status='undecided',minimum_proved=False,
                    reason='No finite rigid seed established; a flexible full metric space is not a certified SRP family.',
                    discovery=discovery(),earlier_undecided=unknown)


def run_candidate(candidate,number,out,*,resume=False,algebra_seconds=None,precision=192,
                  leaf_policy=None):
    """Enumerate complete seed, growth and docking banks.

    Optional leaf_policy(faces, points, arithmetic, progress=...) replaces
    only the closed-body filter and equivalence. It must return one disposition:
    admissible with a public body in sorted label order, excluded with a proof,
    or open. The alternate mode identifies only equal labeled squared metrics.
    """
    directory = Path(out)/f'candidate-{number:03d}'
    directory.mkdir(parents=True,exist_ok=True)
    faces = [list(map(int,f)) for f in candidate['faces']]
    topology = topology_certificate(faces)
    identity = hashlib.sha256(json.dumps(faces,separators=(',',':')).encode()).hexdigest()
    checkpoint = directory/'checkpoint.json'
    fingerprint = source_fingerprint()
    a = ExactArithmetic(precision)
    begun = time.monotonic()
    policy = FIXED_LABEL_POLICY if leaf_policy is not None else 'legacy'
    # Checkpoints remain encoded exact data. Keep live coordinates separately:
    # repeatedly rebuilding an equal DAG defeats identity-based sharing in
    # symbolic caches and can turn a small expansion into a huge tree walk.
    live_points, body_points, decoded_nodes = {}, {}, {}

    def read_points(encoded):
        if len(decoded_nodes) > 100000:
            decoded_nodes.clear()
        return decode_points(encoded,decoded_nodes)

    def progress(event,payload=None,**kw):
        data = dict(payload or {},**kw)
        exact_input = data.pop('exact_input',None)
        if exact_input is not None:
            atomic_json(directory/'assembly-input.json',exact_input)
            data['exact_input_file'] = str(directory/'assembly-input.json')
        record = dict(utc=datetime.now(timezone.utc).isoformat(),
                      elapsed_seconds=time.monotonic()-begun,event=event,**json_value(data))
        with (directory/'progress.jsonl').open('a') as log:
            log.write(json.dumps(record,separators=(',',':'))+'\n')
        atomic_json(directory/'activity.json',record)
        print(f'C{number}: {event} '+json.dumps(json_value(data),separators=(',',':')),flush=True)

    state = _read_checkpoint(checkpoint, identity, fingerprint, resume, number)
    if state is not None:
        if state.get('leaf_policy','legacy') != policy:
            raise ValueError('Checkpoint closed-body policy differs; use a fresh output directory')
        if state['stage'] == 'complete':
            return json.loads((directory/'result.json').read_text())
    else:
        state = dict(candidate_number=number,candidate_id=candidate.get('candidate_id',identity),
            input_sha256=identity,source_sha256=fingerprint,faces=faces,stage='seed',
            leaf_policy=policy,queue=[],pending=[],bodies=[],history=[],exclusions=[],statistics={},
            started_utc=datetime.now(timezone.utc).isoformat())
        if leaf_policy is not None:
            state['terminal_branches'] = []
            state['seed_branches'] = []
        _write_checkpoint(checkpoint,state)

    from .assembly import degree_profile
    state['degree_profile'] = degree_profile(faces)
    state['geometry_policy'] = ('embedding during growth; exact strict kernel at closure'
                                if leaf_policy is None else 'embedding during growth; closed-kernel leaf policy')
    progress('candidate degree profile',**state['degree_profile'])

    def halt(operation,reason,*,branch=None,item=None,details=None):
        # Keep the parent queue untouched until its entire expansion succeeds.
        # A failed child is recorded too, so no exact input needs reconstruction
        # merely to diagnose a missing decision. Halted work is never skipped.
        failure = dict(candidate_number=number,branch=branch,operation=operation,
                       reason=str(reason),interrupted_stage=state['stage'])
        if item is not None:
            failure['state'] = item
        if details is not None:
            failure['details'] = details
        state['halt'] = failure
        state['pending'] = [failure]
        state['stage'] = 'halted'
        _write_checkpoint(checkpoint,state)
        progress('stopped',branch=branch,operation=operation,reason=str(reason),checkpoint=str(checkpoint))
        raise UnresolvedCase(number,branch,operation,str(reason),checkpoint)

    if state['stage'] == 'seed':
        # No seed work is committed until its complete pose bank and geometry
        # are resolved. An ordinary interruption reruns this transaction.
        state['queue'] = []
        state['exclusions'] = []
        try:
            # In the public fold portfolio this lane is an analytic corona
            # construction. It cannot silently escalate to a generic seed solve.
            seed = find_seed(faces,None if leaf_policy is not None else GenericSeedBackend(algebra_seconds),progress)
            atomic_json(directory/'seed.json',dict(seed,poses=[dict(id=p['id'],points=encode_points(p['points']))
                                                         for p in seed.get('poses',[])]))
        except Undecided as error:
            halt('seed realization search',error)
        except Exception as error:
            halt('seed realization search', f'{type(error).__name__}: {error}')
        if seed.get('exhaustive') is not True:
            halt('seed realization search',seed.get('reason','Seed realization space unresolved'),details=seed)
        stats = Counter(metric_poses=len(seed['poses']))
        state['seed_minimum_proved'] = seed['minimum_proved']
        state['seed_faces'] = seed['face_indices']
        for pose in seed['poses']:
            points = pose['points']
            item = dict(id='S'+pose['id'],points=encode_points(points),face_indices=seed['face_indices'],depth=0)
            operation = 'seed mirror selection'
            try:
                if not _mirror_representative(points,a):
                    stats['mirror_partners_deferred'] += 1
                    continue
                operation = 'seed geometry'
                cert = certify(points,faces,seed['face_indices'],a)
                if cert['status'] == 'excluded':
                    stats['seed_geometric_exclusions'] += 1
                    state['exclusions'].append(dict(stage='seed',pose=pose['id'],certificate=cert))
                    continue
                item.update(center=cert.get('center_rational'),geometry=compact(cert))
                if cert['status'] != 'certified':
                    halt(operation,cert.get('reason','Seed geometry unresolved'),
                         branch=item['id'],item=item,details=cert)
                operation = 'seed coordinate normalization'
                points = {v:tuple(a.simplify(x) for x in xyz) for v,xyz in points.items()}
                item['points'] = encode_points(points)
            except UnresolvedCase:
                raise
            except Exception as error:
                halt(operation,f'{type(error).__name__}: {error}',branch=item['id'],item=item)
            state['queue'].append(item)
            live_points[id(item)] = dict(points)
            stats['proper_seed_representatives'] += 1
        state['statistics']['seed'] = dict(stats)
        if leaf_policy is not None:
            state['seed_branches'] = [item['id'] for item in state['queue']]
        state['stage'] = 'growth'
        progress('seed ready',**dict(stats),minimum_proved=seed['minimum_proved'])
        _write_checkpoint(checkpoint,state)

    while state['queue']:
        item = state['queue'][0]  # Retained until this whole expansion commits.
        operation = 'fragment coordinate decoding'
        failing = item
        try:
            points = live_points.get(id(item))
            if points is None:
                points = read_points(item['points'])
                live_points[id(item)] = points
            ids = item['face_indices']
            operation = 'fragment geometry'
            a.prepare_field(points,maximum_degree=16)
            if item.get('geometry',{}).get('status') != 'certified':
                cert = certify(points,faces,ids,a)
                if cert['status'] == 'excluded':
                    state['exclusions'].append(dict(branch=item['id'],certificate=cert))
                    if leaf_policy is not None:
                        state['history'].append(dict(branch=item['id'],depth=item['depth'],
                            method='fragment embedding',child_branches=[],retained_children=0))
                    state['queue'].pop(0)
                    live_points.pop(id(item),None)
                    _write_checkpoint(checkpoint,state)
                    continue
                if cert['status'] != 'certified':
                    halt(operation,cert.get('reason','Geometry unresolved'),branch=item['id'],item=item,details=cert)
                item['geometry'],item['center'] = compact(cert),cert.get('center_rational')
            operation = 'augmentation'
            extension = augment(points,faces,ids,a,algebra_seconds,progress)
            if not extension.get('class_excluded') and extension.get('status') in ('finite', 'empty'):
                operation = 'augmentation completeness'
                require_complete(extension, 'Finite augmentation')
            if extension.get('class_excluded'):
                # An independently realized prescribed piece belongs to every
                # realization of this combinatorial class. Its exhaustive empty
                # bank therefore excludes all parent branches, not just this one.
                # A failed placement relative to this parent has no such scope.
                operation = 'class exclusion validation'
                if (extension.get('class_excluded') is not True or
                        extension.get('complete') is not True or
                        extension.get('status') not in ('empty','finite') or
                        extension.get('poses') != [] or not extension.get('proof')):
                    halt(operation,'Class-wide exclusion lacks a complete empty-bank proof',
                         branch=item['id'],item=item,details=json_value(extension))
                if state['bodies']:
                    halt('class exclusion integrity',
                         'An exhaustive class exclusion contradicts already certified bodies',
                         branch=item['id'],item=item,details=json_value(extension))
                exclusion = dict(scope='combinatorial class',complete=True,
                    branch=item['id'],method=extension.get('method','augmentation'),
                    proof=extension['proof'],discarded_queued_branches=len(state['queue']))
                if leaf_policy is not None:
                    exclusion['discarded_branches'] = [entry['id'] for entry in state['queue']]
                proof_file = directory/'class-exclusion.json'
                atomic_json(proof_file,exclusion)
                state['class_exclusion'] = exclusion
                state['exclusions'].append(exclusion)
                state['history'].append(dict(branch=item['id'],depth=item['depth']+1,
                    method=extension.get('method','augmentation'),pivot=extension.get('pivot'),
                    added_faces=[],metric_placements=0,retained_children=0,
                    class_excluded=True,skipped_hotter_vertices=[]))
                if leaf_policy is not None:
                    state['history'][-1].update(child_branches=[],discarded_branches=exclusion['discarded_branches'])
                state['queue'] = []
                live_points.clear()
                _write_checkpoint(checkpoint,state)
                progress('class excluded',branch=item['id'],
                         discarded_queued_branches=exclusion['discarded_queued_branches'],
                         proof_file=str(proof_file))
                break
            if extension['status'] == 'closed' and leaf_policy is not None:
                operation = 'fixed-label closed-body decision'
                if set(ids) != set(range(len(faces))) or set(points) != set().union(*map(set,faces)):
                    halt(operation,'Incomplete face or vertex coverage',branch=item['id'],item=item)
                embedding = item.get('geometry') or {}
                if embedding.get('status') != 'certified' or embedding.get('proper_embedding') is not True:
                    halt(operation,'Missing full-body embedding decision',branch=item['id'],item=item)
                decision = leaf_policy(faces,points,a,progress=progress)
                if not isinstance(decision,dict):
                    halt(operation,'Malformed leaf decision',branch=item['id'],item=item)
                row = dict(branch=item['id'],status=decision.get('status'),embedding=embedding)
                if row['status'] == 'admissible':
                    body = decision['body']
                    labels = sorted(points)
                    values = body['squared_distances_exact']
                    if (body.get('vertex_order') != labels or not isinstance(values,list)
                            or not all(isinstance(v,str) for v in values)
                            or len(values) != len(labels)*(len(labels)-1)//2):
                        halt(operation,'Incomplete labeled metric',branch=item['id'],item=item)
                    old = next((b for b in state['bodies'] if b['squared_distances_exact']==values),None)
                    if old is None:
                        body = dict(body,id=len(state['bodies'])+1)
                        state['bodies'].append(body)
                        row['pose'] = body['id']
                    else:
                        row.update(status='duplicate',pose=old['id'])
                elif row['status'] == 'excluded' and decision.get('evidence') is not None:
                    row.update(reason=decision.get('reason'),evidence=decision['evidence'])
                    state['exclusions'].append(dict(stage=operation,**row))
                else:
                    halt(operation,decision.get('reason','Closed body remains unresolved'),
                         branch=item['id'],item=item,details=decision)
                if row['status'] in ('excluded','duplicate'):
                    row['points'] = item['points']
                state['terminal_branches'].append(row)
                progress('closed labeled metric',branch=item['id'],status=row['status'])
            elif extension['status'] == 'closed':
                operation = 'closed body star centre'
                progress('closed body star-centre search',branch=item['id'],
                         vertices=len(points),faces=len(ids))
                geometry = certify_closed(points,faces,a,progress=progress)
                state['statistics']['closed_kernel_tests'] = state['statistics'].get('closed_kernel_tests',0)+1
                if geometry['status'] == 'excluded':
                    state['exclusions'].append(dict(branch=item['id'],stage='closed star centre',
                                                    certificate=geometry))
                    state['statistics']['closed_kernel_exclusions'] = state['statistics'].get('closed_kernel_exclusions',0)+1
                    progress('closed body excluded',branch=item['id'],reason=geometry.get('reason'))
                elif geometry['status'] != 'certified':
                    halt(operation,geometry.get('reason','Closed kernel decision unresolved'),
                         branch=item['id'],item=item,details=geometry)
                else:
                    item['geometry'] = compact(geometry)
                    item['center'] = geometry.get('center_rational',geometry.get('center_exact'))
                    operation = 'final body validation'
                    progress('closed body validation',branch=item['id'],vertices=len(points),faces=len(ids))
                    validation = validate_body(faces,points,a,item['geometry'])
                    if validation['status'] != 'certified':
                        halt(operation,validation.get('reason','Body validation unresolved'),
                             branch=item['id'],item=item,details=validation)
                    body = dict(id=item['id'],points=item['points'],depth=item['depth'],
                                geometry=item['geometry'],validation=validation)
                    state['bodies'].append(body)
                    body_points[id(body)] = dict(points)
                    progress('closed body',body=len(state['bodies']),growth_steps=item['depth'])
            elif extension['status'] == 'finite':
                children = []
                exclusions = [dict(branch=item['id'],stage='metric',details=failure)
                              for failure in extension.get('failures',[])]
                # Preserve complete optional rejection evidence with its exact
                # parent. This is branch-local, never a class-wide assertion.
                if not extension['poses'] and extension.get('proof'):
                    proof_file = directory/f"branch-exclusion-{len(state['history'])+1:06d}.json"
                    evidence = dict(scope='anchored parent branch',complete=True,
                        branch=item['id'],method=extension.get('method','augmentation'),
                        anchor_faces=ids,anchor_points=item['points'],
                        proof=json_value(extension['proof']))
                    atomic_json(proof_file,evidence)
                    exclusions.append(dict(branch=item['id'],stage='complete regional exclusion',
                        method=extension.get('method'),proof_file=str(proof_file)))
                for index,pose in enumerate(extension['poses']):
                    q = pose['points']
                    new_ids = extension['face_indices']
                    child = dict(id=f"{item['id']}.{item['depth']+1}:{pose.get('id',index)}",
                                 points=encode_points(q),face_indices=new_ids,depth=item['depth']+1)
                    operation = 'augmentation geometry'
                    failing = child
                    if extension['method'] == 'component assembly':
                        progress('assembly placement geometry',placement=index+1,
                                 placements=len(extension['poses']),branch=child['id'])
                    a.prepare_field(q,maximum_degree=16)
                    cert = certify(q,faces,new_ids,a)
                    if extension['method'] == 'component assembly':
                        progress('assembly placement checked',placement=index+1,
                                 status=cert['status'],reason=cert.get('reason'))
                    child.update(center=cert.get('center_rational'),geometry=compact(cert))
                    if cert['status'] == 'excluded':
                        exclusions.append(dict(branch=child['id'],stage='geometry',certificate=cert))
                    elif cert['status'] != 'certified':
                        halt(operation,cert.get('reason','Geometry unresolved'),
                             branch=child['id'],item=child,details=cert)
                    else:
                        children.append(child)
                        live_points[id(child)] = dict(q)
                history = dict(branch=item['id'],depth=item['depth']+1,
                    method=extension['method'],pivot=extension.get('pivot'),
                    added_faces=sorted(set(extension['face_indices'])-set(ids)),
                    metric_placements=len(extension['poses']),retained_children=len(children),
                    skipped_hotter_vertices=extension.get('hotter_vertices_skipped',[]))
                if leaf_policy is not None:
                    history['child_branches'] = [child['id'] for child in children]
                state['queue'].extend(children)
                state['exclusions'].extend(exclusions)
                state['history'].append(history)
                progress('growth',step=item['depth']+1,faces=len(extension['face_indices']),
                         placements=len(extension['poses']),survivors=len(children),method=extension['method'])
            else:
                halt(extension.get('method','augmentation'),
                     extension.get('reason','Relative realization space unresolved'),
                     branch=item['id'],item=item,details=json_value(extension))
        except UnresolvedCase:
            raise
        except Exception as error:
            halt(operation,f'{type(error).__name__}: {error}',branch=failing['id'],item=failing)
        state['queue'].pop(0)
        live_points.pop(id(item),None)
        _write_checkpoint(checkpoint,state)

    if leaf_policy is not None:
        result = dict(complete=True,status='complete',realizations=state['bodies'],
                      terminal_branches=state['terminal_branches'],pending_branches=0,
                      equivalence=policy,topology=topology,statistics=state['statistics'],
                      input_sha256=identity,source_sha256=fingerprint,
                      elapsed_seconds=time.monotonic()-begun)
        atomic_json(directory/'result.json',result)
        state['stage'] = 'complete'
        _write_checkpoint(checkpoint,state)
        progress('finished',complete=True,srp_count=len(state['bodies']),pending=0)
        return result
    try:
        progress('candidate congruence',labelled_bodies=len(state['bodies']))
        congruence = classify(faces,[dict(b,points=body_points[id(b)] if id(b) in body_points
                                        else read_points(b['points'])) for b in state['bodies']],a)
    except Exception as error:
        halt('final congruence',f'{type(error).__name__}: {error}')
    if not congruence.get('complete'):
        halt('final congruence',congruence.get('reason','Final congruence unresolved'),details=congruence)
    result = dict(candidate_number=number,candidate_id=state['candidate_id'],
        complete=True,status='complete',topology=topology,
        certified_realizations=congruence['representatives'],congruence=congruence,
        srp_count=congruence['orientation_preserving_class_count'],
        count_is_exact=True,pending_branches=0,
        completed_labelled_bodies=len(state['bodies']),
        seed_minimum_proved=state.get('seed_minimum_proved'),seed_faces=state.get('seed_faces'),
        statistics=state['statistics'],growth_expansions=len(state['history']),
        maximum_growth_depth=max([x['depth'] for x in state['history']]+[0]),
        fm_calls=sum(x['method']=='FM' for x in state['history']),
        component_assembly_calls=sum(x['method']=='component assembly' for x in state['history']),
        degree_profile=state['degree_profile'],
        class_excluded=bool(state.get('class_exclusion')),
        class_exclusion=state.get('class_exclusion'),
        geometry_policy=state['geometry_policy'],
        closed_kernel_tests=state['statistics'].get('closed_kernel_tests',0),
        closed_kernel_exclusions=state['statistics'].get('closed_kernel_exclusions',0),
        elapsed_seconds=time.monotonic()-begun,
        full_body_geometry_inputs=False,orientation_convention='orientation-preserving isometry; chiral mirrors included',
        input_sha256=identity,source_sha256=fingerprint)
    atomic_json(directory/'result.json',result)
    state['stage'] = 'complete'
    atomic_json(checkpoint,state)
    progress('finished',complete=True,srp_count=result['srp_count'],pending=0)
    return result
