"""Exact enumeration in the fold coordinates of a compiled whole-body construction.

Enumerate the projective circle coordinates via (cos,sin). For each occupied
seed, exhaust all admissible gauge-fixed poses above that seed before blocking
the seed itself. Auxiliary heights, center and exposure witnesses are never
counted as different bodies.
"""
from functools import lru_cache
from fractions import Fraction
from hashlib import sha256
from itertools import product
import fcntl
import json
import math
import subprocess
import tempfile
from pathlib import Path
import sys
from time import monotonic

HERE = Path(__file__).resolve().parent
V8 = HERE.parent / 'regular-face-enumerator-v8'
V9 = HERE.parent / 'regular-face-enumerator-v9'
V12 = HERE.parent / 'regular-face-fold-intersections-v12'
sys.dont_write_bytecode = True
for directory in (V8, V9, V12):
    if str(directory) not in sys.path:
        sys.path.append(str(directory))

from exact import ADMISSIBILITY, algebraic_value, approximate, atomic_json, z
from exact_pair import exact_bounds
from radial import classify, symbolic_groups
from shared import source_digest
from universal_exact.model import orient, turn


def exact_number(value):
    return z.is_rational_value(value) or z.is_algebraic_value(value)


@lru_cache(None)
def physical_corner(n):
    """Use the isolated physical 2*cos(2*pi/n), then the unique positive cot(pi/n)."""
    conditions = []
    cosine = turn(n, conditions)
    if conditions:
        solver = z.Tactic('qfnra-nlsat').solver()
        solver.add(*conditions)
        if solver.check() != z.sat:
            raise ArithmeticError('Could not select regular polygon constant')
        cosine = solver.model().eval(cosine)
    cotangent = z.simplify(z.Sqrt((2+cosine)/(2-cosine)))
    if not exact_number(cosine) or not exact_number(cotangent):
        raise ArithmeticError('Expected exact polygon constants')
    return cosine, cotangent


@lru_cache(None)
def regular_chords(n):
    """Squared chord lengths in a unit regular n-gon indexed by cyclic separation."""
    cosine, _ = physical_corner(n)
    sequence = [z.RealVal(2), cosine]
    for _ in range(2,n//2+1):
        sequence.append(z.simplify(cosine*sequence[-1]-sequence[-2]))
    return [z.simplify((2-x)/(2-cosine)) for x in sequence]


def validate_metric(points, faces):
    """Port-independent check of every cyclic face distance for an accepted model."""
    for face in faces:
        n = len(face)
        squared_lengths = regular_chords(n)
        for j, a in enumerate(face):
            for k in range(j):
                b = face[k]
                difference = [x-y for x,y in zip(points[a],points[b])]
                value = sum((z.simplify(x*x) for x in difference), z.RealVal(0))
                target = squared_lengths[min(j-k,n-j+k)]
                if not z.is_true(z.simplify(value == target)):
                    raise ArithmeticError(f'Compiled metric disagrees on vertices {a!r}, {b!r}')


def validate_time(deadline):
    if deadline and monotonic() >= deadline:
        raise TimeoutError


def equation_solver(model, deadline=None):
    solver = z.Tactic('qfnra-nlsat').solver()
    seeds = [[z.Real(f'panel_fold_{j}_{part}') for part in ('cos','sin')]
             for j in range(len(model['seed_edges']))]
    for c,s in seeds:
        solver.add(c*c+s*s == 1)

    values = []
    for i,(op,*args) in enumerate(model['nodes']):
        if i % 32 == 0:
            validate_time(deadline)
        if op == 'int':
            value = z.RealVal(str(args[0]))
        elif op == 'var':
            name, = args
            value = (physical_corner(int(name[7:]))[1] if name.startswith('corner_')
                     else z.Real('panel_var_' + name))
        elif op in ('seedcos','seedsin'):
            value = seeds[args[0]][op == 'seedsin']
        elif op in ('+','-','*','/'):
            left, right = [values[idx] for idx in args]
            if op == '+':
                value = z.simplify(left+right)
            elif op == '-':
                value = z.simplify(left-right)
            elif op == '*' and not (exact_number(left) or exact_number(right)):
                value = z.Real(f'panel_gate_{i}')
                solver.add(value == left*right)
            elif op == '*':
                value = z.simplify(left*right)
            elif exact_number(right) and not z.is_true(z.simplify(right == 0)):
                value = z.simplify(left/right)
            else:
                value = z.Real(f'panel_gate_{i}')
                solver.add(right != 0, value*right == left)
        else:
            raise ValueError('Unknown fold-coordinate operation: '+op)
        values.append(value)

    for relation, left, right in model['assertions']:
        if relation == '=':
            solver.add(values[left] == values[right])
        elif relation == '>':
            solver.add(values[left] > values[right])
        else:
            raise ValueError('Invalid fold-coordinate relation: '+relation)
    for height in model['heights']:
        h = values[height['node']]
        solver.add(h*h == values[height['radicand']])
    points = {}
    if len(model['positions']) != len(model['labels']):
        raise ValueError('Missing coordinates in fold model')
    for j,(label,row) in enumerate(zip(model['labels'],model['positions'])):
        if len(row) != 3:
            raise ValueError('Missing Cartesian component in fold model')
        xyz = [z.Real(f'panel_point_{j}_{axis}') for axis in range(3)]
        solver.add(*[x == values[node] for x,node in zip(xyz,row)])
        points[label] = xyz
    return solver,seeds,points


def pose_diff(points, exact):
    return z.Or(*[x != v for a,row in points.items() for x,v in zip(row,exact[a])])


def seed_predicate(seeds, record):
    return z.And(*[var == algebraic_value(text)
                   for pair,numerals in zip(seeds,record['exact_cos_sin'])
                   for var,text in zip(pair,numerals)])


def exact_model_values(model, xs):
    values = [z.simplify(model.eval(v,model_completion=True)) for v in xs]
    if not all(exact_number(v) for v in values):
        raise ArithmeticError('NLSAT did not return an exact real algebraic model')
    return values


def restrict_to_cover(solver, seeds, cover):
    """Restrict the search only to a trusted necessary enclosure of every admissible seed."""
    if not cover:
        return
    if len(cover) != len(seeds):
        raise ValueError('The axis cover must contain one entry per fold')
    for (c,s), intervals in zip(seeds,cover):
        if not intervals:
            continue
        rows = []
        for chart,low,high in intervals:
            lo,hi = Fraction(low),Fraction(high)
            if chart not in (0,1) or not -1 <= lo <= hi <= 1:
                raise ValueError('Malformed compact-circle interval')
            denominator = 1+c if chart==0 else 1-c
            rows.append(z.And(c>=0 if chart==0 else c<=0, denominator>0,
                              z.RealVal(str(lo))*denominator<=s, s<=z.RealVal(str(hi))*denominator))
        solver.add(z.Or(*rows))


def tangent_axis(axis):
    """Turn isolating intervals over one half-angle into exact signed circle pairs."""
    candidates = []
    t = z.Real('panel_isolated_tangent')
    for row in axis['roots']:
        poly = z.RealVal(0)
        for coeff in reversed(row['coefficients']):
            poly = t*poly+z.RealVal(str(Fraction(coeff)))
        lo,hi = (z.RealVal(str(Fraction(x))) for x in row['interval'])
        solver = z.Tactic('qfnra-nlsat').solver()
        solver.add(poly==0,t>=lo,t<=hi)
        if solver.check()!=z.sat:
            raise ValueError('The certified tangent interval has no root')
        value = solver.model().eval(t,model_completion=True)
        solver.add(t!=value)
        if solver.check()!=z.unsat or not exact_number(value):
            raise ValueError('The certified tangent interval did not isolate a single real root')
        den = 1+value*value
        pair = (z.simplify((1-value*value)/den),z.simplify(2*value/den))
        if not any(all(z.is_true(z.simplify(a==b)) for a,b in zip(pair,other)) for other in candidates):
            candidates.append(pair)
    if axis['infinity_possible']:
        candidates.append((z.RealVal(-1),z.RealVal(0)))
    return candidates


def finite_tangent_cover(model,reduction):
    if reduction is None or reduction.get('status')!='finite':
        return None
    from univariate import model_digest
    if (reduction.get('faces_sha256') != model['faces_sha256']
            or reduction.get('model_sha256') != model_digest(model)):
        raise ValueError('Seed reduction was derived from a different fold model')
    schema = reduction.get('schema')
    if schema=='srp-necessary-fold-roots-v13' and len(model['seed_edges'])==1:
        axes = [reduction]
    elif schema=='srp-panel-two-fold-grid-v13' and len(model['seed_edges'])==2:
        axes = reduction['axes']
        if len(axes)!=2 or any(axis.get('status')!='finite' for axis in axes):
            raise ValueError('The two-fold grid requires two complete necessary axes')
    else:
        raise ValueError('The finite seed cover does not match the fold model')
    candidates = list(product(*(tangent_axis(axis) for axis in axes)))
    if 'maximum_candidate_pairs' in reduction and len(candidates)!=reduction['maximum_candidate_pairs']:
        raise ValueError('Candidate count differs from the recorded finite fold grid')
    return candidates,[dict(method=schema,root_count=len(candidates),model_sha256=reduction['model_sha256'])]


def enumerate_roots(faces, model, out, *, seconds=0, cover=None, seed_reduction=None):
    if not math.isfinite(seconds) or seconds < 0:
        raise ValueError('Time budget must be finite and nonnegative')
    oriented = orient(faces)
    if model.get('faces_sha256') != sha256(json.dumps(faces,separators=(',',':')).encode()).hexdigest():
        raise ValueError('The compiled fold model belongs to a different face list')
    if set(model['labels']) != {v for f in oriented for v in f}:
        raise ValueError('The compiled fold coordinates do not cover the face list')
    out = Path(out).resolve()
    out.mkdir(exist_ok=True,parents=True)
    from univariate import model_digest
    identity = sha256(
        model_digest(model).encode()+
        Path(__file__).read_bytes()+(HERE/'fixed_seed.py').read_bytes()+
        (HERE/'rim_pins.py').read_bytes()+source_digest().encode()
    ).hexdigest()
    with (out/'.writer.lock').open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX | fcntl.LOCK_NB)
        if seconds and len(model['heights'])>=4 and seed_reduction and seed_reduction.get('status')=='finite':
            return _bounded_enumeration(oriented,model,out,seconds,identity,cover,seed_reduction)
        return _enumerate(oriented,model,out,seconds,identity,cover,seed_reduction)


def load_state(compiled,out,identity):
    checkpoint = out/'checkpoint.json'
    if checkpoint.exists():
        state = json.loads(checkpoint.read_text())
        if state['identity'] != identity:
            # This one known predecessor traversed signed words individually.
            # Its proofs and cursor remain valid in the original word order.
            from univariate import model_digest
            archived = HERE/'experiments/pre-prefix-sources'
            hashes = {'roots.py':'baf56786f9954605ec06f5046a00e9ee88003d96ff3cb0f999f7fd4614682f93',
                      'fixed_seed.py':'e49d6fdd0662d1fa6d466ee210bc4a872834dac7936d4bee0c714a79925ba861',
                      'rim_pins.py':'1d82ad60c06e97021926b6aa9ec04d657f9b29f024983f734f36221f198f38b5'}
            old = [((archived/name).read_bytes(),expected) for name,expected in hashes.items()]
            previous = sha256(model_digest(compiled).encode()+b''.join(content for content,_ in old)
                              +source_digest().encode()).hexdigest()
            if state['identity']!=previous or any(sha256(content).hexdigest()!=key for content,key in old):
                raise ValueError('Input, fold model or implementation changed; choose a fresh output directory')
            state['preceding_identity'] = previous
            state['identity'] = identity
    else:
        state = dict(identity=identity, roots=[], realizations=[], checks=0, active_geometry=[],
                     global_search_complete=False, cumulative_seconds=0)
    return state


def publish_state(out,state,reason):
    atomic_json(out/'checkpoint.json',state)
    complete = state['global_search_complete']
    listing = dict(count_is_complete=complete, equivalence='fixed labels up to all Euclidean isometries',
                   realizations=state['realizations'])
    atomic_json(out/'realizations.json',listing)
    atomic_json(out/'seed-roots.json',dict(complete=complete, roots=state['roots']))
    method = state.get('engine','exact fold-seed projection and whole-body fibers')
    result = dict(method=method,
                  global_search_complete=complete, accepted_count=len(state['realizations']),
                  accepted_seed_count=len(state['roots']), status=reason,
                  classification_status='provisional', independent_certificate_replay=False,
                  realizations_file=str(out/'realizations.json'), seeds_file=str(out/'seed-roots.json'),
                  cumulative_seconds=state['cumulative_seconds'], checks=state['checks'])
    atomic_json(out/'result.json',result)
    return result


def _bounded_enumeration(faces,compiled,out,seconds,identity,cover,seed_reduction):
    """A native algebraic-number operation can outlive an in-process clock check."""
    state = load_state(compiled,out,identity)
    if state['global_search_complete']:
        return publish_state(out,state,'complete')
    previous = state['cumulative_seconds']
    start = monotonic()
    with tempfile.TemporaryDirectory(prefix='.root-work-',dir=out) as work:
        request = Path(work)/'request.json'
        request.write_text(json.dumps(dict(faces=faces,model=compiled,out=str(out),identity=identity,
                                           cover=cover,reduction=seed_reduction,deadline=start+seconds)))
        cmd = [sys.executable,'-B',str(HERE/'root_worker.py'),str(request)]
        try:
            run = subprocess.run(cmd,capture_output=True,text=True,timeout=max(0.,start+seconds-monotonic()))
        except subprocess.TimeoutExpired:
            # subprocess.run kills and waits for the child before releasing
            # the writer lock. Its atomic prefix checkpoint remains resumable.
            state = load_state(compiled,out,identity)
            state['cumulative_seconds'] = max(state['cumulative_seconds'],previous+monotonic()-start)
            return publish_state(out,state,'complete' if state['global_search_complete'] else 'time_limit')
        if run.returncode:
            raise ArithmeticError(run.stderr.strip() or 'Bounded exact root worker failed')
    return json.loads((out/'result.json').read_text())


def _enumerate(faces, compiled, out, seconds, identity, cover,seed_reduction):
    started = monotonic()
    deadline = started+seconds if seconds else None
    state = load_state(compiled,out,identity)
    previous = state['cumulative_seconds']

    def publish(reason):
        state['cumulative_seconds'] = previous+monotonic()-started
        return publish_state(out,state,reason)

    if state['global_search_complete']:
        return publish('complete')
    publish('constructing closure equations')
    try:
        from rim_pins import square_triangle_pins
        fixed = finite_tangent_cover(compiled,seed_reduction)
        if fixed is None:
            fixed = square_triangle_pins(faces,compiled['seed_edges'])
        if fixed is not None:
            state['engine'] = 'finite circle-value cover with exact signed lifts and whole-body tests'
            from fixed_seed import enumerate_fixed
            validate_time(deadline)
            return enumerate_fixed(faces,compiled,deadline,state,*fixed,publish)
        state['engine'] = 'exact fold-seed projection and whole-body fibers'
        solver,seeds,points = equation_solver(compiled,deadline)
        if cover:
            restrict_to_cover(solver,seeds,cover)
            state['last_necessary_axis_cover'] = cover
        groups = None

        def enable_geometry(index):
            nonlocal groups
            if groups is None:
                validate_time(deadline)
                groups = symbolic_groups(points,faces)
            solver.add(*groups[index][1])

        for index in state['active_geometry']:
            enable_geometry(index)
        for item in state['realizations']:
            coords = {a:list(map(algebraic_value,item['coordinates_exact'][str(a)])) for a in points}
            solver.add(pose_diff(points,coords))
        for root in state['roots']:
            if root['fiber_exhausted']:
                solver.add(z.Not(seed_predicate(seeds,root)))

        while True:
            validate_time(deadline)
            active = next((r for r in state['roots'] if not r['fiber_exhausted']),None)
            solver.push()
            if active is not None:
                solver.add(seed_predicate(seeds,active))
            solver.set(timeout=max(1,int(1000*(deadline-monotonic()))) if deadline else 0)
            answer = solver.check()
            state['checks'] += 1
            if answer == z.sat:
                sample = solver.model()
            reason = solver.reason_unknown() if answer == z.unknown else None
            solver.pop()
            if answer == z.unsat:
                if active is None:
                    state['global_search_complete'] = True
                    return publish('complete')
                active['fiber_exhausted'] = True
                solver.add(z.Not(seed_predicate(seeds,active)))
                publish('fiber exhausted')
                continue
            if answer != z.sat:
                return publish('solver_'+str(reason))

            pose = {a:exact_model_values(sample,row) for a,row in points.items()}
            validate_metric(pose,faces)
            failure, proof = classify(pose,faces)
            if failure is not None:
                if failure in state['active_geometry']:
                    raise ArithmeticError('Concrete admissibility contradicts the active symbolic condition')
                enable_geometry(failure)
                state['active_geometry'].append(failure)
                publish('strengthened admissibility conditions')
                continue

            values = [exact_model_values(sample,row) for row in seeds]
            numerals = [[x.sexpr() for x in row] for row in values]
            if active is None:
                active = dict(id=len(state['roots'])+1, exact_cos_sin=numerals,
                              rational_enclosures=[[exact_bounds(x) for x in row] for row in values],
                              fiber_exhausted=False, realization_ids=[])
                state['roots'].append(active)
            item = dict(id=len(state['realizations'])+1, root=active['id'],
                        coordinates_exact={str(a):[x.sexpr() for x in row] for a,row in pose.items()},
                        coordinates_approx={str(a):[approximate(x) for x in row] for a,row in pose.items()},
                        admissibility=ADMISSIBILITY, geometry=proof)
            state['realizations'].append(item)
            active['realization_ids'].append(item['id'])
            solver.add(pose_diff(points,pose))
            publish('accepted exact pose')
    except TimeoutError:
        return publish('time_limit')
    except KeyboardInterrupt:
        return publish('interrupted')
