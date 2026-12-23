"""Shared cell evaluator and parallel scheduler for the proper-piece cover.

One parent owns the frontier, certified root bank, and atomic checkpoint.  Spawned
workers build their numerical context once and evaluate bounded batches.  A job
remains in the saved frontier until its entire response is committed.  Lost or
interrupted jobs therefore repeat work, never lose configurations.  This module
introduces no exclusion rule. Every worker count uses Context.cell exclusively.
"""
from collections import Counter
from itertools import product
from functools import wraps
from pathlib import Path
import argparse
import hashlib
import heapq
import json
import math
import multiprocessing as mp
from multiprocessing.connection import wait
import os
import signal
import time

from flint import ctx
import proper_piece_cover as serial
import runtime


def encode_root(root):
    return {**root, 'box': [serial.encode_ball(v) for v in root['box']]}


def decode_root(root):
    return {**root, 'box': [serial.decode_ball(v) for v in root['box']]}


class Context:
    """Persistent worker state; the parent also uses it for planning and hints."""
    def __init__(self, faces, options):
        ctx.prec = options['precision']
        self.model = serial.SignedPiece(faces, base_face=options['base_face'],
            precision=options['precision'], extension_faces=options['extension_faces'])
        self.analytic = serial.AnalyticPiece(self.model, hessian=True)
        self.circle = serial.FixedTriangleCircle(self.model)
        self.circle_stages = [stage for stage in self.circle.schemes
                              if self.circle.deterministic_prefix.get(stage)]
        self.stages = [i for i, step in enumerate(self.model.steps) if step['kind'] == 'sphere'][:2]
        self.closure = self.original = None
        self.closure_error = None
        try:
            self.closure = serial.Closure(self.model.faces, self.model.base, self.model.proper_stars)
            self.original = serial.Closure(self.model.faces, self.model.base)
            if self.closure.variables != self.original.variables:
                raise ValueError('incompatible original and strengthened closure coordinates')
        except (StopIteration, ValueError, NotImplementedError) as exc:
            self.closure = self.original = None
            self.closure_error = type(exc).__name__+': '+str(exc)
        self.root_finder = (serial.RootProposals(self.closure) if self.original is not None
            and len(self.original.rows) == self.original.n else None)
        self.reflection = (serial.reflection_recovery.verify(self.model, self.original, self.closure)
            if self.original is not None else dict(supported=False, reason='No compatible coordinate closure'))
        self.normalized = bool(options['reflection_normalization'] and self.reflection['supported'])
        self.reduction = dict(requested=options['reflection_normalization'], active=self.normalized,
            verification=self.reflection, representative_condition='first_chart_sign * t1 >= 0'
            if self.normalized else None, boundary_retained=True, full_root_restoration=self.normalized)
        self.roots, self.root_keys, self.seen = [], set(), set()
        self.signature = json.loads(json.dumps(dict(faces=self.model.faces,
            selected_plan=self.model.selected, sphere_sign_stages=self.stages,
            closure_variables=None if self.closure is None else self.closure.variables,
            extension_faces=self.model.extension_faces, precision=options['precision'],
            reflection_normalization=self.reduction)))

    def register(self, root):
        """Keep exact boxes and generate reflection indices in this owner bank."""
        added = []
        key = serial.root_box_key(root['box'])
        if key not in self.root_keys:
            self.root_keys.add(key)
            self.roots.append(root)
            added.append(root)
        self.last_reflected_added = 0
        if self.normalized:
            source_index = next(i for i, r in enumerate(self.roots)
                                if serial.root_box_key(r['box']) == key)
            candidate = serial.reflection_recovery.mirror_neighborhood(
                root, self.reflection, source_index=source_index)
            mirror_key = serial.root_box_key(candidate['box'])
            if mirror_key not in self.root_keys:
                self.root_keys.add(mirror_key)
                self.roots.append(candidate)
                added.append(candidate)
                self.last_reflected_added = 1
        return added

    def cell(self, domain, options, deadline, should_stop=lambda: False):
        """The sole implementation of v73 necessary tests and bisection."""
        model, closure, original = self.model, self.closure, self.original
        charts, bounds = domain['charts'], domain['bounds']
        answer = model.evaluate_domain(domain, return_points=True)
        branches = [b for b in answer.get('survivors', []) if serial._compatible(domain, b)]
        allowed_paths = []
        for branch in branches:
            signs = {row['stage']: row['sign'] for row in branch.get('signs', [])}
            signs.update(dict(domain['signs']))
            allowed_paths.append(signs)
        unresolved, roots_added, seen_added = [], [], []
        counts, reasons = Counter(), Counter()
        if answer['excluded'] or not branches:
            counts['forward_excluded'] += 1
            reasons[answer.get('reason', 'selected sphere-sign domain excluded')] += 1
        for branch in branches:
            derivative = None
            if serial._width(domain) <= options['analytic_width']:
                counts['analytic_calls'] += 1
                derivative = self.analytic.contract(charts, bounds, branch, allowed_paths=allowed_paths)
                if derivative['excluded']:
                    counts['analytic_excluded'] += 1
                    continue
                branch = branch|dict(points_arb=derivative['points_arb'])
            if closure is not None:
                coordinate_box = closure.point_box(branch['points_arb'])
                if max(float(v.rad()) for v in coordinate_box) <= options['lifted_radius']:
                    counts['lifted_calls'] += 1
                    result = closure.contract(coordinate_box, iterations=3)
                    if result['excluded']:
                        counts['lifted_excluded'] += 1
                        continue
                    coordinate_box = result['box']
                contained = any(all(a.contains(b) for a, b in zip(r['box'], coordinate_box)) for r in self.roots)
                if (not contained and self.root_finder is not None
                        and max(float(v.rad()) for v in coordinate_box) <= options['lifted_radius']
                        and not serial.overlaps_root_neighborhood(coordinate_box, self.roots)
                        and time.monotonic() < deadline):
                    key = hashlib.sha256(json.dumps(['adaptive', [serial.encode_ball(v)
                        for v in coordinate_box]], sort_keys=True).encode()).hexdigest()
                    if key not in self.seen:
                        proposal = self.root_finder.propose([float(v.mid()) for v in coordinate_box], max_evaluations=40)
                        self.seen.add(key)
                        seen_added.append(key)
                        counts['adaptive_root_attempts'] += 1
                        if proposal is not None and any(all(a.contains(float(v))
                                for a, v in zip(r['box'], proposal)) for r in self.roots):
                            proposal = None
                        found = None
                        if proposal is not None:
                            found = next((r for radius in (.001, .0003, .0001, .00003, .00001, .000003, .000001)
                                if time.monotonic() < deadline and (r := serial.certify_metric_root(
                                    original, center=proposal, radius=radius)) is not None), None)
                        if found is not None:
                            if not any(all(a.contains(b) for a, b in zip(r['box'], found['box'])) for r in self.roots):
                                new = self.register(found|dict(origin='adaptive numerical proposal with proved inclusion'))
                                roots_added.extend(new)
                                counts['adaptive_root_neighborhoods'] += len(new)
                                counts['reflected_root_neighborhoods'] += self.last_reflected_added
                            contained = any(all(a.contains(b) for a, b in zip(r['box'], coordinate_box)) for r in self.roots)
                if contained:
                    counts['root_branches'] += 1
                    continue
            unresolved.append(derivative)
        if unresolved:
            for stage in self.circle_stages:
                if should_stop() or time.monotonic() >= deadline:
                    break
                # Only the recomputed unconditioned prefix authorizes a proof.
                if not any(self.circle.trigger(branch['points_arb'], stage) is not None
                           for branch in branches):
                    counts['circle_trigger_skips'] += 1
                    continue
                relaxation = self.circle.exclude_domain(
                    domain, stage, seconds=min(1., max(0., deadline-time.monotonic())),
                    should_stop=lambda: should_stop() or time.monotonic() >= deadline)
                counts['circle_seconds'] += relaxation.get('seconds', 0.)
                if relaxation.get('angle_cells', 0):
                    counts['circle_attempts'] += 1
                    counts['circle_angle_cells'] += relaxation['angle_cells']
                if relaxation['excluded']:
                    counts['circle_excluded'] += 1
                    counts['circle_cached_exclusions'] += int(relaxation.get('cache_hit', False))
                    unresolved.clear()
                    break
        children, parked = [], []
        if not unresolved:
            counts['resolved_domains'] += 1
        else:
            narrowed = serial.contraction_bounds(bounds, unresolved)
            contracted = domain|dict(bounds=narrowed)
            if narrowed != bounds:
                counts['parameter_contractions'] += 1
            if domain['depth'] >= options['maxdepth']:
                parked.append(contracted)
                counts['depth_limit'] += 1
            else:
                widths = [narrowed[1]-narrowed[0], narrowed[3]-narrowed[2]]
                axis = 0 if widths[0] >= widths[1] else 1
                i = 2*axis
                midpoint = (narrowed[i]+narrowed[i+1])/2
                if not narrowed[i] < midpoint < narrowed[i+1]:
                    parked.append(contracted)
                    counts['parameter_float_limit'] += 1
                else:
                    for side in (0, 1):
                        child_bounds = list(narrowed)
                        child_bounds[i+1 if side == 0 else i] = midpoint
                        children.append(contracted|dict(bounds=child_bounds, depth=domain['depth']+1))
        counts['domains'] += 1
        return dict(children=children, parked=parked, counts=dict(counts), reasons=dict(reasons),
                    roots=[encode_root(r) for r in roots_added], seen=seen_added)


def worker_main(connection, stop_event, faces, options):
    signal.signal(signal.SIGINT, signal.SIG_IGN)
    try:
        context = Context(faces, options)
        connection.send(dict(kind='ready', signature=context.signature))
        while not stop_event.is_set():
            if not connection.poll(.05):
                continue
            job = connection.recv()
            if job['kind'] == 'stop':
                break
            for root in job['roots']:
                context.register(decode_root(root))
            context.seen.update(job['seen'])
            results = []
            for domain in job['domains']:
                if stop_event.is_set() or time.monotonic() >= job['deadline']:
                    break
                results.append(context.cell(domain, options, job['deadline'], should_stop=stop_event.is_set))
            connection.send(dict(kind='result', job=job['job'], results=results))
    except BaseException as exc:
        try:
            connection.send(dict(kind='error', error=type(exc).__name__+': '+str(exc)))
        except (OSError, EOFError):
            pass
    finally:
        connection.close()


def _preserve_precision(function):
    @wraps(function)
    def call(*args, **kwargs):
        with ctx.workprec(ctx.prec):
            return function(*args, **kwargs)
    return call


@_preserve_precision
def run(faces, output, *, workers=1, batch_size=4, seconds=90., base_face=None,
        precision=128, resume=False, maxdepth=40, cell_limit=None, analytic_width=.0625,
        lifted_radius=.25, progress_seconds=20., checkpoint_seconds=30.,
        extension_faces=None, reflection_normalization=True, root_proposals=(),
        certified_neighborhood_hints=()):
    """Single-checkpoint parent scheduler; worker count may change on resume."""
    if workers < 1 or batch_size < 1 or (seconds is not None and seconds < 0):
        raise ValueError('Positive workers/batch size and nonnegative time required')
    output = Path(output)
    if output.exists() != bool(resume):
        raise ValueError('Use a new output path, or resume an existing checkpoint')
    started = time.monotonic()
    deadline = math.inf if seconds is None else started+seconds
    options = dict(base_face=base_face, precision=precision, extension_faces=extension_faces,
        reflection_normalization=bool(reflection_normalization), maxdepth=maxdepth,
        analytic_width=analytic_width, lifted_radius=lifted_radius)
    context = Context(faces, options)
    # Load lazy arithmetic dependencies before binding the source inventory.
    arithmetic_runtime = runtime.identity()
    identity = dict(schema='proper-piece-sign-cover-v1', **context.signature,
        constraint_scope='standalone_fragment' if extension_faces is None else 'component_extension',
        sources=serial._source_identity(), arithmetic_runtime=arithmetic_runtime,
        numerical_libraries=dict(numpy=serial.np.__version__))
    identity = json.loads(json.dumps(identity))
    counts, reasons, queue, blocked = Counter(), Counter(), [], []
    ordinal = job_ordinal = committed = committed_jobs = 0
    prior_seconds = 0.
    save_last_seconds = save_peak_seconds = save_total_seconds = 0.
    save_count = save_domains = 0
    def push(domain):
        nonlocal ordinal
        heapq.heappush(queue, (-serial._width(domain), ordinal, domain))
        ordinal += 1
    if resume:
        saved = json.loads(output.read_text())
        if saved['identity'] != identity:
            raise ValueError('Changed input, construction, or source; resume requires the same version')
        counts.update(saved['counts']); reasons.update(saved['reasons'])
        prior_seconds = saved['seconds']
        timing = saved.get('parallel', {})
        save_last_seconds = timing.get('checkpoint_last_seconds', 0.)
        save_peak_seconds = timing.get('checkpoint_peak_seconds', 0.)
        save_total_seconds = timing.get('checkpoint_total_seconds', 0.)
        save_count = timing.get('checkpoint_saves', 0)
        save_domains = timing.get('checkpoint_domains', 0)
        context.seen.update(saved.get('seen_root_inputs', []))
        for domain in saved['frontier']:
            push(domain)
        for domain in saved['blocked_frontier']:
            push(domain) if domain['depth'] < maxdepth else blocked.append(domain)
        for row in saved['root_neighborhoods']:
            context.register(decode_root(row))
    else:
        for charts in product((-1, 1), repeat=2):
            for signs in product((-1, 1), repeat=len(context.stages)):
                first = ([0., 1.] if charts[0] == 1 else [-1., 0.]) if context.normalized else [-1., 1.]
                push(dict(charts=list(charts), bounds=first+[-1., 1.]*(2-1), depth=0,
                          signs=[list(item) for item in zip(context.stages, signs)]))
    # Hints are never trusted just because an external file calls them certified.
    for kind, supplied in [('hint', certified_neighborhood_hints), ('proposal', root_proposals)]:
        for item in supplied:
            if kind == 'proposal' and not isinstance(item, dict):
                item = dict(x=list(item))
            key = hashlib.sha256(json.dumps([kind, item], sort_keys=True).encode()).hexdigest()
            if key in context.seen or time.monotonic() >= deadline-(2*max(.01,save_last_seconds)+3.5):
                continue
            if context.original is None:
                counts['root_hints_unsupported'] += 1
                continue
            if kind == 'hint':
                found = serial.certify_metric_root(context.original, box=decode_root(item)['box'])
            else:
                item = item if isinstance(item, dict) else dict(x=list(item))
                center = item.get('x', item.get('center'))
                radii = item.get('radii', [item['radius']] if 'radius' in item else
                    [.001, .0003, .0001, .00003, .00001, .000003, .000001])
                found = next((r for radius in radii if (r := serial.certify_metric_root(
                    context.original, center=center, radius=radius)) is not None), None)
            context.seen.add(key)
            counts['root_hints_checked' if kind == 'hint' else 'root_proposals_checked'] += 1
            if found is not None:
                context.register(found|dict(origin='rechecked neighborhood hint' if kind == 'hint'
                    else 'numerical proposal with proved inclusion'))
                counts['reflected_root_neighborhoods'] += context.last_reflected_added
            else:
                counts['root_hints_unverified' if kind == 'hint' else 'root_proposals_unverified'] += 1
    processes, stop_reason, stopping = [], 'budget', [False]
    workers_stopped = False
    requeued_inflight = 0
    total_measure = 4.**2*2**len(context.stages)/(2 if context.normalized else 1)
    def inflight_domains():
        return [d for w in processes for d in w.get('domains', [])]
    def estimated_save_seconds():
        domains = len(queue)+len(blocked)+sum(len(w.get('domains', [])) for w in processes)
        growth = max(1., domains/max(1, save_domains))
        return max(.01, save_last_seconds*growth)
    def finalization_reserve():
        # Empirical scheduling allowance, not a hard timing guarantee. The
        # factor covers growth/variation; 2s drains jobs, 1s stops processes,
        # and .5s is left for the component/coordinator receipt.
        return 2*estimated_save_seconds()+3.5
    def work_deadline():
        return deadline-finalization_reserve()
    def save():
        nonlocal save_last_seconds, save_peak_seconds, save_total_seconds, save_count, save_domains
        save_started = time.monotonic()
        frontier = [item[2] for item in queue]+inflight_domains()
        complete = not frontier and not blocked
        unresolved_measure = math.fsum(serial._measure(d) for d in frontier+blocked)
        subject = ('every proper fragment' if extension_faces is None else
                   'every proper fragment extendable to the supplied component faces')
        retained = 'a retained domain or its exact reflection' if context.normalized else 'a retained domain'
        result = dict(identity=identity, status='COVERED' if complete else 'OPEN',
            coverage_complete=complete, fragment_admissibility_complete=False,
            standalone_fragment_coverage=complete and extension_faces is None,
            stop_reason='covered' if complete else stop_reason,
            scope=subject+' lies in '+retained+' or a certified metric root neighborhood',
            reflection_normalization=context.reduction,
            pending_domain_interpretation=('retained representatives and their exact reflections'
                if context.normalized else 'full parameter domain'),
            root_neighborhoods=[encode_root(r) for r in context.roots],
            root_neighborhood_count=len(context.roots), counts=dict(counts), reasons=dict(reasons),
            seen_root_inputs=sorted(context.seen), frontier=frontier, blocked_frontier=blocked,
            sign_chart_resolved_fraction=max(0., min(1., 1-unresolved_measure/total_measure)),
            configuration=options|dict(closure_unavailable=context.closure_error),
            parallel=dict(workers=workers, batch_size=batch_size,
                inflight_domains=len(inflight_domains()), dispatched_jobs=job_ordinal,
                committed_jobs=committed_jobs,
                checkpoint_owns_all_inflight_domains=True,
                workers_stopped=workers_stopped, requeued_inflight_domains=requeued_inflight))
        output.parent.mkdir(parents=True, exist_ok=True)
        temporary = output.with_name(output.name+'.tmp')
        # Encode the large frontier first. The small timing trailer is written
        # after it, so durable cumulative seconds include serialization and IO.
        parallel = result.pop('parallel')
        payload = json.dumps(result, separators=(',', ':'))
        with temporary.open('w') as stream:
            stream.write(payload[:-1])
            stream.flush()
            save_last_seconds = time.monotonic()-save_started
            save_peak_seconds = max(save_peak_seconds, save_last_seconds)
            save_total_seconds += save_last_seconds
            save_count += 1
            save_domains = len(frontier)+len(blocked)
            parallel.update(checkpoint_last_seconds=save_last_seconds,
                checkpoint_peak_seconds=save_peak_seconds,
                checkpoint_total_seconds=save_total_seconds, checkpoint_saves=save_count,
                checkpoint_domains=save_domains, finalization_reserve_seconds=finalization_reserve())
            result.update(seconds=prior_seconds+time.monotonic()-started, parallel=parallel)
            stream.write(',"seconds":'+json.dumps(result['seconds'])+
                ',"parallel":'+json.dumps(parallel,separators=(',', ':'))+'}\n')
        temporary.replace(output)
        return result
    def stop(signum, frame):
        stopping[0] = True
    old_handlers = {s: signal.signal(s, stop) for s in (signal.SIGINT, signal.SIGTERM)}
    spawn = mp.get_context('spawn')
    event = spawn.Event()
    last_save = last_progress = time.monotonic()
    # Each process uses one core even when NumPy calls a threaded BLAS build.
    environment = {name: os.environ.get(name) for name in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS',
        'MKL_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS', 'NUMEXPR_NUM_THREADS')}
    for name in environment:
        os.environ[name] = '1'
    error = None
    try:
        # An existing durable checkpoint already owns every resumed input.
        # Calibrate old fixtures once; ordinary resumes reuse their timing.
        if not resume or not save_last_seconds:
            save()
        last_save = time.monotonic()
        if queue and time.monotonic() < work_deadline() and not stopping[0] and cell_limit != 0:
            for _ in range(workers):
                parent, child = spawn.Pipe()
                process = spawn.Process(target=worker_main, args=(child, event, faces, options))
                process.start(); child.close()
                processes.append(dict(process=process, connection=parent, ready=False,
                    domains=[], root_cursor=0, sent_seen=False))
        stop_started = None
        while processes:
            now = time.monotonic()
            if stopping[0] or now >= work_deadline() or (cell_limit is not None and committed >= cell_limit):
                stop_reason = ('interrupted' if stopping[0] else 'cell budget'
                    if cell_limit is not None and committed >= cell_limit else 'budget')
                if stop_started is None:
                    stop_started = now; event.set()
            for w in processes:
                if stopping[0] or stop_started is not None or not w['ready'] or w['domains'] or not queue:
                    continue
                remaining = math.inf if cell_limit is None else cell_limit-committed-len(inflight_domains())
                take = min(batch_size, len(queue), remaining)
                if take <= 0:
                    continue
                domains = [heapq.heappop(queue)[2] for _ in range(int(take))]
                job_ordinal += 1
                w['domains'], w['job'] = domains, job_ordinal
                root_delta = [encode_root(r) for r in context.roots[w['root_cursor']:]]
                try:
                    w['connection'].send(dict(kind='batch', job=job_ordinal, domains=domains,
                        roots=root_delta, seen=sorted(context.seen) if not w['sent_seen'] else [], deadline=work_deadline()))
                except (EOFError, OSError):
                    if not stopping[0]:
                        raise
                    # Cancellation raced with dispatch; retain the whole batch.
                    break
                w['root_cursor'] = len(context.roots); w['sent_seen'] = True
            active = [w for w in processes if w['process'].is_alive() or w['connection'].poll()]
            for connection in wait([w['connection'] for w in active], timeout=.05) if active else []:
                w = next(w for w in processes if w['connection'] is connection)
                try:
                    message = connection.recv()
                except (EOFError, OSError):
                    # A group SIGTERM can kill a worker during this wait,
                    # after our handler runs but before the next loop installs
                    # stop_started. Its assigned inputs remain checkpoint-owned.
                    if stop_started is None and not stopping[0]:
                        error = RuntimeError('Worker disconnected; its entire assigned batch is retained')
                    continue
                if message['kind'] == 'ready':
                    if message['signature'] != context.signature:
                        error = RuntimeError('Worker construction or closure differs from parent')
                    w['ready'] = True
                elif message['kind'] == 'error':
                    error = RuntimeError('Worker evaluation failed: '+message['error'])
                elif message['kind'] == 'result':
                    if message['job'] != w.get('job') or len(message['results']) > len(w['domains']):
                        error = RuntimeError('Worker response does not match its assigned batch')
                        continue
                    # Roots and all derived children enter the same atomic commit.
                    for result in message['results']:
                        for root in result['roots']:
                            context.register(decode_root(root))
                        for domain in result['children']:
                            push(domain)
                        blocked.extend(result['parked'])
                        context.seen.update(result['seen'])
                        counts.update(result['counts']); reasons.update(result['reasons'])
                        committed += 1
                    for domain in w['domains'][len(message['results']):]:
                        push(domain)
                    w['domains'] = []
                    committed_jobs += 1
            if error is not None:
                stop_reason = 'evaluation error: '+str(error)
                event.set()
                break
            if stop_started is None and not stopping[0] and any(not w['process'].is_alive() for w in processes):
                error = RuntimeError('Worker exited unexpectedly; assigned domains retained')
                stop_reason = 'evaluation error: '+str(error)
                event.set(); break
            now = time.monotonic()
            if now-last_progress >= progress_seconds:
                print(f"domains {counts['domains']}  pending {len(queue)+len(blocked)+len(inflight_domains())}  root neighborhoods {len(context.roots)}  workers {workers}", flush=True)
                last_progress = now
            domains_now = len(queue)+len(blocked)+sum(len(w.get('domains', [])) for w in processes)
            # Small initial checkpoints are dominated by fixed metadata cost.
            # Re-measure after substantial growth, at most once per second,
            # rather than scaling that startup overhead across the whole run.
            recalibrate = (now-last_save >= 1. and domains_now >= 4*max(1, save_domains))
            if (stop_started is None and (now-last_save >= checkpoint_seconds or recalibrate)
                    and now < work_deadline()-estimated_save_seconds()):
                save(); last_save = time.monotonic()
            if not queue and not inflight_domains():
                if blocked: stop_reason = 'retained depth or float limit'
                break
            if stop_started is not None and (not inflight_domains() or now-stop_started >= 2):
                break
    except KeyboardInterrupt:
        stop_reason = 'interrupted'
    except BaseException as exc:
        error = exc
        stop_reason = 'evaluation error: '+type(exc).__name__
    finally:
        event.set()
        # Uncommitted worker results never replace their assigned inputs.
        # Requeue those inputs, then stop workers and make ONE final commit.
        for w in processes:
            for domain in w['domains']:
                push(domain); requeued_inflight += 1
            w['domains'] = []
            if w['process'].is_alive():
                w['process'].terminate()
        cleanup_deadline = time.monotonic()+.5
        for w in processes:
            w['process'].join(timeout=max(0., cleanup_deadline-time.monotonic()))
        for w in processes:
            if w['process'].is_alive():
                w['process'].kill()
        cleanup_deadline = time.monotonic()+.5
        for w in processes:
            w['process'].join(timeout=max(0., cleanup_deadline-time.monotonic()))
            w['connection'].close()
        workers_stopped = all(not w['process'].is_alive() for w in processes)
        if not workers_stopped and error is None:
            error = RuntimeError('Cover worker cleanup incomplete; all assigned inputs retained')
            stop_reason = 'worker cleanup incomplete'
        result = save()
        for name, previous in environment.items():
            if previous is None: os.environ.pop(name, None)
            else: os.environ[name] = previous
        for signum, handler in old_handlers.items(): signal.signal(signum, handler)
    if error is not None:
        raise error
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('input', type=Path)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--workers', type=int, default=1)
    parser.add_argument('--batch-size', type=int, default=4)
    parser.add_argument('--seconds', type=float, default=90.)
    parser.add_argument('--base-face', type=int)
    parser.add_argument('--precision', type=int, default=128)
    parser.add_argument('--maxdepth', type=int, default=40)
    parser.add_argument('--resume', action='store_true')
    parser.add_argument('--cell-limit', type=int)
    parser.add_argument('--checkpoint-seconds', type=float, default=30.)
    parser.add_argument('--progress-seconds', type=float, default=20.)
    parser.add_argument('--extension-faces', type=Path)
    parser.add_argument('--no-reflection-normalization', action='store_true')
    args = parser.parse_args()
    faces = json.loads(args.input.read_text())
    if isinstance(faces, dict): faces = faces['faces']
    extension = json.loads(args.extension_faces.read_text()) if args.extension_faces else None
    if isinstance(extension, dict): extension = extension['faces']
    result = run(faces, args.output, workers=args.workers, batch_size=args.batch_size,
        seconds=args.seconds, base_face=args.base_face, precision=args.precision,
        maxdepth=args.maxdepth, resume=args.resume, cell_limit=args.cell_limit,
        checkpoint_seconds=args.checkpoint_seconds, progress_seconds=args.progress_seconds,
        extension_faces=extension, reflection_normalization=not args.no_reflection_normalization)
    print(json.dumps({k: result[k] for k in ('status', 'coverage_complete', 'root_neighborhood_count',
        'counts', 'sign_chart_resolved_fraction', 'seconds', 'stop_reason')}, indent=2), flush=True)
    return 0 if result['coverage_complete'] else 2


if __name__ == '__main__':
    raise SystemExit(main())
