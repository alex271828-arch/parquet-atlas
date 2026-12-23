"""Incidence-only numerical proposals for regular-panel spheres.

Every proposed placement includes all labeled vertices and checks every face
chord. Discovery never proves existence, admissibility, or exhaustive coverage.
"""
import argparse
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
import hashlib
import importlib.util
import json
import math
import multiprocessing
import os
from pathlib import Path
import sys
from time import monotonic

# The inherited numerical kernel is single-threaded inside each process.
for _key in ('OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS', 'MKL_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS'):
    os.environ[_key] = '1'

HERE = Path(__file__).resolve().parent
KERNEL = HERE.parent / 'srp-realizations-v0.1'


def atomic(path, value):
    path = Path(path)
    temporary = path.with_suffix(path.suffix + '.tmp')
    temporary.write_text(json.dumps(value, indent=2, allow_nan=False) + '\n')
    temporary.replace(path)


def normalize(data):
    """Normalize labels and orient a connected closed spherical face complex."""
    cycles = data['faces']
    if not isinstance(cycles, list) or not cycles:
        raise ValueError('Expected nonempty cyclic face lists')
    kinds = {type(v) for face in cycles for v in face}
    if kinds not in ({int}, {str}):
        raise ValueError('Vertex labels must be uniformly integers or strings')
    if any(len(face) < 3 or len(set(face)) != len(face) for face in cycles):
        raise ValueError('A face must contain at least three distinct vertices')
    labels = sorted({v for face in cycles for v in face})
    index = {v: i for i, v in enumerate(labels)}
    faces = [[index[v] for v in face] for face in cycles]
    edges = defaultdict(list)
    links = defaultdict(lambda: defaultdict(list))
    for i, face in enumerate(faces):
        for j, v in enumerate(face):
            a, b = face[j-1], face[(j+1) % len(face)]
            edges[tuple(sorted((a, v)))].append((i, a < v))
            links[v][a].append(b)
            links[v][b].append(a)
    if any(len(row) != 2 for row in edges.values()) or len(labels)-len(edges)+len(faces) != 2:
        raise ValueError('Expected a closed spherical 2-manifold')
    for link in links.values():
        if any(len(row) != 2 for row in link.values()):
            raise ValueError('Invalid vertex link')
        seen, todo = set(), [next(iter(link))]
        while todo:
            v = todo.pop()
            if v not in seen:
                seen.add(v)
                todo.extend(link[v])
        if len(seen) != len(link):
            raise ValueError('Disconnected vertex link')
    adjacency = defaultdict(list)
    for (i, s), (j, t) in edges.values():
        adjacency[i].append((j, s == t))
        adjacency[j].append((i, s == t))
    flip, todo = {0: False}, [0]
    while todo:
        i = todo.pop()
        for j, different in adjacency[i]:
            parity = flip[i] ^ different
            if j not in flip:
                flip[j] = parity
                todo.append(j)
            elif flip[j] != parity:
                raise ValueError('Nonorientable face complex')
    if len(flip) != len(faces):
        raise ValueError('Disconnected face complex')
    return labels, [face[::-1] if flip[i] else face for i, face in enumerate(faces)]


def affine_model(faces):
    """Reuse the exact regular-panel recurrence before numerical optimization."""
    spec = importlib.util.spec_from_file_location('_v8_affine_model', KERNEL / 'exact_model.py')
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    field = module.get_field(tuple(sorted(set(map(len, faces)))))
    n = 1 + max(v for face in faces for v in face)
    rows = []
    for face in faces:
        a = field.one + field.u[len(face)]
        for i in range(len(face)-3):
            rows.append({v-1: c for v, c in zip(face[i:i+4], (-field.one, a, -a, field.one)) if v})
    pivots = module.echelon(rows, field)
    free = [v for v in range(n-1) if v not in pivots]
    basis = [[field.zero] * len(free) for _ in range(n)]
    for j, v in enumerate(free):
        basis[v+1][j] = field.one
    for v, row in sorted(pivots.items(), reverse=True):
        for j in range(len(free)):
            basis[v+1][j] = -sum((field.mul(c, basis[u+1][j]) for u, c in row.items() if u != v), field.zero)
    return dict(schema='srp-exact-affine-basis-v1', field=field.descriptor(), vertex_count=n,
                affine_dimension=len(free), basis=[[field.serial(v) for v in row] for row in basis])


def _worker(record, labels, path, starts, seconds, seed, worker, resume):
    # Spawned workers have an independent import namespace. No Atlas data is read.
    sys.path.insert(0, str(KERNEL))
    import numpy as np
    from scipy.optimize import least_squares
    from numerical_search import Model, Budget, screen, squared_distances

    began = monotonic()
    deadline = began + seconds
    model = Model(record)
    state = json.loads(path.read_text()) if resume and path.exists() else dict(
        proposals=[], completed_starts=0, metric_converged=0, best_residual=None, screen_failures={})
    proposals = state['proposals']
    matrices = [squared_distances(np.asarray(p['coordinates'])) for p in proposals]
    pool = [model.pack(np.asarray(p['coordinates'])) for p in proposals[:24]]
    first = state['completed_starts']
    goal = first + starts
    threshold = 1e-9

    def save(reason):
        state.update(reason=reason, worker=worker, seed=seed, elapsed_seconds=monotonic()-began,
                     search_complete=False, exactly_verified=False)
        atomic(path, state)

    def consider(points):
        distances = squared_distances(points)
        error = float(np.max(np.abs((distances[tuple(model.pairs.T)]-model.D)/model.D)))
        if not math.isfinite(error) or error > threshold:
            return
        if any(np.max(np.abs(distances-other)) < 1e-6 for other in matrices):
            return
        geometry, reason = screen(model.faces, points)
        if reason:
            failures = state['screen_failures']
            failures[reason] = failures.get(reason, 0) + 1
            return
        proposal = dict(labels=labels, coordinates=points.tolist(), numerical_geometry=geometry,
                        max_relative_squared_chord_residual=error, exactly_verified=False,
                        source=dict(worker=worker, start=state['completed_starts']))
        proposals.append(proposal)
        matrices.append(distances)
        save('running')

    save('running')
    try:
        for trial in range(first, goal):
            if monotonic() >= deadline:
                raise Budget
            rng = np.random.default_rng(np.random.SeedSequence([seed, worker, trial]))
            initial = model.start(rng, trial, pool)

            def residual(x):
                if monotonic() >= deadline:
                    raise Budget
                return model.residual(x)

            fit = least_squares(residual, initial, jac=model.jac,
                                method='lm' if len(model.D) >= len(initial) else 'trf',
                                ftol=1e-12, xtol=1e-12, gtol=1e-12, max_nfev=250)
            state['completed_starts'] = trial + 1
            error = float(np.max(np.abs(model.residual(fit.x))))
            best = state['best_residual']
            state['best_residual'] = error if best is None else min(error, best)
            if not math.isfinite(error) or error > threshold:
                if trial % 16 == 15:
                    save('running')
                continue
            state['metric_converged'] += 1
            points = model.unpack(fit.x)
            if len(pool) < 24 and np.min(squared_distances(points) + np.eye(model.n)*1e9) > 1e-8:
                pool.append(fit.x.copy())
            consider(points)
            # These alternatives are proposals. Every chord is rechecked.
            for v, neighbors in enumerate(model.metric_neighbors):
                if monotonic() >= deadline:
                    raise Budget
                if len(neighbors) != 3:
                    continue
                a, b, c = points[neighbors]
                normal = np.cross(b-a, c-a)
                norm2 = float(normal @ normal)
                if norm2 < 1e-12:
                    continue
                other = points.copy()
                other[v] -= 2*normal*np.dot(points[v]-a, normal)/norm2
                consider(other)
            if trial % 16 == 15:
                save('running')
        save('start_budget_reached')
    except Budget:
        save('time_budget_reached')
    return state


def discover(data, out, starts=256, workers=4, seconds=60., seed=0, resume=False):
    """Write resumable numeric proposals and return their explicitly incomplete summary."""
    if starts < 1 or workers < 1 or workers > 64 or not math.isfinite(seconds) or seconds <= 0 or seed < 0:
        raise ValueError('Invalid discovery resource settings')
    began = monotonic()
    labels, faces = normalize(data)
    out = Path(out)
    out.mkdir(parents=True, exist_ok=resume)
    manifest = dict(schema='srp-v8-discovery-v1', labels=labels, faces=faces, workers=workers,
                    seed=seed, source_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
                    kernel_sha256={name: hashlib.sha256((KERNEL / name).read_bytes()).hexdigest()
                                   for name in ('numerical_search.py', 'exact_model.py', 'admissibility.py',
                                                'algebraic.py', 'symmetry.py', 'provenance.py')})
    manifest_path = out / 'manifest.json'
    if manifest_path.exists():
        if json.loads(manifest_path.read_text()) != manifest:
            raise ValueError('Cannot resume with changed geometry, worker count, seed, or source')
    else:
        atomic(manifest_path, manifest)
    model_path = out / 'model.json'
    if model_path.exists():
        model = json.loads(model_path.read_text())
    else:
        model = affine_model(faces)
        atomic(model_path, model)
    record = dict(candidate=dict(faces=faces), model=model)
    allocations = [starts // workers + (i < starts % workers) for i in range(workers)]
    jobs = []
    with ProcessPoolExecutor(max_workers=min(starts, workers), mp_context=multiprocessing.get_context('spawn')) as pool:
        for worker, count in enumerate(allocations):
            if count:
                jobs.append(pool.submit(_worker, record, labels, out / f'worker-{worker}.json', count,
                                        seconds, seed, worker, resume))
        for job in jobs:
            job.result()
    import numpy as np
    proposals, distances, completed, converged = [], [], 0, 0
    for worker in range(workers):
        path = out / f'worker-{worker}.json'
        if not path.exists():
            continue
        state = json.loads(path.read_text())
        completed += state['completed_starts']
        converged += state['metric_converged']
        for proposal in state['proposals']:
            points = np.asarray(proposal['coordinates'])
            distance = np.sum((points[:, None, :]-points[None, :, :])**2, axis=2)
            if any(np.max(np.abs(distance-old)) < 1e-6 for old in distances):
                continue
            proposals.append(proposal)
            distances.append(distance)
    result = dict(schema='srp-v8-discovery-v1', status='numerical_proposals', labels=labels,
                  completed_starts=completed, metric_converged=converged, proposals=proposals,
                  proposal_count=len(proposals), elapsed_seconds=monotonic()-began,
                  search_complete=False, exactly_verified=False,
                  equivalence='Approximate labeled distance matrices modulo all Euclidean isometries',
                  scope='Numerical proposals only; a finite start budget never establishes exhaustive coverage')
    atomic(out / 'discovery.json', result)
    return result


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('input', type=Path)
    p.add_argument('out', type=Path)
    p.add_argument('--starts', type=int, default=256)
    p.add_argument('--workers', type=int, default=4)
    p.add_argument('--seconds', type=float, default=60.)
    p.add_argument('--seed', type=int, default=0)
    p.add_argument('--resume', action='store_true')
    args = p.parse_args()
    result = discover(json.loads(args.input.read_text()), args.out, args.starts, args.workers,
                      args.seconds, args.seed, args.resume)
    print(json.dumps({k: v for k, v in result.items() if k != 'proposals'}, indent=2))


if __name__ == '__main__':
    main()
