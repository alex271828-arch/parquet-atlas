"""A complete-domain fold search for face lists admitting the two-arm contact."""
import argparse
import concurrent.futures
import ctypes
import fcntl
import hashlib
import importlib
import importlib.util
import json
import os
from pathlib import Path
import re
import subprocess
import sys
from time import monotonic

import numpy as np

HERE = Path(__file__).resolve().parent
SOFTWARE = HERE / 'software'
RESEARCH = SOFTWARE / 'c50-closure-search'
REFLECTION = 'Both global reflections retained; empty search covers all labelings.'
LIMIT_DEPTH = 28
LIMIT_ROWS = 750_000
POINTER = ctypes.c_void_p
INTEGER = ctypes.c_int
UINT = ctypes.c_uint
POPCOUNT = np.array([i.bit_count() for i in range(256)], dtype=np.uint8)
OFFSETS = np.array([[0, 0], [0, 1], [1, 0], [1, 1]], dtype=np.uint32)


def digest(raw):
    return hashlib.sha256(raw).hexdigest()


def require(condition, message):
    if not condition:
        raise ValueError(message)


def document(path, value):
    tmp = path.with_suffix('.tmp')
    tmp.write_text(json.dumps(value, indent=2))
    tmp.replace(path)


def words(rows):
    if not len(rows):
        return 0
    b = np.ascontiguousarray(rows[:, 4]).view(np.uint8)
    return int(POPCOUNT[b].sum(dtype=np.uint64))


def check_subset(after, before):
    require(np.all((after[:, 4] & ~before) == 0), 'Predicate introduced a signed placement')


def research(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def modules():
    # The contact helper scripts use historical module names. Load privately
    # from the packaged source tree, independently of a caller's sys.path.
    paths = sys.path[:]
    names = ('search', 'extra', 'belt', 'lift', 'compare', 'fan', 'index')
    saved = {k: sys.modules.pop(k, None) for k in names}
    try:
        sys.path[:0] = [str(RESEARCH / 'contact'), str(RESEARCH / 'contact_cross'),
                        str(SOFTWARE / 'c50-loop-survey/contacts'),
                        str(SOFTWARE / 'c50-pyramid-global/join')]
        contact, extra, fan, index = [importlib.import_module(k) for k in ('search', 'extra', 'fan', 'index')]
        opposite = research('_fold_engine_opposite', RESEARCH / 'overlap/search.py')
        return contact, extra, fan, index, opposite
    finally:
        sys.path[:] = paths
        for k in names:
            sys.modules.pop(k, None)
            if saved[k] is not None:
                sys.modules[k] = saved[k]


def supports(faces):
    contact, extra, _, _, _ = modules()
    return any(extra.registered(m, faces) for m in contact.recognize(faces))


def configuration(faces):
    contact, extra, fan, index, opposite = modules()
    candidates = [m for m in contact.recognize(faces) if extra.registered(m, faces)]
    if not candidates:
        return None
    model = candidates[0]
    try:
        far, perm = opposite.verify(faces, model)
    except ValueError:
        far, perm = None, None
    roles = model['roles']
    mutual = bool(perm) and all(perm[perm[i]] == i for i in perm)
    invariant = mutual and all(perm[roles[a]] == roles[b] for a, b in
                               [('p', 'd'), ('o', 'contact2'), ('r', 'z'), ('e', 'other')])
    return model, far, perm, invariant, fan.recognized(model, faces), index


def load_grid(directory, faces, raw, model, index, kernel, out):
    if directory is None:
        return None
    require(directory.resolve().parent == out.resolve().parent,
            'Contact and auxiliary searches must belong to the same run directory')
    receipt = (directory/'auxiliary.json').read_bytes()
    built = json.loads(receipt)
    require(built['status']=='available' and built['key']['input_sha256']==digest(raw) and
            built['key']['driver_sha256']==digest((HERE/'auxiliary.py').read_bytes()) and
            built['source_manifest_sha256']==digest((directory/'cover/run.json').read_bytes()) and
            built['plan_sha256']==digest((directory/'plan.json').read_bytes()), 'Unbound auxiliary search')
    plan = json.loads((directory / 'plan.json').read_bytes())
    require(faces == plan['whole_body_faces'], 'Auxiliary grid belongs to different input')
    schedule = plan['schedule']
    labels = plan['disk_to_input_labels']
    disk = plan['disk_faces']
    roles = model['roles']
    def panel(i):
        return {labels[v] for v in disk[i]}
    axes = [{labels[v] for v in edge} for edge in schedule['seed_folds']]
    ops = schedule['witness']['steps'][:2]
    if (panel(schedule['face']) != {roles['hub'], roles['a'], roles['e']} or
            axes != [{roles['e'], roles['hub']}, {roles['e'], roles['a']}] or
            len(ops) != 2 or any(s['op'] != 'fold' for s in ops) or
            [panel(s['to_face']) for s in ops] !=
            [{roles['e'], roles['hub'], roles['p']}, set(model['pinned_pentagon'])]):
        # This optional chart does not measure the two implemented invariants.
        return None
    prefix, meta, _ = index.load_index(directory, 1024)
    prefix = np.ascontiguousarray(prefix, dtype=np.int32)
    kernel.init_grid(1024, prefix.ctypes.data)
    return {**meta, 'plan_sha256': digest((directory / 'plan.json').read_bytes()),
            'directory': str(directory.resolve()), 'receipt_sha256':digest(receipt)}


INCLUDES = re.compile(r'^\s*#include\s+"([^"]+)"', re.M)
FLAGS = ['-O3', '-std=c++17', '-fno-fast-math', '-ffp-contract=off', '-fPIC', '-shared', '-pthread']


def dependencies(source, seen=None):
    seen = set() if seen is None else seen
    source = source.resolve()
    if source in seen:
        return seen
    seen.add(source)
    for header in INCLUDES.findall(source.read_text()):
        dependencies(source.parent / header, seen)
    return seen


def compiler(out, source):
    files = sorted(dependencies(source))
    material = json.dumps({str(p.relative_to(HERE)): digest(p.read_bytes()) for p in files}, sort_keys=True)
    key = digest((material + str(FLAGS)).encode())
    dest = out / 'native' / (source.stem + '-' + key[:16] + ('.dylib' if sys.platform == 'darwin' else '.so'))
    dest.parent.mkdir(exist_ok=True)
    if not dest.exists():
        tmp = dest.with_name(dest.name + '.' + str(os.getpid()) + '.tmp')
        subprocess.run([os.environ.get('CXX', 'c++'), *FLAGS, str(source), '-o', str(tmp)], check=True)
        tmp.replace(dest)
    return ctypes.CDLL(str(dest)), key


def bind(lib, name, args, result=None):
    fn = getattr(lib, name)
    fn.argtypes = args
    fn.restype = result
    return fn


class Predicates:
    def __init__(self, out, opposite, fan, workers, faces, model):
        sources = dict(local=RESEARCH / 'contact/extra.cpp', signed_height=RESEARCH / 'mixed/transport.cpp')
        if fan:
            sources.update(panel=RESEARCH/'contact_cross/cross.cpp', circle=RESEARCH/'mixed/endcircle/finish.cpp',
                           singular_pivot=RESEARCH/'overlap/route.cpp')
        if opposite:
            sources['opposite'] = HERE/'contact_opposite.cpp'
        with concurrent.futures.ThreadPoolExecutor(max_workers=workers) as pool:
            results = dict(zip(sources, pool.map(lambda path: compiler(out, path), sources.values())))
        self.keys = {name: key for name, (_, key) in results.items()}
        from embedding import build as build_embedding
        self.embedding, self.keys['embedding'] = build_embedding(out, faces, model, compiler)
        def build(name):
            return results[name][0]
        self.local = build('local')
        bind(self.local, 'init_grid', [INTEGER, POINTER])
        self.ordinary = bind(self.local, 'extra_rows', [INTEGER] * 3 + [POINTER])
        mixed = build('signed_height')
        self.height = bind(mixed, 'mixed_back', [INTEGER] * 4 + [POINTER])
        self.signed = self.panel = self.circle = self.route = None
        if fan:
            cross = build('panel')
            self.panel = bind(cross, 'cross_rows', [INTEGER, INTEGER, POINTER])
            ring = build('circle')
            self.circle = bind(ring, 'finish_circle', [ctypes.c_double] * 4 + [INTEGER] * 5 + [UINT], UINT)
            route = build('singular_pivot')
            self.route = bind(route, 'route_rows', [POINTER, INTEGER, INTEGER, ctypes.c_double])
        self.images = None
        if opposite:
            op = build('opposite')
            self.images = bind(op, 'make_images', [POINTER, INTEGER, INTEGER, INTEGER])
            self.forward = bind(op, 'propagate', [POINTER, INTEGER, POINTER])
            self.group_chords = bind(op, 'group_chords', [POINTER, INTEGER, INTEGER])
            self.group_step = bind(op, 'group_step', [POINTER, INTEGER, INTEGER, INTEGER])
            self.prepare_back = bind(op, 'prep_reciprocal', [POINTER, INTEGER, INTEGER])
            self.mutual = bind(op, 'reciprocal_rows', [POINTER, INTEGER, INTEGER, POINTER])


def filter_children(predicates, chunk, depth):
    row = chunk
    if predicates.signed is not None:
        before = row[:, 4].copy()
        predicates.signed(len(row), depth, row.ctypes.data)
        check_subset(row, before)
        row = row[row[:, 4] != 0]
    signed = words(row)
    before = row[:, 4].copy()
    predicates.ordinary(len(row), depth, 3, row.ctypes.data)
    check_subset(row, before)
    row = row[row[:, 4] != 0]
    local = words(row)
    if len(row):
        before = row[:, 4].copy()
        predicates.embedding(len(row), depth, row.ctypes.data)
        check_subset(row, before)
        row = row[row[:, 4] != 0]
    embedded = words(row)
    if predicates.panel is not None and len(row):
        before = row[:, 4].copy()
        predicates.panel(len(row), depth, row.ctypes.data)
        check_subset(row, before)
        row = row[row[:, 4] != 0]
    panel = words(row)
    for side in (0, 1):
        if len(row):
            before = row[:, 4].copy()
            predicates.height(len(row), depth, side, 2, row.ctypes.data)
            check_subset(row, before)
            row = row[row[:, 4] != 0]
    return row, signed, local, embedded, panel


def couple(lib, rows, depth, workers, invariant):
    if not lib.images or not len(rows):
        return rows, []
    lib.images(rows.ctypes.data, len(rows), depth, min(workers, len(rows)))
    history = []
    for phase in ('forward', 'grouped', 'mutual'):
        if not rows[:, 4].any():
            break
        if phase == 'grouped':
            # Coarse inverse-image and chord enclosures are particularly useful
            # while too many words are left for exact mutual matching.
            if not invariant or depth < 4 or words(rows) <= 45000:
                continue
            lib.group_chords(rows.ctypes.data, len(rows), workers)
        if phase == 'mutual':
            # Pairwise matching is optional and far more expensive while
            # candidate boxes still fill much of the chart.
            if not invariant or words(rows) > 45000 or depth < 6 or not rows[:, 4].any():
                break
            lib.prepare_back(rows.ctypes.data, len(rows), 2)
        while True:
            before = rows[:, 4].copy()
            stats = np.zeros(5, np.int64)
            if phase == 'forward':
                lib.forward(rows.ctypes.data, len(rows), stats.ctypes.data)
            elif phase == 'grouped':
                lib.group_step(rows.ctypes.data, len(rows), min(depth, 8), workers)
            else:
                lib.mutual(rows.ctypes.data, len(rows), 2, stats.ctypes.data)
            check_subset(rows, before)
            after = words(rows)
            history.append([phase, after])
            if np.array_equal(before, rows[:, 4]) or not after:
                break
    return rows[rows[:, 4] != 0], history


def circle_cover(lib, bounds, chart, mask, max_nodes=3500):
    closed = []
    nodes = 0
    for az in range(2):
        stack = [(0, 0, mask)]
        pieces = []
        while stack:
            d, i, w = stack.pop()
            k = int(lib.circle(*bounds, *chart, d, i, az, w))
            require((k & ~w) == 0, 'Circle test introduced a sign')
            nodes += 1
            if not k:
                pieces.append([d, i])
            elif d >= 15 or nodes >= max_nodes:
                return None
            else:
                stack.extend([(d + 1, 2*i, k), (d + 1, 2*i+1, k)])
        scale = max(d for d, i in pieces)
        end = 0
        for lo, hi in sorted((i << (scale-d), (i+1) << (scale-d)) for d, i in pieces):
            require(lo == end and hi > end, 'Incomplete circle partition')
            end = hi
        require(end == 1 << scale, 'Missing circle endpoint')
        closed.append(pieces)
    return closed


def rescue(lib, rows, depth):
    if not lib.circle or depth < 9 or not len(rows):
        return rows, []
    marked = rows.copy()
    # The tolerance (one hundredth of an edge) chooses attempts only.
    lib.route(marked.ctypes.data, len(marked), depth, .0001)
    selected = marked[:, 4] != 0
    retained = np.ones(len(rows), bool)
    traces = []
    den = 1 << (depth-1)
    for c in np.unique(rows[selected, :2], axis=0):
        chart = tuple(map(int, c))
        for sign in (False, True):
            ids = np.flatnonzero(selected & (rows[:, 0] == c[0]) & (rows[:, 1] == c[1]) &
                                 ((rows[:, 2] >= den) == sign))
            pending = [ids] if len(ids) else []
            attempts = 0
            while pending and attempts < 12:
                ii = pending.pop()
                data = rows[ii]
                low = data[:, 2:4].min(axis=0); high = data[:, 2:4].max(axis=0) + 1
                spans = high-low
                mask = int(np.bitwise_or.reduce(data[:, 4]))
                bounds = [int(v)/den-1 for v in (low[0], high[0], low[1], high[1])]
                if max(spans)/den <= 1/256:
                    attempts += 1
                    arcs = circle_cover(lib, bounds, chart, mask)
                    if arcs is not None:
                        retained[ii] = False
                        traces.append(dict(chart=chart, bounds=bounds, mask=mask, rows=len(ii),
                                           words=words(data), circle=arcs))
                        continue
                if len(ii) > 16:
                    axis = int(np.argmax(spans))
                    v = data[:, 2+axis]; coords = np.unique(v)
                    if len(coords) < 2:
                        continue
                    gaps = np.diff(coords); at = int(np.argmax(gaps))
                    if gaps[at] * 4 < spans[axis]:
                        at = min((len(coords)-1)//2, len(coords)-2)
                    splits = v <= coords[at]
                    pending.extend([ii[~splits], ii[splits]])
    return rows[retained], traces


def save(out, config, history, rows, seconds):
    d = history[-1]['depth']
    frontier = out / f'depth-{d}.npz'
    tmp = out / '.frontier.npz'
    np.savez_compressed(tmp, rows=rows)
    tmp.replace(frontier)
    h = digest(frontier.read_bytes())
    history[-1]['frontier_sha256'] = h
    complete = len(rows) == 0
    result = dict(status='empty' if complete else 'open', global_search_complete=complete,
                  pending_rectangles=len(rows), pending_words=words(rows),
                  count=0 if complete else None, realizations=[], equivalence=REFLECTION,
                  config=config, history=history, depth=d, seconds=seconds,
                  frontier=frontier.name, frontier_sha256=h, manifest=str(out/'run.json'))
    document(out/'run.json', result)
    return result


def solve(faces_path: Path, out: Path, grid: Path | None, workers: int) -> dict:
    faces_path, out = Path(faces_path), Path(out)
    grid = Path(grid) if grid is not None else None
    out.mkdir(parents=True, exist_ok=True)
    with (out/'.contact.lock').open('a+') as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        return _solve(faces_path, out, grid, workers)


def _solve(faces_path, out, grid, workers):
    start = monotonic()
    require(isinstance(workers, int) and workers >= 1, 'workers must be a positive integer')
    raw = faces_path.read_bytes()
    value = json.loads(raw)
    faces = value['faces'] if isinstance(value, dict) else value
    matched = configuration(faces)
    if matched is None:
        return dict(status='unsupported', global_search_complete=False, count=None,
                    pending_rectangles=None, pending_words=None, realizations=[])
    model, far, perm, invariant, fan, index = matched
    if not (out/'run.json').exists():
        require(all(p.name in ('.contact.lock', 'native') for p in out.iterdir()),
                'Contact output must be fresh or contain its own compatible checkpoint')
    lib = Predicates(out, bool(far), fan, workers, faces, model)
    foreign = load_grid(grid, faces, raw, model, index, lib.local, out)
    if foreign is not None:
        from signed_grid import build as build_signed
        lib.signed, lib.keys['signed_grid'] = build_signed(out, grid, faces, model, compiler)
    config = dict(input_sha256=digest(raw), protocol=digest(Path(__file__).read_bytes()),
                  kernels=lib.keys, model=model, opposite=far,
                  relabeling={str(k):v for k,v in perm.items()} if perm else None,
                  reciprocal=invariant, free_circle=fan, auxiliary=foreign)
    meta = out/'run.json'
    if meta.exists():
        old = json.loads(meta.read_bytes())
        require(old['config'] == config, 'Resume requires the same input and interval kernels')
        file = out/old['frontier']
        require(file.is_file() and digest(file.read_bytes()) == old['frontier_sha256'], 'Invalid resume artifact')
        with np.load(file) as z:
            rows = np.ascontiguousarray(z['rows'], dtype=np.uint32)
        require(len(rows)==old['pending_rectangles'] and words(rows)==old['pending_words'], 'Incomplete checkpoint')
        if old['global_search_complete']:
            return old
        result = old
        depth, history, base_seconds = old['depth'], old['history'], old['seconds']
    else:
        depth = 0
        rows = np.array([[i,j,0,0,0xffffffff] for i in range(2) for j in range(2)], np.uint32)
        history = [dict(depth=0, rectangles=4, words=128, parent_words=None)]
        base_seconds = 0.
        result = save(out, config, history, rows, monotonic()-start)
    print(f"Contact search starts at depth {depth} with {words(rows):,} signed regions "
          f"({workers} workers, auxiliary grid {'active' if foreign else 'unavailable'}).", flush=True)
    with concurrent.futures.ThreadPoolExecutor(max_workers=workers) as pool:
        while len(rows) and depth < LIMIT_DEPTH and len(rows) <= LIMIT_ROWS:
            tick = monotonic(); depth += 1
            before = words(rows)
            children = np.repeat(rows, 4, axis=0)
            children[:, 2:4] = 2*children[:, 2:4] + np.tile(OFFSETS, (len(rows), 1))
            require(len(children)==4*len(rows) and words(children)==4*before, 'Incomplete four-way partition')
            if depth < 2:
                live = children; signed = local = embedded = panel = words(live)
            else:
                chunks = [children[i:i+512] for i in range(0, len(children), 512)]
                tested = list(pool.map(lambda c: filter_children(lib, c, depth), chunks))
                live = np.concatenate([v[0] for v in tested])
                signed, local, embedded, panel = (sum(v[i] for v in tested) for i in range(1,5))
            heights = words(live)
            # Circle exclusions occur before matching, so their opposites
            # already disappear during this level's same-face-list comparison.
            live, traces = rescue(lib, live, depth)
            ring = words(live)
            require(ring+sum(t['words'] for t in traces)==heights, 'Unaccounted circle words')
            rows, rounds = couple(lib, live, depth, workers, invariant)
            after = words(rows)
            require(4*before>=signed>=local>=embedded>=panel>=heights>=ring>=after, 'Invalid cell accounting')
            entry = dict(depth=depth, parent_words=before, child_words=4*before, signed_grid_words=signed, ordinary_words=local,
                         embedding_words=embedded, panel_words=panel, height_words=heights, circle_words=ring,
                         circle_exclusions=traces, matching=rounds, words=after, rectangles=len(rows),
                         seconds=monotonic()-tick)
            history.append(entry)
            result = save(out, config, history, rows, base_seconds+monotonic()-start)
            print(f"Depth {depth}: {len(rows):,} rectangles; {after:,} signed regions remain "
                  f"({entry['seconds']:.2f}s).", flush=True)
    if len(rows):
        result['stop_reason'] = 'configured maximum depth or frontier size reached'
        document(meta, result)
    return result


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('input', type=Path); parser.add_argument('out', type=Path)
    parser.add_argument('--grid', type=Path); parser.add_argument('--workers', type=int, default=4)
    args = parser.parse_args(); print(json.dumps({k:v for k,v in solve(args.input,args.out,args.grid,args.workers).items()
                                               if k in ('status','count','global_search_complete','pending_words','manifest')}))
