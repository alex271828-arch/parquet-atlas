"""Shared work policy for bounded, exhaustive native continuations.

The kernel alone decides applicability: signed-height subdivision requires an
uncertain height, while azimuth requires an unresolved centre-ray Gram pivot.
An unresolved contact/reflection denominator permits a local point-box cover
using division-free equations. Nesting and work caps always retain branches.
The thresholds below schedule work; they never discard a cell or a sign.
No coordinate, chart, sign convention or checkpoint domain is changed.
"""
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
import json
from pathlib import Path

POLICY = 'bounded-native-continuations-v2'
CHECKPOINT_EVALUATION_SOURCES = (
    'fallback_policy.py', '../geometric_rules.py', 'shared_constraints.py',
    'compile.py', 'kernel.cpp', 'third_fold.hpp',
)
# The policy is data, interpreted once below. Routes do not choose their own
# mathematical fallbacks. Dimensions describe coordinates, never census IDs.
CAPABILITIES = {
    'native_fold_cover': {
        'activation_depth': {0: 0, 1: 8, 2: 8},
        'required_controls': ('height_depth', 'azimuth_depth', 'max_auxiliary', 'work_budget'),
        'small_frontier': 1024,
        'recheck_order': ('retained_cells', 'existing_queue_order'),
        # First preserve inexpensive one-auxiliary deductions. A nested
        # branch must not spend their budget before those deductions run.
        'continuation_passes': (
            {'max_auxiliary': 1, 'work_budget': 8192},
            {'max_auxiliary': 'configured', 'work_budget': 'configured'},
        ),
        'profiles': (
            {'when': {'active': False}, 'controls': {'height_depth': 0, 'azimuth_depth': 0, 'max_auxiliary': 0, 'work_budget': 0}},
            {'when': {'circle_only': True}, 'controls': {'height_depth': 0, 'azimuth_depth': 4, 'max_auxiliary': 3, 'work_budget': 2048}},
            {'when': {'depth': (0, 15), 'offered': (16385, None)},
             'controls': {'height_depth': 4, 'azimuth_depth': 1, 'max_auxiliary': 2, 'work_budget': 512}},
            {'when': {}, 'controls': {'height_depth': 7, 'azimuth_depth': 1, 'max_auxiliary': 3, 'work_budget': 2048}},
        ),
    },
}
STRONG_INNER_DEPTH = CAPABILITIES['native_fold_cover']['profiles'][-1]['controls']['height_depth']
CIRCLE_DEPTH = CAPABILITIES['native_fold_cover']['profiles'][1]['controls']['azimuth_depth']
SMALL_FRONTIER = CAPABILITIES['native_fold_cover']['small_frontier']


def matches(conditions, context):
    for name, wanted in conditions.items():
        value = context[name]
        if isinstance(wanted, tuple):
            lo, hi = wanted
            if (lo is not None and value < lo) or (hi is not None and value > hi):
                return False
        elif value != wanted:
            return False
    return True


def identity():
    root=Path(__file__).resolve().parent
    sources={name:sha256((root/name).read_bytes()).hexdigest()
             for name in CHECKPOINT_EVALUATION_SOURCES}
    return dict(policy=POLICY,sha256=sha256(json.dumps(sources,sort_keys=True).encode()).hexdigest(),
                sources=sources)


def settings(depth, offered, *, dimensions=2, circle_only=False):
    capability = CAPABILITIES['native_fold_cover']
    if dimensions not in capability['activation_depth'] or depth < 0 or offered < 0:
        raise ValueError('Unsupported native cover work profile')
    context = dict(active=depth >= capability['activation_depth'][dimensions],
                   depth=depth, offered=offered, circle_only=circle_only)
    for profile in capability['profiles']:
        if matches(profile['when'], context):
            return dict(profile['controls'])
    raise AssertionError('Native fallback profiles must include a default')


def configure(lib, program, depth, offered, *, dimensions=2, circle_only=False):
    chosen=settings(depth, offered, dimensions=dimensions, circle_only=circle_only)
    # Always set every control: compiled programs are reused by pilots,
    # companions and resumed searches, so inherited settings are not a policy.
    lib.set_height_depth(program, chosen['height_depth'])
    lib.set_azimuth_depth(program, chosen['azimuth_depth'])
    lib.clear_continuation_passes(program)
    passes=[]
    for specification in CAPABILITIES['native_fold_cover']['continuation_passes']:
        limit={key:chosen[key] if value=='configured' else value for key,value in specification.items()}
        limit['max_auxiliary']=min(limit['max_auxiliary'],chosen['max_auxiliary'])
        if chosen['max_auxiliary']==0:limit['work_budget']=0
        pair=(limit['max_auxiliary'],limit['work_budget'])
        if pair not in passes:
            lib.add_continuation_pass(program,*pair);passes.append(pair)
    return chosen


def needs_repair(depth, offered, *, dimensions=2):
    return (0 < offered <= CAPABILITIES['native_fold_cover']['small_frontier']
            and settings(depth, offered, dimensions=dimensions, circle_only=True)['azimuth_depth'] > 0)


def recheck_start(checkpoints, previous_index):
    """Prioritize cheap retained work after a policy change; exclude nothing.

    Counts are work estimates only. The selected route still validates every
    binding and evaluates its own complete retained domain. Missing metadata
    keeps its place behind known frontiers, with the old cyclic order as tie
    breaker. No queue entry, sign or parameter region is removed.
    """
    if not checkpoints:return previous_index
    scored=[];count=len(checkpoints)
    for index,path in enumerate(checkpoints):
        retained=float('inf')
        try:
            state=json.loads(Path(path).read_bytes())
            value=state.get('remaining')
            if value is None and state.get('history'):value=state['history'][-1].get('cells')
            if type(value) is int and value>=0:retained=value
        except (OSError,ValueError,KeyError,TypeError):pass
        context=dict(retained_cells=retained,existing_queue_order=(index-previous_index)%count)
        scored.append((tuple(context[k] for k in CAPABILITIES['native_fold_cover']['recheck_order']),index))
    return min(scored)[1]


def screen(lib, program, rows, depth, workers, stop=100, *, dimensions=2, circle_only=False, offered=None):
    if not rows.flags.c_contiguous:
        raise ValueError('Expected contiguous uint64 angular rows')
    chosen=configure(lib, program, depth, len(rows) if offered is None else offered, dimensions=dimensions, circle_only=circle_only)
    chunks=[rows[k:k+256] for k in range(0,len(rows),256)]
    if workers == 1:
        for chunk in chunks:lib.screen(program,len(chunk),depth,stop,chunk.ctypes.data)
    else:
        with ThreadPoolExecutor(max_workers=workers) as pool:
            list(pool.map(lambda chunk:lib.screen(program,len(chunk),depth,stop,chunk.ctypes.data),chunks))


def repair(lib, program, rows, depth, workers, stop=100, *, dimensions=2):
    """An independent circle pass cannot be blocked by an earlier height slab.

    Call only on a retained frontier (or a bounded chunk during resume). The
    caller retains untouched rows on interruption; this function changes masks
    in place and never refines the original angular domain.
    """
    screen(lib,program,rows,depth,workers,stop,dimensions=dimensions,circle_only=True)
