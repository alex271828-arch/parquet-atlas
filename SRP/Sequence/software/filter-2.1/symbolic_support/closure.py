"""Prove one-hinge emptiness by closing every signed sheet on both closed charts."""
from functools import lru_cache
import ctypes
import fcntl
import hashlib
import json
import os
from pathlib import Path
import platform
import shutil
import subprocess
import tempfile

from . import gram_closure, normalize
from .bytecode import compile_prefix
from .construction import compile_metric
from .planner import schedules
from .proper_lifts import compile_with_distances, transform

FORMAT = 'symbolic-single-hinge-taylor-v1'
DEPTH = 45
PLAN_LIMIT = 3
HEIGHT_LIMIT = 10
CELL_LIMIT = 262144
SIGN_LIMIT = 1500000


def digest(value):
    return hashlib.sha256(value).hexdigest()


@lru_cache(maxsize=1)
def binary():
    source = Path(__file__).with_name('taylor_screen.cpp')
    header = source.with_name('interval_kernel.hpp')
    compiler = shutil.which(os.environ.get('CXX', 'c++'))
    if not compiler:
        raise FileNotFoundError('C++17 compiler unavailable')
    flags = ['-std=c++17', '-O3', '-fno-fast-math', '-ffp-contract=off', '-fPIC',
             '-dynamiclib' if platform.system() == 'Darwin' else '-shared']
    version = subprocess.check_output([compiler, '--version'])
    identity = (compiler, version, flags, platform.system(), platform.machine())
    key = digest(source.read_bytes()+header.read_bytes()+repr(identity).encode())
    cache = Path(os.environ.get('XDG_CACHE_HOME', Path.home()/'.cache'))/'srp-filter-2.1'
    cache.mkdir(parents=True, exist_ok=True)
    exe = cache/('symbolic-'+key[:24]+'.so')
    if not exe.exists():
        with exe.with_suffix('.lock').open('a') as lock:
            fcntl.flock(lock, fcntl.LOCK_EX)
            if not exe.exists():
                with tempfile.TemporaryDirectory(dir=cache) as tmp:
                    built = Path(tmp)/'screen'
                    subprocess.run([compiler,*flags,str(source),'-o',str(built)], check=True)
                    os.replace(built,exe)
    return exe


@lru_cache(maxsize=1)
def native():
    fn = ctypes.CDLL(str(binary())).srp_symbolic
    fn.argtypes = (ctypes.c_char_p, ctypes.c_int, ctypes.c_int, ctypes.c_uint64,
                   ctypes.c_uint64, ctypes.POINTER(ctypes.c_uint64))
    fn.restype = ctypes.c_int
    return fn


def compile_plan(faces, plan):
    if all(len(f) in (3,4,5,6,10) for f in faces):
        model,_ = compile_with_distances(faces,plan)
        model,_ = transform(model,faces)
    else:
        model = compile_metric(faces,plan)
    model,gram = gram_closure.augment(model,faces)
    return model,gram['added_equalities']


def compile_chart(model, chart, faces, plan):
    accepted = normalize.eligible(model,faces,plan) if chart == 1 else []
    if accepted:
        try:
            model = normalize.rewrite(model,accepted)
        except ValueError:
            # An overlapping coordinate gate can prevent simultaneous rewrites.
            # Screen the original chart in that case.
            accepted = []
    program,info = compile_prefix(model, HEIGHT_LIMIT)
    return program,dict(gates=info['scalar_gates'],tests=info['necessary_tests'],
                        heights=info['heights'],normalized_lifts=[r for _,r in accepted])


def run_chart(program, chart, cell_limit, sign_limit):
    """Check a closed chart in the worker, with all pending cells retained."""
    if (chart not in (0,1) or '\0' in program or
            not all(0 < n < 1 << 63 for n in (cell_limit, sign_limit))):
        raise ValueError('Invalid one-hinge chart or budget')
    fields = ('visited','excluded_cells','subdivided_cells','pending_cells',
              'height_bound_evaluations','taylor_tightenings','covered_units')
    stats = (ctypes.c_uint64 * len(fields))()
    rc = native()(program.encode('ascii'),chart,DEPTH,sign_limit,cell_limit,stats)
    if rc == 3:
        raise ArithmeticError('Unreliable floating-point interval evaluation')
    if rc:
        raise ValueError('Invalid one-hinge program or inconsistent cover')
    tally = dict(zip(fields, stats))
    if (not 1 <= tally['visited'] <= cell_limit or
            1+tally['subdivided_cells'] != tally['pending_cells']+tally['excluded_cells'] or
            (tally['pending_cells'] == 0) != (tally['covered_units'] == 1 << DEPTH)):
        raise ValueError('Inconsistent one-hinge interval cover')
    return tally


def exhaust(faces, plan):
    model,gram_tests = compile_plan(faces,plan)
    charts = []
    for chart in (0,1):
        program,stats = compile_chart(model,chart,faces,plan)
        tally = run_chart(program,chart,CELL_LIMIT,SIGN_LIMIT)
        if tally['pending_cells']:
            return None
        charts.append(dict(chart=chart,graph_sha256=digest(program.encode()),work=tally,**stats))
    return dict(charts=charts,gram_tests=gram_tests)


def evaluate(faces):
    """Plans, geometry and necessary equations are rebuilt from the supplied cycles."""
    original = [list(f) for f in faces]
    # This route requires a complete one-hinge plan; bound compilation work on large inputs.
    if len({v for f in original for v in f}) > 64:
        return dict(excluded=False,reason='symbolic_vertex_limit',attempts=0)
    normalized,plans,_ = schedules(original)
    for rank,(_,plan) in enumerate(plans[:PLAN_LIMIT]):
        details = exhaust(normalized,plan)
        if details is not None:
            proof = dict(format=FORMAT,faces_sha256=digest(json.dumps(original,separators=(',',':')).encode()),
                         plan_rank=rank,base_face=plan['face'],hinge=plan['seed_folds'][0],
                         depth=DEPTH,cell_limit=CELL_LIMIT,sign_limit=SIGN_LIMIT,**details)
            return dict(excluded=True,reason='symbolic_one_hinge_chart_exhausted',certificate=proof)
    return dict(excluded=False,reason='symbolic_cover_inconclusive',attempts=min(len(plans),PLAN_LIMIT))


def replay(faces, proof):
    if proof.get('format') != FORMAT or type(proof.get('plan_rank')) is not int:
        return False
    original = [list(f) for f in faces]
    if digest(json.dumps(original,separators=(',',':')).encode()) != proof.get('faces_sha256'):
        return False
    rank = proof['plan_rank']
    if not 0 <= rank < PLAN_LIMIT:
        return False
    normalized,plans,_ = schedules(original)
    if rank >= len(plans):
        return False
    plan = plans[rank][1]
    if (proof.get('hinge') != plan['seed_folds'][0] or proof.get('base_face') != plan['face'] or
        (proof.get('depth'),proof.get('cell_limit'),proof.get('sign_limit')) != (DEPTH,CELL_LIMIT,SIGN_LIMIT)):
        return False
    details = exhaust(normalized,plan)
    return details is not None and all(value == proof.get(k) for k,value in details.items())
