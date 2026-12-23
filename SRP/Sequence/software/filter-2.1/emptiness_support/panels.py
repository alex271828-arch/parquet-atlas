"""Exhaust complete hinge charts for panel plans and their paired reflections."""
import ctypes
import struct
from threading import Lock
from functools import lru_cache
import fcntl
import hashlib
import os
from pathlib import Path
import platform
import shutil
import subprocess
import sys
import tempfile
from itertools import islice
from .panel_plans import FacePatch, chord_table
from .mirror_plans import chart_plans
from standard_support import local_gram as iv

DEPTH = 25
CELL_LIMIT = 65536
VISIT_LIMIT = 800
PANEL_PLANS = 6
MIRROR_PLANS = 16
MIRROR_BUDGET = dict(depth_limit=28, cell_limit=800000, visit_limit=5000)
PIN_BINS = 128
PIN_DEPTH = 1
FULL_MASK = (1 << PIN_BINS)-1


@lru_cache(maxsize=2)
def binary(kind):
    if kind not in ("panel", "mirror"):
        raise ValueError("unknown chart kernel")
    source = Path(__file__).with_name(f"{kind}_cover.cpp")
    interface = source.with_name("cover_api.hpp")
    compiler = shutil.which(os.environ.get("CXX", "c++"))
    if not compiler:
        raise FileNotFoundError("C++17 compiler unavailable")
    flags = ["-std=c++17", "-O3", "-fno-fast-math", "-ffp-contract=off", "-fPIC",
             "-dynamiclib" if sys.platform == "darwin" else "-shared"]
    identity = (compiler, flags, platform.system(), platform.machine())
    digest = hashlib.sha256(source.read_bytes()+interface.read_bytes()+repr(identity).encode()).hexdigest()
    cache = Path(os.environ.get("XDG_CACHE_HOME", Path.home()/".cache"))/"srp-filter-2.1"
    cache.mkdir(parents=True, exist_ok=True)
    exe = cache/f"{kind}-{digest[:24]}.so"
    if not exe.exists():
        with exe.with_suffix(".lock").open("a") as lock:
            fcntl.flock(lock, fcntl.LOCK_EX)
            if not exe.exists():
                with tempfile.TemporaryDirectory(dir=cache) as temporary:
                    tmp = Path(temporary)/"cover"
                    subprocess.run([compiler, *flags, str(source), "-o", str(tmp)], check=True)
                    os.replace(tmp, exe)
    return exe


def program(plan, distance_table=None):
    text = (chord_table() if distance_table is None else distance_table) + f"0 0 0 {len(plan)}\n"
    return text + "".join(" ".join(map(str, [*op, len(checks), *(k for p in checks for k in p)]))+"\n"
                          for op, checks in plan)


_cover_lock = Lock()
_LEAF = struct.Struct("=iiii")


@lru_cache(2)
def native(kind):
    fn = ctypes.CDLL(str(binary(kind))).srp_cover
    fn.argtypes = (ctypes.c_char_p, ctypes.c_int, ctypes.c_int, ctypes.c_int,
                   ctypes.POINTER(ctypes.c_char), ctypes.POINTER(ctypes.c_longlong),
                   ctypes.POINTER(ctypes.c_void_p), ctypes.POINTER(ctypes.c_size_t))
    fn.restype = ctypes.c_int
    return fn


def _execute(kind, text, depth, cell_limit, visit_limit, pins=False):
    # A worker keeps two libraries loaded. Each call reinitializes the entire
    # construction program and its point array before evaluating any interval.
    if not 1 <= depth <= 28 or not all(0 < b < 1 << 31 for b in (cell_limit, visit_limit)):
        raise ValueError("invalid panel cover budget")
    fn = native(kind)
    cells, rows, size = ctypes.c_longlong(), ctypes.c_void_p(), ctypes.c_size_t()
    bits = ctypes.create_string_buffer(PIN_BINS) if pins else None
    with _cover_lock:
        code = fn(text.encode("ascii"), depth, cell_limit, visit_limit, bits,
                  ctypes.byref(cells), ctypes.byref(rows), ctypes.byref(size))
        if code == 2:
            raise subprocess.CalledProcessError(2, [str(binary(kind))])
        if code not in (0, 1):
            raise RuntimeError("native hinge solver failed")
        if pins:
            if code or set(bits.raw) - {48, 49}:
                raise ValueError("invalid hinge pin response")
            return int(bits.raw[::-1], 2)
        if not code:
            return None
        if not rows.value or not 1 <= size.value <= cells.value <= cell_limit:
            raise ValueError("invalid exhausted chart")
        return cells.value, ctypes.string_at(rows.value, size.value * _LEAF.size)


def cover(kind, plan, rule=None, *, depth_limit=DEPTH, cell_limit=CELL_LIMIT,
          visit_limit=VISIT_LIMIT, distance_table=None):
    text = program(plan, distance_table)
    if kind == "mirror":
        text = " ".join(map(str, rule))+"\n"+text
    output = _execute(kind, text, depth_limit, cell_limit, visit_limit)
    if output is None:
        return None
    cells, trace = output
    covered = {-1: 0, 1: 0}
    for sign, depth, k, visits in _LEAF.iter_unpack(trace):
        if (sign not in covered or not 0 <= depth <= depth_limit or
                not 0 <= k < 1 << depth or not 0 < visits <= visit_limit):
            raise ValueError("invalid dyadic leaf")
        width = 1 << (depth_limit-depth)
        if k * width != covered[sign]:
            raise ValueError("incomplete dyadic partition")
        covered[sign] += width
    if any(end != 1 << depth_limit for end in covered.values()):
        raise ValueError("incomplete hinge charts")
    return dict(chart_cells=cells, depth=depth_limit, cell_limit=cell_limit, visit_limit=visit_limit,
                plan_sha256=hashlib.sha256(text.encode()).hexdigest(),
                partition_sha256=hashlib.sha256(trace).hexdigest())


@lru_cache(maxsize=81)
def hinge_coefficients(p, q):
    # Both regular polygons are attached to the same directed unit edge in
    # the native coordinate system. The flanking dot is offset+scale*cos(theta).
    cp, sp = iv.trig(p)
    cq, sq = iv.trig(q)
    endpoints = (*iv.mul(cp,cq), *iv.mul(sp,sq))
    # iv.S=2^52 and these four outward dyadic endpoints have magnitude <=2.
    # Conversion to binary64 is exact; the decimal strings round-trip.
    if any(abs(x) > (1<<53) for x in endpoints):
        raise ArithmeticError("unexpected hinge coefficient range")
    return " ".join(str(x/iv.S) for x in endpoints)+"\n"


def pin_domain(steps, sizes):
    text = hinge_coefficients(*sizes) + program(steps)
    return _execute("panel", text, PIN_DEPTH, CELL_LIMIT, VISIT_LIMIT, pins=True)


def panel_sets(faces):
    full = list(range(len(faces)))
    yield "full", full
    # Dropping the large faces creates a legitimate subsystem that may expose
    # a different sequence of affinely fixed and three-sphere placements.
    largest = max(map(len,faces))
    smaller = [i for i in full if len(faces[i]) < largest]
    if smaller:
        yield "smaller_faces", smaller


def check(faces, *, with_pins=False):
    if sys.float_info.radix != 2 or sys.float_info.mant_dig != 53:
        return dict(excluded=False, reason="unsupported_float_format")
    # Native point storage is indexed by label. Preserve the caller's edge
    # labels in every returned pin while building plans on compact integers.
    input_vertices = sorted({v for face in faces for v in face})
    dense = {v:i for i,v in enumerate(input_vertices)}
    faces = [[dense[v] for v in face] for face in faces]
    charts = {"panel": 0, "mirror": 0}
    masks = {}
    pin_sources = []
    root_patch = None
    for mode, indices in panel_sets(faces):
        patch = FacePatch(faces,indices)
        if mode=="full":
            root_patch = patch
        for _, steps, a, b, support in patch.plans(PANEL_PLANS):
            charts["panel"] += 1
            evidence = cover("panel", steps)
            if evidence:
                return dict(excluded=True, reason="complete_hinged_panel_cover", seed_faces=[a,b],
                            face_set=mode, supporting_faces=support, charts=charts, **evidence)
            if with_pins:
                edge = tuple(sorted(input_vertices[v] for v in set(faces[a]) & set(faces[b])))
                domain = pin_domain(steps,(len(faces[a]),len(faces[b])))
                if domain != FULL_MASK:
                    masks[edge] = masks.get(edge,FULL_MASK) & domain
                    pin_sources.append(dict(edge=list(edge),face_set=mode,seed_faces=[a,b],mask=domain))
                    if not masks[edge]:
                        return dict(excluded=True,reason="no_common_panel_hinge_bin",edge=list(edge),
                                    pin_sources=pin_sources,charts=charts)
    for a,b,edge,rule,steps,support,labels in islice(chart_plans(root_patch), MIRROR_PLANS):
        charts["mirror"] += 1
        evidence = cover("mirror", steps, rule, **MIRROR_BUDGET)
        if evidence:
            return dict(excluded=True, reason="complete_paired_mirror_cover", seed_faces=[a,b],
                        marked_vertices=[input_vertices[labels[x]] for x in rule], supporting_faces=support,
                        charts=charts, **evidence)
    report = dict(excluded=False, reason="open_or_unavailable_hinge_charts", charts=charts)
    if with_pins:
        report.update(hinge_pins=[dict(edge=list(edge),bins=PIN_BINS,mask=mask)
                                  for edge,mask in sorted(masks.items())],
                      pin_sources=pin_sources)
    return report
