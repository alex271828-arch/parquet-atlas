"""Location and conventions shared by the three pass B programs."""
import os
from pathlib import Path
import sys

if not __debug__:
    raise RuntimeError('Use Python with assertions enabled.')
HERE = Path(__file__).resolve().parent
LIB = HERE.parent
ROOT = LIB.parents[1]
OUT = ROOT/'output/b-universal/stages'
for key in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','VECLIB_MAXIMUM_THREADS','MKL_NUM_THREADS'):
    os.environ[key] = '1'
sys.path[:0] = [str(LIB), str(LIB/'ten')]
from census import CoreTopology, dump_maps, load_maps, phase, summary
from wheels import fingerprint


def paired(code):
    return any(k == 10 == code[e][0] for k, _, e in code)


def label(code):
    return max(code)[0]


def branch(code):
    k = label(code)
    if k <= 6:
        return 'at most six'
    return 'paired decagons' if paired(code) else str(k)
