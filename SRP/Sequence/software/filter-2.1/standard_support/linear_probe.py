"""Floating-point proposals for interval-verifiable certificates."""
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
os.environ['OMP_NUM_THREADS']='1'
import numpy as np
from scipy.linalg import null_space


def finite(array):
    """Skip the proposed route on any nonfinite numerical ingredient."""
    if not np.all(np.isfinite(array)):
        raise ArithmeticError('nonfinite numerical proposal')
    return array


def build(faces):
    # Use the same vectorized, bounded affine kernel and face-block cache
    # for every proposal on a map. Certificates use fresh integer arithmetic.
    from .reused_linear_build import build as assemble
    return assemble(faces)
