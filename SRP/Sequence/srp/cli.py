"""Process settings for the command-line drivers."""

import os


def single_threaded_libraries():
    """Avoid multiplying the worker count by a numerical thread pool."""
    for key in (
        "OPENBLAS_NUM_THREADS",
        "VECLIB_MAXIMUM_THREADS",
        "OMP_NUM_THREADS",
        "MKL_NUM_THREADS",
        "BLIS_NUM_THREADS",
        "RAYON_NUM_THREADS",
    ):
        os.environ[key] = "1"
