"""Import shared presentation routines and Swift's matching FLINT root reader."""

import os
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "srp-coordinates"))
os.environ.setdefault(
    "SRP_EXACT_ENGINE", str(Path(__file__).resolve().parents[1] / "swift-one-experimental/vendor")
)

from coordinate_frames import (
    Frame,
    _score,
    apply_frame,
    apply_frame_numeric,
    rank_frames,
)
from exact_runtime import A, cosine, parse_exact, sine
from one_parameter.geometry import enclosure
from recover_parameters import recognize_parameters
from shared_constants import present
from simple_scalars import describe_values
from volume_arithmetic import constant_values, evaluate, symbols_for

__all__ = [
    "A",
    "Frame",
    "_score",
    "apply_frame",
    "apply_frame_numeric",
    "constant_values",
    "cosine",
    "describe_values",
    "enclosure",
    "evaluate",
    "parse_exact",
    "present",
    "rank_frames",
    "recognize_parameters",
    "sine",
    "symbols_for",
]
