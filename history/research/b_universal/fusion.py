"""Canonical fan coarsening. No catalogue input."""
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from parquet_sixty_q27_contract_maps import contract

def fuse(code):
    """Input is a canonical angle-labelled map, in (corner,next,twin) form."""
    return contract(code, third_angles=(3,4,5))[0]
