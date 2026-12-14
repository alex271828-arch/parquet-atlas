"""Endpoint comparisons for the symmetric C,C case."""
from pathlib import Path
import sys

root = next(p for p in Path(__file__).resolve().parents if (p / "research/z_universal/contraction/further").is_dir())
sys.path.insert(0, str(root / "research/z_universal/contraction/further"))
from apex_check import A, c, ang, E, transfer


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    for a in (16, 19):
        _, _, k, _, h, _ = transfer(c(a))
        print("k and h at", a, ang(k), ang(h))
        assert (k < h if a == 16 else k > h)
    ell = transfer(c(A("8.12")))[0]
    print("ell at 8.12", ang(ell), "and q_E at 19", ang(E(c(19))))
    assert ell > c(A("60.7")) > E(c(19))
