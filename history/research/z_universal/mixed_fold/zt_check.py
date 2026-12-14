"""Two constant comparisons for ZT."""
from pathlib import Path
import sys
root = next(p for p in Path(__file__).resolve().parents if (p / "research/z_universal/contraction/further").is_dir())
sys.path.insert(0, str(root / "research/z_universal/contraction/further"))
from apex_check import c, b, u, sn
if not __debug__:
    raise RuntimeError("Enable assertions")
assert (5-9*c(25)**2)/8 > b
r, t = c(42), c(25)
assert (1-3*(r+t+r*t)+6*sn(r)*sn(t))/8 < -u
print("ZT. Both constant comparisons passed.")
