"""Extra link test for the H endpoint of the minimum, and the old continuation."""
from pathlib import Path
import sys

root = next(p for p in Path(__file__).resolve().parents if (p / "research/z_universal/contraction/further").is_dir())
sys.path.insert(0, str(root / "research/z_universal/contraction/further"))
from apex_check import A, c, b, d, u, sn, link, transfer, No, count, test


def exclude_apex(lo, hi):
    # Input endpoints are dyadic and every split is exact.
    m = c(A((lo + hi) / 2, (hi - lo) / 2))
    ell, _, k, _, _, _ = transfer(m)
    p, _, w = link(k, k)
    if p > k or p < ell:
        raise No
    _, q, _ = link(m, p, p=b, t=d)
    if q > c(20) and w > c(43):
        raise No
    return "cannot exclude a second apex"


def K(a, e):
    return (1-3*(a+e+a*e)+6*sn(a)*sn(e))/8


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    assert K(c(20), c(43)) < -u
    print("H. Upper bounds at the putative second apex", count(exclude_apex))
    print("H. Ordinary tip continuation", count(test))
