"""Additional estimates for the large-leg exclusion. The import runs the HH triangle check."""
from pathlib import Path
import sys
further = next(p / "research/z_universal/contraction/further" for p in Path(__file__).resolve().parents
               if (p / "research/z_universal/contraction/further/short_check.py").is_file())
sys.path.insert(0,str(further))
from short_check import transfer, x, q, arb, p, c

if not __debug__:
    raise RuntimeError("Enable assertions")
a0 = transfer("3653",x)[3]
assert a0 < arb('20.5')
assert q(x) < 31
assert transfer("3635",arb('20.5'))[1] > 34
r = ((5-8*p)/9).sqrt().acos()*180/arb.pi()
assert arb('24.331') < r < arb('24.332')
print("a(q=x)",a0,"eta(x)",q(x),"ell(20.5)",transfer("3635",arb('20.5'))[1],"fixed point",r)
