"""Reproduce all new local tests, plus the previously used contraction checks."""
from pathlib import Path
import subprocess
import sys
import flint
from time import monotonic

if not __debug__:
    raise RuntimeError("Enable assertions")
here = Path(__file__).resolve().parent
start = monotonic()
print('Python', sys.version.split()[0], 'python-flint', flint.__version__)
for file in ['z_large_leg_check.py','middle_all_check.py','mixed_h.py',
             '../apex/a_check.py','cc_check.py','zt_check.py','zz_check.py',
             'opposite_check.py', '../contraction/further/verify.py']:
    path = (here/file).resolve()
    print('\nChecking', file, flush=True)
    subprocess.run([sys.executable, str(path)], cwd=path.parent, check=True)
print(f"Mixed fold checks complete in {monotonic()-start:.2f} seconds.")
