"""Verify the local exclusions, then the prerequisites and the reduction."""
from pathlib import Path
import subprocess
import sys
import time
import flint

if not __debug__:
    raise RuntimeError("Assertions must be enabled")
start = time.monotonic()
folder = Path(__file__).resolve().parent
print("Python", sys.version.split()[0], "python-flint", flint.__version__)
for item in ("hh_small_check.py", "hh_apex_check.py", "identities.py",
             "../mixed_fold/verify.py", "../apex/verify.py"):
    path = (folder / item).resolve()
    print("\nChecking", item, flush=True)
    subprocess.run([sys.executable, str(path)], check=True, cwd=path.parent)
print(f"All checks passed in {time.monotonic() - start:.2f} seconds.")
