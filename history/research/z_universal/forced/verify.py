"""Verify Conjecture I. No catalogue of parquet polyhedra is needed."""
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
for item in ("reference.py", "pent_checks.py", "high.py", "cycles.py", "pure_check.py", "sharp.py"):
    path = (folder / item).resolve()
    print("\nChecking", item, flush=True)
    subprocess.run([sys.executable, str(path)], check=True, cwd=path.parent)
print(f"All checks passed in {time.monotonic() - start:.2f} seconds.")
