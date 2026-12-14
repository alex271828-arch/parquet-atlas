"""Reproduce the apex proof checks. Requires python-flint and no pass Z data."""
from pathlib import Path
from subprocess import run
import sys
import flint

if not __debug__:
    raise RuntimeError("Enable assertions")

folder = Path(__file__).resolve().parent
print("Python", sys.version.split()[0], "python-flint", flint.__version__)
for name in ["a_check.py", "z_check.py", "classification.py"]:
    print("\nChecking", name, flush=True)
    run([sys.executable, str(folder / name)], cwd=folder, check=True)
print("All local inequalities and the Johnson list check passed.")
