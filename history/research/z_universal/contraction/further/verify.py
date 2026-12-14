"""Run every interval test used by the contraction theorem and the rectangle check."""

from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory
from time import monotonic
import sys
import flint

here = Path(__file__).resolve().parent


def main():
    if not __debug__:
        raise RuntimeError("Assertions must be enabled.")
    print("Python", sys.version.split()[0], "python-flint", flint.__version__)
    start = monotonic()
    for check in [*sorted(here.parent.glob("*_check.py")), *sorted(here.glob("*_check.py"))]:
        print("\nRunning", check.name, flush=True)
        run([sys.executable, str(check)], check=True, cwd=check.parent)
    with TemporaryDirectory() as work:
        exe = Path(work) / "rectangles"
        print("\nChecking the rectangular case", flush=True)
        run(
            ["c++", "-std=c++17", "-O3", str(here.parent / "rectangles.cpp"), "-o", str(exe)],
            check=True,
        )
        result = run([str(exe), "256"], capture_output=True, text=True, check=True)
        headline = "cells 256, rows 914, cycle 346, ordinary 18, exceptional 328, unique R 264, fixed 104"
        if result.stdout.splitlines()[0] != headline:
            raise AssertionError(result.stdout)
        print(result.stdout)
        print(result.stderr)
    print(f"All checks completed in {monotonic() - start:.2f} seconds.")


if __name__ == "__main__":
    main()
