"""Regenerate a complete mirror census, or replay the separate inherited list."""

from pathlib import Path
import argparse, os, sys, subprocess

for var in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[var] = "1"
here = Path(__file__).resolve().parent


def call(name, *args):
    subprocess.run([sys.executable, "-B", here / name, *map(str, args)], check=True)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    q = argparse.ArgumentParser(description=__doc__)
    q.add_argument("mode", choices=["two", "single", "other"])
    q.add_argument("out", type=Path)
    q.add_argument("--workers", type=int, default=5)
    a = q.parse_args()
    d = a.out.resolve()
    if a.mode == "two":
        call("geometry.py")
        call("sweep.py", d, a.workers)
        call("positions.py", d)
    elif a.mode == "single":
        call("single.py", d)
    else:
        call("recipes.py", d)
    call(
        "../census.py",
        "generate",
        "--out",
        d,
        "--bases",
        d / "reduced.json.gz",
        "--workers",
        a.workers,
    )
    call("../certify_small.py", d / "survivors.json.gz", d, "--workers", a.workers)
    call("project.py", d)
