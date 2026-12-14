"""Build the pass B tables directly from the residual alphabet.

The default performs all searches, verifies openings and writes the union.
--combine checks and combines existing branch results only.
--compare additionally checks against the earlier B classification at the end.
"""
import argparse
import os
from pathlib import Path
import subprocess
import sys

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
OUT = ROOT / 'output/b-universal'


def run(script, *args):
    print(f'\nRunning {script}', flush=True)
    subprocess.run([sys.executable, '-B', HERE/script, *args], cwd=ROOT, check=True)


def main():
    if not __debug__:
        raise RuntimeError('Enable Python assertions')
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--workers', type=int, default=6)
    p.add_argument('--combine', action='store_true')
    p.add_argument('--compare', action='store_true')
    a = p.parse_args()
    if a.workers <= 0:
        p.error('Choose a positive worker count')
    for key in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS',
                'MKL_NUM_THREADS'):
        os.environ[key] = '1'
    parallel = ['--workers', str(a.workers)]
    if not a.combine:
        run('seven/all.py', *parallel)
        run('openings.py', OUT/'seven', *parallel)
        run('eight/eight.py')
        run('ten/assemble.py')
        run('ten/count.py')
        run('ten/orbits.py')
        run('c20.py')
    if a.compare:
        run('decorated/count.py')
        parallel.append('--compare')
    run('complete.py', *parallel)
    if a.compare:
        run('seven/explicit.py')


if __name__ == '__main__':
    main()
