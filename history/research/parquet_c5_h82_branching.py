"""Reproduce the H82 second-layer branching sweep.

Example from the project root:
    python3.10 research/parquet_c5_h82_branching.py results.csv --nodes 180000 --jobs 8
To exhaust the size band of at most seven new faces, add --max-added 7 and set
--nodes 9000000000. Each output row records its scope and whether it exhausted.
"""
import argparse
import contextlib
import os
from pathlib import Path
import subprocess
import sys
import tempfile

from parquet_c5_h82_branch_sweep import parents
from parquet_c5_h82_gram import length_table
from parquet_c5_h82_next_links_export import main as export_z_frontier
from parquet_c5_h82_snub_branch import pentagon_table


SRC = Path(__file__).resolve().parent


def compile_counter(name, directory):
    binary = directory / name
    subprocess.run([os.environ.get('CXX', 'c++'), '-O3', '-std=c++17',
                    str(SRC / f'parquet_c5_h82_{name}.cpp'), '-o', str(binary)], check=True)
    return binary


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    parser.add_argument('--nodes', type=int, default=30000, help='accepted states per first-layer quotient')
    parser.add_argument('--jobs', type=int, default=6)
    parser.add_argument('--max-added', type=int, default=100)
    args = parser.parse_args()
    if min(args.jobs,args.nodes) < 1 or args.max_added < 0:
        parser.error('jobs and nodes must be positive, max-added must be nonnegative')
    with tempfile.TemporaryDirectory(prefix='h82-branch-') as name:
        work = Path(name)
        first = compile_counter('branch_first_rows',work)
        identify = compile_counter('first_quotients',work)
        grow = compile_counter('full_branch',work)
        (work/'lengths').write_bytes(length_table())
        with (work/'z-frontier').open('w') as f, contextlib.redirect_stdout(f):
            export_z_frontier()
        pentagon_table(work/'p-frontier')
        inputs=''.join(f'{s.replace(" ","")} {d}\n' for s,d in parents())
        with (work/'rows').open('w') as f:
            subprocess.run([first,work/'lengths',work/'z-frontier'],input=inputs,text=True,stdout=f,check=True)
        with (work/'rows').open() as incoming, (work/'quotients').open('w') as outgoing:
            subprocess.run([identify],stdin=incoming,stdout=outgoing,check=True)
        env=dict(os.environ,H82_Z_TABLE=str(work/'z-frontier'),H82_P_TABLE=str(work/'p-frontier'))
        with (work/'results.csv').open('w') as out:
            subprocess.run([sys.executable,SRC/'parquet_c5_h82_branch_quotient_sweep.py',grow,
                            work/'quotients','--jobs',str(args.jobs),'--nodes',str(args.nodes),
                            '--max-added',str(args.max_added)],stdout=out,env=env,check=True)
        args.output.write_bytes((work/'results.csv').read_bytes())

if __name__=='__main__': main()
