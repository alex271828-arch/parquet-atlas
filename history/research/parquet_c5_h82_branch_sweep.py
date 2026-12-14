"""Count second-layer branches separately for each surviving H82 parent.

The rows for interrupted searches are lower bounds for the stated filters.
Run with python3, passing a compiled parquet_c5_h82_full_branch executable.
"""
import argparse
import csv
import os
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import subprocess
import sys


ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / 'output'


def parents():
    with (OUT / 'parquet-c5-h82-next-z-words.csv').open() as f:
        domains = {r['cyclic_triples']: r['domains'] for r in csv.DictReader(f)}
    with (OUT / 'parquet-c5-h82-second-layer.csv').open() as f:
        return [(r['cyclic_triples'], domains[r['cyclic_triples']]) for r in csv.DictReader(f)
                if r['common_face_words_on_rim'] == '1']


def run(executable, shape, masks, budget, seed=None):
    env = os.environ.copy()
    if seed is not None:
        env['H82_SEED_FILE'] = str(seed)
    args = [str(executable), shape, masks, str(budget), '100', '1']
    process = subprocess.run(args, env=env, text=True, capture_output=True, check=True)
    row = dict(item.split('=') for item in process.stdout.splitlines()[0].split())
    assert int(row['cutoffs']) == 0
    return row


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('executable', type=Path)
    parser.add_argument('--nodes', type=int, default=10000)
    parser.add_argument('--jobs', type=int, default=6)
    args = parser.parse_args()
    inputs = parents()
    assert len(inputs) == 348
    def one(item):
        shape, masks = item
        result = run(args.executable.resolve(), shape, masks, args.nodes)
        return {'parent': shape, **result}
    with ThreadPoolExecutor(args.jobs) as pool:
        writer = None
        for i, row in enumerate(pool.map(one, inputs), 1):
            if writer is None:
                writer = csv.DictWriter(sys.stdout, fieldnames=row)
                writer.writeheader()
            writer.writerow(row)
            if i % 50 == 0:
                print(f'{i}/{len(inputs)} parents', file=sys.stderr, flush=True)


if __name__ == '__main__':
    main()
