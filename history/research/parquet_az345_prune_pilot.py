"""Count archived maps that pass the Z ring lookup, without creating any new output."""
import argparse
from collections import Counter
import gzip
import json
from pathlib import Path

from parquet_small_z_models import marked_rings, words_key


def records(path):
    with gzip.open(path, 'rt') as rows:
        for line in rows:
            yield json.loads(line)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--vertices', type=int, default=8)
    args = parser.parse_args()
    root = Path(__file__).resolve().parents[1] / 'output'
    prefix = f'v{args.vertices:02}'
    with gzip.open(root / 'parquet-small-z-census.json.gz', 'rt') as source:
        archive = json.load(source)
    allowed = {words_key(row['ring']) for row in archive['belts'].values()}
    pilot = root / 'parquet-az345'
    controls = {r['id'] for r in records(pilot / 'verdicts' / (prefix+'.jsonl.gz'))
                if r['status'] == 'realized'}
    counts = Counter()
    for row in records(pilot / 'raw' / (prefix+'.jsonl.gz')):
        counts['raw'] += 1
        faces = [(tuple(vertices),tuple(word)) for vertices,word in row['faces']]
        if not any(len(w) == 4 and w[0] != w[2] for _,w in faces):
            continue
        rings = marked_rings(faces)
        assert rings
        counts['containing_Z'] += 1
        passed = all(ring in allowed for _,ring in rings)
        counts['all_Z_rings_pass'] += passed
        if row['id'] in controls:
            assert passed
            counts['realized_Z_controls'] += 1
    print(json.dumps(dict(counts), sort_keys=True))


if __name__ == '__main__':
    main()
