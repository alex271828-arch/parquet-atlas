"""Check the whole set of surviving maps, including each verdict, up to reflection."""
import argparse
from collections import Counter
import hashlib
from pathlib import Path

from parquet_az345_prototype_check import parse_faces
from parquet_c20_collar import code


def read_candidates(path):
    candidates = Counter()
    for line in path.read_text().splitlines():
        verdict, _, faces = line.partition(' ')
        if verdict not in {'advance', 'deferred'}:
            raise ValueError(f'unexpected survivor record in {path}')
        candidates[(verdict, code(parse_faces(faces)))] += 1
    if any(count != 1 for count in candidates.values()):
        raise ValueError(f'duplicate survivor in {path}')
    return candidates


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('fixed_cut', type=Path)
    parser.add_argument('control', type=Path)
    args = parser.parse_args()
    actual = read_candidates(args.fixed_cut)
    expected = read_candidates(args.control)
    if actual != expected:
        raise ValueError(f'{len(expected-actual)} missing and {len(actual-expected)} extra records')
    digest = hashlib.sha256()
    for verdict, key in sorted(actual):
        digest.update(f'{verdict} {key}\n'.encode())
    print(f'matched={len(actual)} missing=0 extra=0 digest={digest.hexdigest()}')
