"""Count type orbits from a generator basis. Usage: python3 count.py basis.json.gz"""
import gzip
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
from collections import Counter


def fixed_problem(generators, perm):
    """A fixed union is a union of generators enlarged to whole cycles."""
    n = len(perm)
    assert sorted(perm) == list(range(n))
    assert {sum(1 << j for i, j in enumerate(perm) if m >> i & 1)
            for m in generators} == set(generators)
    cycles, seen = [], 0
    for i in range(n):
        if seen >> i & 1:
            continue
        c = 0
        while not (c >> i & 1):
            c |= 1 << i
            i = perm[i]
        cycles.append(c)
        seen |= c
    # Use one bit per cycle. Enlarging a generator takes the union of
    # its images under all powers of perm, so preserves feasibility.
    masks = {sum(1 << i for i, c in enumerate(cycles) if m & c) for m in generators}
    return ' '.join(map(str, [len(cycles), len(masks), *sorted(masks)]))


def main(path):
    rows = json.loads(gzip.decompress(Path(path).read_bytes()))
    problems = [fixed_problem(r['gen'], g) for r in rows for g in r['group']]
    here = Path(__file__).resolve().parent
    with tempfile.TemporaryDirectory(dir=here) as folder:
        exe = Path(folder) / 'unions'
        subprocess.run([os.environ.get('CXX', 'c++'), '-std=c++17', '-O3',
                        here / 'unions.cpp', '-o', exe], check=True)
        result = subprocess.check_output([exe], text=True, input='\n'.join(problems))
    counts = list(map(int, result.split()))
    assert len(counts) == len(problems)
    fixed = iter(counts)
    totals = Counter()
    for row in rows:
        group = row['group']
        orbits, rem = divmod(sum(next(fixed) for _ in group), len(group))
        assert not rem and orbits > 0
        totals[row['mode']] += orbits
    for mode, n in sorted(totals.items()):
        print(mode, n)
    print('Total', sum(totals.values()))


if __name__ == '__main__':
    main(sys.argv[1])
