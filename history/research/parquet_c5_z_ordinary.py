"""Count pass-five trapezoids removed by paired short-edge contraction.

These are combinatorial cores. The reverse marked-edge expansion is tested by
the original contraction code. A PP realization of the quotient is a separate
condition.
"""
import argparse
import gzip
import json
from collections import Counter, defaultdict
from parquet_rim10_search_topology import map_code
from parquet_sixty_q27_contract_maps import contract
from parquet_sixty_trivalent_sweep import fingerprint
from parquet_z_3344_paired_anchors import save
from parquet_z_trivalent_totals import OUT


def compressed(faces, third_angles):
    stars = defaultdict(list)
    short = Counter()
    for ring, word in faces:
        for i, (v, a) in enumerate(zip(ring, word, strict=True)):
            stars[v].append(a)
            j = (i + 1) % len(ring)
            if a == word[j] == 6:
                assert sorted(word) == [3, 3, 6, 6]
                short[tuple(sorted((v, ring[j])))] += 1
    allowed = {tuple(sorted((k, 6, 6))) for k in third_angles}
    remove = sum(1 for (a, b), k in short.items() if k == 2 and
                 all(tuple(sorted(stars[v])) in allowed for v in (a, b)))
    return sum(short.values()), remove


def run(third_angles=(5,)):
    rows = {}
    counts = Counter()
    core_sets = defaultdict(set)
    with gzip.open(OUT / 'parquet-pass-5-maps.jsonl.gz') as data:
        for row in map(json.loads, data):
            z, pairs = compressed(row['faces'], third_angles)
            if not z:
                continue
            core = row['id']
            outcome = 'none'
            if pairs:
                reduced, removed = contract(map_code(row['faces'], None), third_angles=third_angles)
                assert removed == pairs
                core = fingerprint(reduced)
                outcome = 'all' if z == 2 * pairs else 'some'
            counts[outcome] += 1
            core_sets[outcome].add(core)
            rows[row['id']] = dict(core=core, Z=z, removed_pairs=pairs)
    return dict(maps=len(rows), counts=counts,
                distinct_cores=len(set().union(*core_sets.values())),
                core_count={o: len(q) for o, q in core_sets.items()}, records=rows)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--all-pairs', action='store_true',
                        help='admit any third angle at each endpoint on the pass-five budget')
    general = parser.parse_args().all_pairs
    d = run((3, 4, 5) if general else (5,))
    name = 'parquet-c5-z-pair-cores.json.gz' if general else 'parquet-c5-z-ordinary.json.gz'
    save(OUT / name, d)
    print({k: v for k, v in d.items() if k != 'records'})
