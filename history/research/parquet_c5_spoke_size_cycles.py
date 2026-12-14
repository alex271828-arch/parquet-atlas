"""Propagate equality and strict length comparisons around pentagon spokes.

The unglued outer rim is free. Only the two spoke lengths of each whole face
are compared. A ring with a weak inequality all the way around and at least
one strict step is impossible. This extends the all-Z long-base arrow test
by allowing comparison paths to pass through known equal edge lengths.
"""
from collections import Counter
from itertools import product
from math import prod

from parquet_belt_symmetry import belt_symmetries
from parquet_c5_anchored import OUT, SEED, load, save
from parquet_c5_open_tree_layers import slot_words


def compare(kind, word):
    """'+' means the outgoing spoke is strictly longer than the incoming."""
    if len(word) == 3:
        return '='
    if len(word) == 5:
        return '?'
    if word[0] == word[2]:
        # Opposite sides of a rectangle or parallelogram.
        return '=' if kind == 'panel' else '?'
    start, = (i for i in range(4) if word[i] == word[(i + 1) % 4] == 3)
    before, after = (3, 1) if kind == 'panel' else (0, 3)
    if start == after:
        return '+'
    if start == before:
        return '-'
    # The two legs are equal; a leg and a short base are freely ordered.
    return '=' if kind == 'panel' else '?'


def fixed_bad(counters):
    constant = prod(c['='] for c in counters)
    return sum(prod(c['='] + c[s] for c in counters) - constant for s in '+-')


def count(ring, baseline):
    slots = [(i, j) for i, fan in enumerate(ring)
             for j in (*range(len(fan) - 2), -1)]
    signs = [[compare(kind, w) for w in ws] for kind, ws in slot_words(ring)]
    counts = dict(zip(slots, map(Counter, signs), strict=True))
    group = belt_symmetries(SEED, ring)
    total_fixed = 0
    for k, d in group:
        if d == -1:
            continue  # Reflection reverses every strict cyclic inequality.
        unseen = set(slots)
        representatives = []
        while unseen:
            i, j = min(unseen)
            ref = counts[i, j]
            representatives.append(ref)
            while (i, j) in unseen:
                unseen.remove((i, j))
                i = (i + k) % len(ring)
                assert counts[i, j] == ref
        total_fixed += fixed_bad(representatives)
    bad, rem = divmod(total_fixed, len(group))
    assert rem == 0
    indexed_bad = fixed_bad(counts.values())
    if baseline['indexed'] <= 20000:
        direct = sum(('?' not in s and (('+' in s) != ('-' in s)))
                     for s in product(*signs))
        assert indexed_bad == direct
    return dict(indexed_input=baseline['indexed'], indexed_rejected=indexed_bad,
                input=baseline['unmarked_layer_orbits'], rejected=bad,
                surviving=baseline['unmarked_layer_orbits'] - bad)


def main():
    belts = load(OUT / 'parquet-pass-5.json')['belts']
    baseline = load(OUT / 'parquet-c5-layer-load.json.gz')
    records = {key: count(tuple(map(tuple, b['fans'])), baseline[key])
               for key, b in belts.items() if 'open' in b['closure_status']}
    by_tier = {}
    for tag in ('Q', 'U', 'H'):
        totals = Counter()
        for key, row in records.items():
            if key[0] == tag:
                totals.update(row)
                totals['belts'] += 1
                totals['affected'] += int(row['rejected'] > 0)
                totals['eliminated'] += int(row['surviving'] == 0)
        by_tier[tag] = totals
    assert len(records) == 245
    save(OUT / 'parquet-c5-spoke-size-cycles.json.gz', dict(
        scope='Consecutive spoke comparisons on raw first-layer word orbits',
        by_tier=by_tier, belts=records))
    print(by_tier)


if __name__ == '__main__':
    main()
