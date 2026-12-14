"""Screen full panel words at shared spokes of a trivalent belt.

screen(face, belt) takes a face word rooted at vertex 0 and the ordered pair
of nonseed labels at each vertex, from incoming to outgoing edge. It reports
rooted assignments, identifying reversal when it preserves the rooted belt.
Running this file demonstrates the test on both trivalent (6,12^10) belts.
"""

import json
from itertools import product
from math import prod

from flint import ctx

from parquet_hp_outer import ball, can_span, pair_gap, words
from parquet_mixed_chains import tri_cos
from parquet_trivalent_ring import totals


def flip_panel(word):
    # Reversing the marked edge exchanges its ends and reverses the far chain.
    return (word[1], word[0], *word[:1:-1])


def screen(face, belt):
    ctx.prec = 192
    n = len(face)
    if n != len(belt) or n < 3 or any(len(state) != 2 for state in belt):
        raise ValueError("A trivalent sector pair is required at each face vertex.")
    belt = tuple(tuple(state) for state in belt)
    domains = [words(state[1], belt[(i+1) % n][0]) for i, state in enumerate(belt)]
    compatible = []
    for i, (a, b) in enumerate(belt):
        fold = ball(tri_cos(a, b, face[i], True))
        # The incoming panel supplies its third label at the far end of
        # this spoke. The outgoing panel supplies its last label there.
        compatible.append({
            (left, right) for left, right in product(domains[i-1], domains[i])
            if can_span((left[2], right[-1]), pair_gap(left[2], right[-1], fold))
        })

    def extend(path):
        i = len(path)
        if i == n:
            if (path[-1], path[0]) in compatible[0]:
                yield path
            return
        for word in domains[i]:
            if not path or (path[-1], word) in compatible[i]:
                yield from extend(path + (word,))

    survivors = list(extend(()))
    raw = prod(len(domain) for domain in domains)
    result = {'face': face, 'belt': belt, 'raw': {'oriented': raw},
              'after_spoke_test': {'oriented': len(survivors)}}
    if all(face[i] == face[-i] and belt[i] == belt[-i][::-1] for i in range(n)):
        def reflect(path):
            return tuple(flip_panel(word) for word in reversed(path))

        raw_fixed = prod(len(domain) for domain in domains[:n//2])
        if n % 2:
            raw_fixed *= sum(w == flip_panel(w) for w in domains[n//2])
        fixed = sum(path == reflect(path) for path in survivors)
        result['raw'] = totals(raw, raw_fixed)
        result['after_spoke_test'] = totals(len(survivors), fixed)
        survivors = sorted({min(path, reflect(path)) for path in survivors})
    result['surviving_assignments'] = survivors
    return result


if __name__ == '__main__':
    from parquet_eleven_belts import FACE, certify

    belts = (r['corner_states'] for r in certify()['belts'])
    print(json.dumps([screen(FACE, belt) for belt in belts
                      if all(len(state) == 2 for state in belt)], indent=2))
