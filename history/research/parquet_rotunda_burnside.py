"""Burnside count of the paired rotundas, using only the standard library.

Run python3.10 research/parquet_rotunda_burnside.py. The input contains
only pairs of sets, no counts, maps, or realizations. Regenerate it with
parquet_rotunda_cuts.py. Upper wheel spokes and rim edges are ABCDE and
abcde, lower ones FGHIJ and fghij. The rim edge at i joins i to i+1.
Digits 01234 and 56789 mean ordinary upper and lower shifts, respectively.
A base key specifies a pattern of *restored* lateral panels followed by
two pole bits. An ordinary shift is possible only at an unmarked position.
"""

from collections import Counter
from functools import cache
from itertools import product
import json
from pathlib import Path


CUTS = Path(__file__).with_name('parquet_rotunda_cuts.json')
LABELS = 'ABCDEabcdeFGHIJfghij0123456789'
KINDS = ('seam', 'rectangles0', 'rectangles1', 'trapezoids1', 'antiprism')


def group(kind):
    """Permute the 20 contacts, the 10 directed shifts and the two poles."""
    for a, d, swap in product(range(5), (1, -1), (0, 1)):
        if kind == 'antiprism' and (d == -1) != swap:
            continue
        image = {}
        for b in (0, 1):
            c = b ^ swap
            # The displaced rim is half a pentagon step out of phase.
            offset = (swap + d*b - c)//2 if kind.endswith('1') else 0
            for i in range(5):
                j = (a + d*i + offset) % 5
                image[10*b+i] = 10*c+j
                image[10*b+5+i] = 10*c+5+(j - (d == -1)) % 5
                image[20+5*b+i] = 20+5*c+j
            image[30+b] = 30+c
        yield tuple(image[i] for i in range(32))


def shifts(positions):
    for word in product((None, 0, 1), repeat=len(positions)):
        yield frozenset(20+5*b+i for i, b in zip(positions, word) if b is not None)


def bases(kind):
    """One representative per restoration orbit, with its stabilizer."""
    G = list(group(kind))
    seen = set()
    for lateral in shifts(range(5) if kind == 'seam' else ()):
        for poles in ((), (30,), (31,), (30, 31)):
            R = lateral.union(poles)
            if R in seen:
                continue
            H = []
            for g in G:
                moved = frozenset(g[i] for i in R)
                seen.add(moved)
                if moved == R:
                    H.append(g)
            word = ''.join('+' if 20+i in R else '-' if 25+i in R else '0'
                           for i in range(5)) if kind == 'seam' else kind
            key = word + '/' + ''.join(str(int(i in R)) for i in (30, 31))
            yield key, R, H


def contacts(R):
    for b, i in product(range(2), range(5)):
        if 20+5*b+i in R:
            continue
        if 30+b not in R:
            yield 10*b+i
        if 20+5*b+(i+1)%5 not in R:
            yield 10*b+5+i


@cache
def flags(n):
    """Truth tables for n Boolean variables, packed as Python integers."""
    all_sets = (1 << (1 << n)) - 1
    return all_sets, [int(('1'*(1 << i) + '0'*(1 << i)) * (1 << (n-1-i)), 2)
                      for i in range(n)]


def fixed(sites, g, pairs, shifts_on):
    # A fixed set takes a whole permutation cycle or none of it.
    index = {}
    n = 0
    for v in sites:
        if v in index:
            continue
        while v not in index:
            index[v] = n
            v = g[v]
        n += 1
    if not pairs:
        return 1 << n, 1 << n
    universe, variables = flags(n)
    def hits(side):
        if not shifts_on.isdisjoint(side):
            return universe
        result = 0
        for v in side:
            if v < 20:
                result |= variables[index[v]]
        return result

    allowed = universe
    for left, right in pairs:
        allowed &= ~(hits(left) ^ hits(right))
    return allowed.bit_count(), 1 << n


def count(kind, cuts):
    order = len(list(group(kind)))
    identity = tuple(range(32))
    totals = Counter()
    for key, R, H in bases(kind):
        pairs = [[{LABELS.index(x) for x in side} for side in pair] for pair in cuts[key]]
        sites = tuple(contacts(R))
        free = [i for i in range(5) if 20+i not in R and 25+i not in R]
        copies, rem = divmod(order, len(H))
        assert not rem
        totals['bases'] += 1
        for S in shifts(free if kind == 'seam' else ()):
            for g in H:
                if any(g[i] not in S for i in S):
                    continue
                good, all_choices = fixed(sites, g, pairs, S)
                # Conjugate stabilizers have the same sum over nonidentity elements.
                totals['identity' if g == identity else 'others'] += copies * good
                totals['unrestricted'] += copies * all_choices
                totals['cores'] += copies
    totals['order'] = order
    totals['types'] = totals['identity'] + totals['others']
    for col in ('cores', 'unrestricted', 'types'):
        totals[col], rem = divmod(totals[col], order)
        assert not rem
    return totals


if __name__ == '__main__':
    cuts = json.loads(CUTS.read_text())
    assert set(cuts) == {k for kind in KINDS for k, _, _ in bases(kind)}
    counts = {kind: count(kind, cuts) for kind in KINDS}
    columns = ('bases', 'cores', 'order', 'identity', 'others', 'types')
    print(f"{'Join':15}", *(f'{k:>13}' for k in columns))
    for kind, row in counts.items():
        print(f'{kind:15}', *(f'{row[k]:13,}' for k in columns))
    print('All cores', sum(r['cores'] for r in counts.values()))
    print('Without cuts', format(sum(r['unrestricted'] for r in counts.values()), ','))
    print('Admissible types', format(sum(r['types'] for r in counts.values()), ','))
