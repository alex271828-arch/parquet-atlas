"""Evaluate the rotunda Burnside terms directly by inclusion-exclusion.

Run python3.10 research/parquet_rotunda_fixed_sums.py. This reads only the
finite pair lists. It does not enumerate either shifts or opening subsets.
Use --polynomials to print all fixed counts as sums of powers of 2 and 3.
"""

from collections import Counter
import argparse
import json

from parquet_rotunda_burnside import CUTS, KINDS, LABELS, bases, contacts, group


def coefficients(pairs):
    """Multiply (1-z_P-z_N+2z_{P union N}), using z_A z_B=z_{A union B}."""
    poly = {0: 1}
    for pair in pairs:
        p, n = (sum(1 << LABELS.index(x) for x in side) for side in pair)
        result = Counter(poly)
        for u, c in poly.items():
            result[u | p] -= c
            result[u | n] -= c
            result[u | p | n] += 2*c
        poly = {u:c for u,c in result.items() if c}
    return poly


def cycle(i, g):
    mask = 0
    while not (mask >> i) & 1:
        mask |= 1 << i
        i = g[i]
    return mask


def fixed_poly(kind, R, g, poly):
    """Return coefficients of terms 2^i 3^j for this fixed restoration."""
    edges = {cycle(i, g) for i in contacts(R)}
    positions = set()
    if kind == 'seam':
        for i in range(5):
            if 20+i in R or 25+i in R:
                continue
            a, b = sorted((cycle(20+i, g), cycle(25+i, g)))
            # If a cycle takes both signs at one position, only 0 is possible.
            if a != b:
                positions.add((a, b))
    answer = Counter()
    for u, c in poly.items():
        i = sum((u & e) == 0 for e in edges)
        j = 0
        for a, b in positions:
            choices = 1 + ((u & a) == 0) + ((u & b) == 0)
            i += choices == 2
            j += choices == 3
        answer[i, j] += c
    return clean(answer)


def clean(values):
    return Counter({k:v for k,v in values.items() if v})


def evaluate(poly):
    return sum(c * 2**i * 3**j for (i, j), c in poly.items())


def expression(poly):
    terms = []
    for (i,j), c in sorted(poly.items(), reverse=True):
        term = [str(abs(c))] if abs(c) != 1 else []
        if i:
            term.append(f'2^{i}')
        if j:
            term.append(f'3^{j}')
        sign = ' - ' if c < 0 else ' + '
        terms.append(sign + ('*'.join(term) or '1'))
    return ''.join(terms).strip().removeprefix('+ ')


def family(g):
    """Group elements by whether they swap caps and their action on a rim."""
    if g[30] == 30:
        if (g[1]-g[0]) % 5 != 1:
            return 'mirror'
        return 'identity' if g[0] == 0 else 'rotation'
    if (g[1]-g[0]) % 5 != 1:
        return 'swap mirror'
    return 'central swap' if g[g[0]] == 0 else 'swap rotation'


def fixed_sums(kind, cuts):
    G = list(group(kind))
    totals = {g:Counter() for g in G}
    by_lateral = {g:Counter() for g in G}
    for key, R, H in bases(kind):
        poly = coefficients(cuts[key])
        local = {g:fixed_poly(kind, R, g, poly) for g in H}
        r = sum(i < 30 for i in R)
        # Move the representative to each labelled copy exactly once,
        # transporting its stabilizer by conjugation.
        seen = set()
        for t in G:
            image = frozenset(t[i] for i in R)
            if image in seen:
                continue
            seen.add(image)
            inv = tuple(t.index(i) for i in range(len(t)))
            for g, values in local.items():
                h = tuple(t[g[i]] for i in inv)
                totals[h].update(values)
                by_lateral[h][r] += evaluate(values)
        assert len(seen)*len(H) == len(G)
    grouped, details, multiplicity = {}, {}, Counter()
    for g, values in totals.items():
        name = family(g)
        p = clean(values)
        grouped.setdefault(name, p)
        details.setdefault(name, by_lateral[g])
        assert grouped[name] == p and details[name] == by_lateral[g]
        assert sum(details[name].values()) == evaluate(p)
        multiplicity[name] += 1
    order = ('identity','rotation','mirror','central swap','swap rotation','swap mirror')
    rows = [(k, multiplicity[k], grouped[k]) for k in order if k in grouped]
    return rows, details


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--polynomials', action='store_true')
    args = parser.parse_args()
    cuts = json.loads(CUTS.read_text())
    total = 0
    for kind in KINDS:
        rows, details = fixed_sums(kind, cuts)
        print(kind)
        if kind == 'seam':
            print('  Lateral restorations and fixed choices per element')
            print('  r', *(f'{k:>14}' for k,_,_ in rows))
            for r in range(6):
                print(f'  {r}', *(f'{details[k][r]:14,}' for k,_,_ in rows))
        for name, m, p in rows:
            print(f'  {name:14} {m} x {evaluate(p):11,}', end='')
            print('    per element: ' + expression(p) if args.polynomials else '')
        identity = evaluate(rows[0][2])
        others = sum(m*evaluate(p) for _,m,p in rows[1:])
        count, rem = divmod(identity + others, sum(m for _,m,_ in rows))
        assert not rem
        print(f'  I = {identity:,}    J = {others:,}    orbits = {count:,}')
        total += count
    print(f'All orbits = {total:,}')


if __name__ == '__main__':
    main()
