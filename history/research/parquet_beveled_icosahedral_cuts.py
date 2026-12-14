"""Enumerate beveled icosahedral cuts using only the marked icosahedron.

Python 3.10+, NetworkX and SymPy. Keep parquet_icosahedron_midpoint.py
in the same directory for its labelling, symmetries and polynomial helpers.
Run with --json FILE for all canonical (cut, bevels) and their opening tests.
No census data enter the enumeration. The optional --crosswalk FILE adds
census IDs only after all counts have been computed and checked.
"""
import argparse
import json
from collections import Counter
from functools import cache
from itertools import combinations
from pathlib import Path

from parquet_icosahedron_midpoint import (
    E, F, GROUP, K, Q, RING, V, cycles, label, phi, product_on, word,
)

ONE, ZERO = K.one, K.zero
PROFILE = tuple(t / K.convert(2) for t in (ONE, phi, ZERO, phi, ONE))
EDGE_BIT = {e: 1 << i for i, e in enumerate(E)}


def project(rows, stop):
    """Sparse echelon form over Q(sqrt(5)). Discard pivots before stop."""
    pivots = {}
    for data in rows:
        row = {j: x for j, x in data.items() if x}
        while row:
            i = min(row)
            factor = row[i]
            if i not in pivots:
                pivots[i] = {j: x / factor for j, x in row.items()}
                break
            for j, x in pivots[i].items():
                value = row.get(j, ZERO) - factor*x
                if value:
                    row[j] = value
                else:
                    row.pop(j, None)
    return [r for i, r in sorted(pivots.items()) if i >= stop]


def relations(S, contacts, eligible):
    """Eliminate the 20 old supports, then the cut supports.

    Columns after 31 are first z on contacts, then w on every eligible
    bevel. Set w=0 outside the chosen matching after this elimination.
    """
    rows = []
    for u in set(V) - S:
        r = RING[u]
        fs = [F.index(tuple(sorted((u, r[i], r[(i+1) % 5])))) for i in range(5)]
        coeff = (-ONE, phi, -phi, ONE)
        for j in (0, 1):
            row = dict(zip(fs[j:j+4], coeff))
            for i, v in enumerate(r):
                if v in S:
                    continue
                col = 32 + len(contacts) + eligible.index(tuple(sorted((u, v))))
                row[col] = -sum((a * PROFILE[(j+k-i) % 5] for k, a in enumerate(coeff)), ZERO)
            rows.append(row)
    for j, (u, v) in enumerate(contacts):
        f, g = (i for i, t in enumerate(F) if u in t and v in t)
        rows.append({20+u: ONE, 20+v: ONE, f: -ONE, g: -ONE, 32+j: -ONE})
    return [{i-32: v for i, v in r.items()} for r in project(rows, 32)]


def matchings(edges, used=()):
    for i, (u, v) in enumerate(edges):
        if u not in used and v not in used:
            yield ((u, v),)
            for rest in matchings(edges[i+1:], used+(u, v)):
                yield ((u, v),) + rest


def mask(edges, g):
    return sum(EDGE_BIT[tuple(sorted((g[u], g[v])))] for u, v in edges)


def possible_b(S, M):
    """At least one remnant can have exactly one acute corner."""
    split = Counter()
    for u, v in M:
        for a, b in ((u, v), (v, u)):
            r = RING[a]
            j = r.index(b)
            split[tuple(sorted((a, r[(j+2) % 5], r[(j+3) % 5])))] += 1
    for f in F:
        c = len(S.intersection(f))
        fixed = 3 - c - split[f]
        if fixed <= 1 <= fixed + c*(c-1)//2:
            return True
    return False


def parents():
    seen = set()
    for s in range(1 << 12):
        if s in seen:
            continue
        S = {i for i in V if s >> i & 1}
        images = [sum(1 << g[i] for i in S) for g in GROUP]
        seen.update(images)
        H = [g for g, x in zip(GROUP, images) if x == s]
        assert min(images) == s and len(H)*len(set(images)) == 120
        contacts = [e for e in E if set(e) <= S]
        eligible = [e for e in E if S.isdisjoint(e)]
        if eligible:
            yield S, H, contacts, eligible, relations(S, contacts, eligible)
    assert len(seen) == 4096


@cache
def sign(x):
    if not x:
        return 0
    pos = K.to_sympy(x).is_positive
    assert pos is not None
    return 1 if pos else -1


def ray_signs(cols, constraints, linear):
    """Signs of a linear form on nonnegative kernel rays.

    Return the empty set if the kernel contains no strictly positive point.
    A ray has one-dimensional kernel on its support and all entries there
    have the same sign. At most six width columns need to be considered.
    """
    if not constraints:
        return {sign(linear.get(j, ZERO)) for j in cols}
    covered, signs = set(), set()
    for size in range(1, min(len(cols), len(constraints)+1)+1):
        for sub in combinations(cols, size):
            basis = project([{j: r[j] for j in sub if j in r} for r in constraints], 0)
            if len(basis) != size-1:
                continue
            free, = set(sub) - {min(r) for r in basis}
            y = {free: ONE}
            for r in reversed(basis):
                i = min(r)
                y[i] = -sum((c*y[j] for j, c in r.items() if j != i), ZERO)
            if all(sign(v) > 0 for v in y.values()):
                covered.update(sub)
                signs.add(sign(sum((y[j]*linear.get(j, ZERO) for j in sub), ZERO)))
    return signs if covered == set(cols) else set()


def classify(M, contacts, eligible, rows):
    m = len(contacts)
    mixed = [r for r in rows if min(r) < m]
    widths = [r for r in rows if min(r) >= m]
    assert len(mixed) <= 1
    row = mixed[0] if mixed else {}
    cols = [m + eligible.index(e) for e in M]
    # Mixed row is L(z)+linear(w)=0. The signs refer to linear, not -linear.
    signs = ray_signs(cols, widths, row)
    if not signs:
        return None
    if not mixed or {-1, 1} <= signs:
        return 'free', set(), set()
    P = {j for j in range(m) if sign(row.get(j, ZERO)) > 0}
    N = {j for j in range(m) if sign(row.get(j, ZERO)) < 0}
    assert P and N and len(P) == len(N)
    if signs == {0}:
        return 'balance', P, N
    return 'required', P if -1 in signs else N, set()


def counts(H, contacts, rule):
    """Average fixed-set polynomials evaluated at Q=2**40 without carries."""
    mode, P, N = rule
    total = 0
    for g in H:
        orbits = list(cycles(g, contacts))

        def miss(A):
            return product_on(c for c in orbits if c.isdisjoint(A))

        fixed = product_on(orbits)
        if mode == 'balance':
            fixed -= miss(P) + miss(N) - 2*miss(P | N)
        if mode == 'required':
            fixed -= miss(P)
        total += fixed
    poly, remainder = divmod(total, len(H))
    assert not remainder and poly < Q**(len(contacts)+1)
    return [(poly // Q**j) % Q for j in range(len(contacts)+1)]


def generate():
    stats = Counter()
    rows = []
    for S, H, contacts, eligible, equations in parents():
        for M in matchings(eligible):
            m = mask(M, V)
            if any(mask(M, g) < m for g in H):
                continue
            stats['orbits'] += 1
            branch = possible_b(S, M)
            if not branch:
                assert not contacts
                stats['no_B'] += 1
            rule = classify(M, contacts, eligible, equations)
            if rule is None:
                if branch:
                    stats['incompatible_after_B'] += 1
                continue
            stab = [g for g in H if mask(M, g) == m]
            hist = counts(stab, contacts, rule)
            kind, P, N = rule
            assert hist[-1] == 1 and hist[0] == int(kind != 'required')
            rows.append(dict(
                cut=word(S), bevels=list(map(word, M)), contacts=list(map(word, contacts)),
                in_pass_B_branch=branch, rule=kind,
                P=[word(contacts[i]) for i in sorted(P)],
                N=[word(contacts[i]) for i in sorted(N)],
                stabilizer=len(stab), by_openings=hist, types=sum(hist),
            ))
    assert stats == dict(orbits=2356, no_B=84, incompatible_after_B=1286)
    print(dict(stats))
    for name, subset in [('Pass B branch', [r for r in rows if r['in_pass_B_branch']]),
                         ('Entire construction', rows)]:
        print(name, len(subset), 'cores,', sum(r['types'] for r in subset), 'types')
        for mode in ('free', 'balance', 'required'):
            selected = [r for r in subset if r['rule'] == mode]
            print(' ', mode, len(selected), sum(r['types'] for r in selected))
    return sorted(rows, key=lambda r: (
        len(r['cut']), len(r['bevels']), sum(1 << label.index(i) for i in r['cut']),
        sum(1 << E.index(tuple(label.index(i) for i in e)) for e in r['bevels'])))


def add_ids(rows, path):
    refs = json.loads(path.read_text())
    data = {(r['cut'], tuple(r['bevels'])): r for r in refs}
    assert len(rows) == len(data) == len({r['core'] for r in refs})
    for r in rows:
        ref = data.pop((r['cut'], tuple(r['bevels'])))
        assert r['types'] == ref['pass_B'] + ref['later']
        assert r['in_pass_B_branch'] == (ref['pass_B'] > 0)
        r.update(ref)
    assert not data


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Enable verification assertions')
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--json', type=Path)
    parser.add_argument('--crosswalk', type=Path)
    args = parser.parse_args()
    rows = generate()
    if args.crosswalk:
        add_ids(rows, args.crosswalk)
    if args.json:
        record = dict(
            labels=label, edges=list(map(word, E)), faces=list(map(word, F)),
            group=[''.join(label[i] for i in g) for g in sorted(GROUP)],
            rules={'free': 'Any subset of contacts.',
                   'required': 'Meet P.',
                   'balance': 'Meet both P and N or neither.'},
            equivalence='Minimize the cut, bevel and opening masks in that order under the same permutation. First bit is least significant.',
            by_openings='Entry r counts orbits of patterns with r open contacts, starting at r=0.',
            in_pass_B_branch='True for the 986 cores represented in pass B, including their later descendants.',
            cores=rows,
        )
        args.json.write_text(json.dumps(record, indent=2)+'\n')
