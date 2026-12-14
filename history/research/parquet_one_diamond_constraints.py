"""Find all opening rules on one-diamond cores by exact row reduction.

Use detect(CoreTopology(code)) in a CRP project script. Each bit i is the
i-th entry of t.optional in increasing dart order. The returned record gives
the two alternating sets L and R. A sync record means sum(L)=sum(R). A hit
record means sum(L)-sum(R)=phi**(-j) times the combined length of one or
two old edges F, indexed in increasing order of their smaller darts.

No positive-length solver or prior list of opening masks is used here.
Necessity follows from these identities. Sufficiency for the finite family
is checked by attaining the independently known realization count for each
core after the full map symmetry reduction.
"""
from collections import Counter, defaultdict
from itertools import combinations
import csv
import gzip
import json
from pathlib import Path

from flint import ctx
from parquet_mixed_chains import REAL
from parquet_pass_b_saturated_parents import CoreTopology, unsaturate, remove_caps
from parquet_rim10_realization import echelon
from parquet_sixty_43443_remaining_families import move, symmetries
from parquet_sixty_q27_core_lengths import _system
from parquet_sixty_trivalent_sweep import DATA, fingerprint


def add(a, b, factor=1):
    z = a.copy()
    for i, x in b.items():
        y = z.get(i, 0) + factor*x
        if y == 0:
            z.pop(i, None)
        else:
            z[i] = y
    return z


def project(t):
    """Write each edge length as a linear form on the closure kernel."""
    names, _, cols, M = _system(t)
    rows = [{} for _ in range(M.shape[0])]
    for j, col in enumerate(cols):
        for i, val in col.items():
            rows[i][j] = val
    n = len(names)
    k = n - len(t.optional)
    assert names[k:] == [('split', v) for v in sorted(t.optional)]
    piv = echelon(rows)
    forms = [None]*n
    for j in range(n-1, -1, -1):
        if j not in piv:
            forms[j] = {j: REAL(1)}
            continue
        v = {}
        for i, coeff in piv[j].items():
            v = add(v, forms[i], -coeff)
        forms[j] = v
    return forms[:k], forms[k:]


def alternating(t):
    """Enumerate partitions along simple paths of length 2 or 4 and 4-cycles."""
    edges = [(a[1], b[1]) for a, b in t.optional.values()]
    for width in (1, 2):
        for active in combinations(range(len(edges)), 2*width):
            for mates in combinations(active[1:], width-1):
                left = (active[0], *mates)
                right = tuple(i for i in active if i not in left)
                # The two classes are disjoint matchings whose union is connected.
                if any(len({v for i in g for v in edges[i]}) != 2*width
                       for g in (left, right)):
                    continue
                seen = set(edges[active[0]])
                for _ in active:
                    for i in active:
                        if not seen.isdisjoint(edges[i]):
                            seen.update(edges[i])
                if any(not set(edges[i]) <= seen for i in active):
                    continue
                assert len(seen) in (2*width, 2*width + 1)
                path = ('C' if len(seen) == 2*width else 'P') + str(2*width)
                yield path, left, right


def identities(t):
    if len(t.optional) < 2:
        return
    old, split = project(t)
    by_support = defaultdict(list)
    for i, v in enumerate(old):
        by_support[frozenset(v)].append(i)
    phi = (REAL(5).sqrt()+1)/2
    for path, left, right in alternating(t):
        p = sum(1 << i for i in left)
        q = sum(1 << i for i in right)
        delta = {}
        for i in left:
            delta = add(delta, split[i])
        for i in right:
            delta = add(delta, split[i], -1)
        if not delta:
            yield 'sync', path, p, q, None, []
            continue
        for sign in (1, -1):
            a, b = (p, q) if sign == 1 else (q, p)
            for j in (0, 1, 2):
                r = {i: sign*(phi**j)*x for i, x in delta.items()}
                for k in by_support.get(frozenset(r), ()):
                    if r == old[k]:
                        yield 'hit', path, a, b, j, [k]
                for k, v in enumerate(old):
                    diff = add(r, v, -1)
                    for h in by_support.get(frozenset(diff), ()):
                        if k < h and diff == old[h]:
                            yield 'hit', path, a, b, j, [k, h]


def detect(t):
    with ctx.workprec(196):
        records = list(identities(t))
    if not records:
        return None
    assert len({r[:4] for r in records}) == 1
    kind, path, a, b, j, F = min(records, key=lambda r:(len(r[5]), r[4], r[5]))
    return dict(kind=kind, path=path, L=a, R=b, j=j, F=F)


def allowed(rule, m):
    if rule is None:
        return True
    if rule['kind'] == 'hit':
        return bool(rule['L'] & m)
    return bool(rule['L'] & m) == bool(rule['R'] & m)


def verify():
    folder = DATA/'parquet-atlas-remainder'
    with (folder/'ordinary-cores.csv').open() as stream:
        rows = [r for r in csv.DictReader(stream) if r['group'] == 'One diamond']
    with gzip.open(folder/'templates-and-inverses.json.gz', 'rt') as stream:
        archive = json.load(stream)
    records = {}
    cores, types = Counter(), Counter()
    raw, feasible = 0, 0
    for row in rows:
        uid = row['core']
        tid, ops = archive['from_template_to_core'][uid]
        code = tuple(map(tuple, archive['templates'][tid]))
        for op in ops:
            code = unsaturate(code, op['open_pairs'])
            if op['remove_cap_faces']:
                code, _ = remove_caps(CoreTopology(code), op['remove_cap_faces'])
        assert fingerprint(code) == uid
        t = CoreTopology(code)
        rule = detect(t)
        if rule:
            records[uid] = rule
        key = (rule['kind'], rule['path']) if rule else ('free', '-')
        G = symmetries(t, sorted(t.optional))
        masks = {m for m in range(1 << len(t.optional)) if allowed(rule, m)}
        assert all({move(m, g) for m in masks} == masks for g in G)
        n = len({min(move(m, g) for g in G) for m in masks})
        assert n == int(row['types'])
        raw += 1 << len(t.optional)
        feasible += len(masks)
        cores[key] += 1
        types[key] += n
    assert (raw, feasible, sum(cores.values()), sum(types.values())) == (5927, 4975, 446, 4185)
    for key in sorted(cores):
        print(*key, cores[key], types[key])
    return records


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run with assertions enabled')
    verify()
