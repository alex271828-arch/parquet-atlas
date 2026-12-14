"""Generate and check the beveled paired-rotunda Atlas index.

Run with Python 3.10 from the research directory, optionally specifying
the destination JS file. Regenerate parquet-remaining-cores.csv first if
the census changes. The reference totals include the later passes.

Each row contains the zero-based RotIndex parent, matching, opening rules,
orbit counts by opening count, and census ID of the beveled map. A matching
uses the wheel edge numbers of RotIndex. In a rule [a,b], a choice must
meet both masks or neither. A mask of -1 means an unconditional hit.
"""
from collections import Counter
import csv
import json
from pathlib import Path
import sys

from parquet_remaining_cores import matchings
from parquet_rotunda_burnside import contacts, flags
from parquet_rotunda_explorer_index import joins, restorations, size_sets
from parquet_rotunda_fans import (
    CoreTopology, decorated_seam, oriented_faces, panel, raw_map, restored_faces,
)
from parquet_sixty_43334_194_intrinsic import opening_constraints
from parquet_sixty_q27_contract_maps import canonical
from parquet_sixty_q27_core_geometry_control import dart_alignment
from parquet_sixty_q27_independent_core_openings import vertex_actions
from parquet_sixty_trivalent_sweep import fingerprint

OUT = Path(__file__).resolve().parents[1] / 'output'


def site(a, b):
    """Wheel spokes come first, then the edges around the rim."""
    u, w = sorted((a, b))
    side, i = divmod(u - 20, 5)
    if w == 30 + side:
        return 10 * side + i
    assert w - u in (1, 4) and (w - 20) // 5 == side
    return 10 * side + 5 + (i if w - u == 1 else 4)


def parent_code(word, restored):
    """Identify every tip and contact in the labelling of the displayed join."""
    faces = decorated_seam(['0+-'.index(c) for c in word])
    t = CoreTopology(raw_map(oriented_faces(faces))[0])
    selected = {i for i in t.pentagons if panel(i) in restored}
    raw, original = restored_faces(t, selected)
    # The five old neighbors identify exactly the restored pentagon.
    tip = {frozenset(t.fid[t.twin[d]] for d in t.faces[i]): panel(i) for i in selected}
    p = CoreTopology(raw)
    marked = {s[0]: tip[frozenset(original[p.fid[d]] for d in s)]
              for s in p.stars if len(s) == 5}
    assert set(marked.values()) == set(restored)
    eligible = {site(marked[p.vid[d]], marked[p.vid[e]]): d
                for d, e in enumerate(p.twin)
                if d < e and p.vid[d] in marked and p.vid[e] in marked}
    sites = {v: site(*(panel(original[i]) for _, i in pair))
             for v, pair in p.optional.items()}
    assert set(sites.values()) == set(contacts(restored))
    return raw, p, eligible, sites


def child(raw, eligible, sites, matching):
    """Split each marked edge and transport the unchanged contact labels.

    Keep the old darts through the insertions, before canonicalization.
    This makes each site recoverable even if the final map is reflected.
    """
    a, n, o = map(list, zip(*raw))
    turn = [n[t] for t in o]
    prev = {j: i for i, j in enumerate(n)}
    for ix in matching:
        d = eligible[ix]
        e = o[d]
        g, h = turn[turn[n[d]]], turn[turn[n[e]]]
        x, y, z, w, u, v = range(len(n), len(n) + 6)
        for c, i in [(g, u), (h, v)]:
            assert a[c] == 3
            n[prev[c]] = i
            a[c] = 6
        n.extend((y, z, w, x, g, h))
        a.extend((4, 4, 4, 4, 6, 6))
        o.extend((u, d, v, e, x, z))
        o[d], o[e] = y, w
    code = canonical(a, n, o)
    align, _ = dart_alignment(list(zip(a, n, o)), code)
    t = CoreTopology(code)
    labels = {t.vid[align[v]]: i for v, i in sites.items()}
    assert set(labels) == set(t.optional)
    return code, t, labels


def rules_in_wheel_labels(code, labels):
    """Recover exact intrinsic face-closure conditions and relabel their bits."""
    rules = opening_constraints(code)
    assert rules['status'] == 'complete'

    def translate(m):
        return sum(1 << labels[v] for j, v in enumerate(rules['site_vertex_darts'])
                   if m >> j & 1)

    pairs = [tuple(sorted((translate(a), translate(b)))) for a, b in rules['separator_pairs']]
    pairs.extend((-1, translate(a)) for a in rules['positive_clauses'])
    return sorted(pairs)


def counts(sites, group, pairs):
    """Count fixed masks by weight over cycles and apply Burnside's lemma."""
    result = [0] * (len(sites) + 1)
    for g in group:
        cycles = []
        seen = set()
        for v in sites:
            if v in seen:
                continue
            cycle = []
            while v not in seen:
                cycle.append(v)
                seen.add(v)
                v = g[v]
            cycles.append(cycle)
        cycles.sort(key=len)
        universe, variables = flags(len(cycles))
        values = {v: variables[i] for i, cycle in enumerate(cycles) for v in cycle}

        def hit(a):
            if a == -1:
                return universe
            m = 0
            for i in sites:
                if a >> i & 1:
                    m |= values[i]
            return m

        allowed = universe
        for a, b in pairs:
            allowed &= ~(hit(a) ^ hit(b))
        for j, m in enumerate(size_sets(tuple(map(len, cycles)))[:len(result)]):
            result[j] += (allowed & m).bit_count()
    assert all(n % len(group) == 0 for n in result)
    return [n // len(group) for n in result]


def mask(matching):
    return sum(1 << i for i in matching)


def generate():
    with (OUT / 'parquet-remaining-cores.csv').open(newline='') as stream:
        reference = {r['core']: r for r in csv.DictReader(stream)
                     if r['construction'] == 'paired_rotundas'}
    rows = []
    seen = set()
    pid = -1
    totals = Counter()
    for kind, word, shift in joins():
        for restored, _, group in restorations(kind, shift):
            pid += 1
            if kind != 'seam':
                # Belt joins only allow the two poles, which are not adjacent.
                assert restored <= {30, 31}
                continue
            if len(restored) < 2:
                continue
            raw, p, eligible, sites = parent_code(word, restored)
            parent = fingerprint(canonical(*zip(*raw)))
            edges = [(i, p.vid[d], p.vid[p.twin[d]]) for i, d in sorted(eligible.items())]
            for matching in matchings(edges):
                weight = mask(matching)
                orbit = [mask(g[i] for i in matching) for g in group]
                if weight != min(orbit):
                    continue
                stabilizer = [g for g, x in zip(group, orbit) if x == weight]
                code, t, labels = child(raw, eligible, sites, matching)
                uid = fingerprint(code)
                assert uid in reference and uid not in seen
                assert reference[uid]['parent'] == parent
                seen.add(uid)
                actual = Counter(tuple(labels[perm[v]] for v in labels)
                                 for perm in vertex_actions(t))
                assert actual == Counter(tuple(g[i] for i in labels.values()) for g in stabilizer)
                pairs = rules_in_wheel_labels(code, labels)
                hist = counts(sorted(labels.values()), stabilizer, pairs)
                assert sum(hist) == int(reference[uid]['types']), (uid, pid, matching, hist)
                totals[len(matching)] += sum(hist)
                rows.append([pid, matching, pairs, hist, uid])
    assert pid + 1 == 779 and seen == set(reference) and len(rows) == 1292
    assert totals == {1: 1318305, 2: 42649, 3: 479}
    print(len(rows), 'cores verified, types by bevel count', dict(totals))
    return sorted(rows, key=lambda r: (r[0], len(r[1]), mask(r[1])))


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Enable verification assertions')
    output = Path(sys.argv[1]) if len(sys.argv) > 1 else OUT / 'dodecahedral-explorer/dist/br-data.js'
    payload = json.dumps(generate(), separators=(',', ':'))
    output.write_text('// Beveled paired rotundas, in the wheel labelling of RotIndex.\n'
                      'const BrData = ' + payload + ';\n')
