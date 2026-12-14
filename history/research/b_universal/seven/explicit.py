"""Extra check. Materialize all openings off the two-mirror arrangement.

Take the set difference *after* the seven-word census. Use the independent
mirror enumeration only to specify which cases to print. No historical
edit, base list, ordinary core union or table of multiplicities is needed.
"""
from collections import Counter
from itertools import combinations
import gzip
import json
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from census import OUT, CoreTopology, load_maps, phase, unsaturate
from from_z import base
from length_test import matrix, feasible
from openings import inputs, allowed
from wheels import fingerprint, contract
from parquet_rim10_search_topology import map_code


def direct(code, cert, totals):
    # First construct the actual opened map. Check its usual, uncorrected
    # edge equations, without projecting or counting permutation orbits.
    t = CoreTopology(code)
    eligible = sorted(allowed(t, cert))
    totals[f'contacts_{len(t.optional)}_eligible_{len(eligible)}'] += 1
    totals[f'eligible_{len(eligible)}'] += 1
    sites = {s[0]: tuple(d for d in s if t.label[d] == 3)
             for s in t.stars if s[0] in eligible}
    assert set(sites) == set(eligible)
    found = set()
    for k in range(len(eligible)+1):
        for chosen in combinations(eligible, k):
            totals['subsets'] += 1
            q = unsaturate(code, [sites[v] for v in chosen])
            u = CoreTopology(q)
            if not any(sorted(u.label[d] for d in f) == [3,6,6,6,6] for f in u.faces):
                totals['no_B'] += 1
                continue
            cols, slots = matrix(u)
            if not feasible(cols, set(range(len(cols)-len(slots))), set(slots.values())):
                totals['length_failure'] += 1
                continue
            assert contract(q) == (code, k)
            totals['admissible'] += 1
            found.add(q)
    # This stronger identity is specific to the complement of the mirrors.
    # Even before Burnside, every eligible subset works and gives its own map.
    assert len(found) == 2**len(eligible)
    return found


def generate(seven, two):
    all_small = load_maps(seven/'contributing-bases.json.gz')
    def has_b_or_h(b):
        t = CoreTopology(b)
        return any(len(f) >= 5 and t.label[f[0]] != 5 for f in t.faces)
    parents = {b for b in all_small if has_b_or_h(b)}
    mirror = load_maps(two/'contributing-bases.json.gz')
    assert mirror < parents
    selected = parents - mirror
    counts = Counter(bases=len(selected))
    answers = {}
    for c, cert in inputs(seven):
        b = base(c)
        assert b in all_small
        if b in selected:
            counts['cores'] += 1
            for q in direct(c, cert, counts):
                assert q not in answers
                answers[q] = (b, c)
    assert {b for b,c in answers.values()} == selected
    counts['distinct'] = len(answers)
    return answers, counts


def export(folder, answers, counts):
    # Compare only after the explicit list has been constructed.
    bix = {b:i for i,b in enumerate(sorted(load_maps(folder/'bases.json.gz')))}
    cix = {c:i for i,c in enumerate(sorted(load_maps(folder/'cores.json.gz')))}
    table = json.loads((OUT/'seven/openings.json').read_bytes())
    for c,n in Counter(c for _,c in answers.values()).items():
        assert table[fingerprint(c)]['types'] == n
    with gzip.open(folder/'types-101.jsonl.gz','wt') as f:
        for i, (q,(b,c)) in enumerate(sorted(answers.items())):
            t = CoreTopology(q)
            v = {s[0]:j for j,s in enumerate(t.stars)}
            faces = [([v[t.vid[d]] for d in face],[t.label[d] for d in face]) for face in t.faces]
            assert map_code(faces,None) == q
            row = dict(index=i, ordinary_base_index=bix[b], core_index=cix[c],
                       sha256=fingerprint(q), faces=faces)
            print(json.dumps(row, separators=(',',':')), file=f)
    (folder/'explicit.json').write_text(json.dumps(counts,indent=2)+'\n')
    print(counts)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run with assertions')
    phase.install()
    export(OUT/'complete', *generate(OUT/'seven', OUT/'mirrors/two'))
