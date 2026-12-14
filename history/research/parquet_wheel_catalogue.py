"""Enumerate and audit the pentagonal wheel and extended wheel.

Run with Python 3.10 in CRP. Optional sites are the increasing minimum dart
indices of the ordinary 3,5,3,5 stars. Bit i opens site i. Quotient by
automorphisms of the full core, including orientation reversal. Every
realized type must pass the intrinsic length conditions. Their surviving
orbits attain the full census size on every core separately.
"""
import argparse
from collections import Counter
import csv
import gzip
import json
from pathlib import Path

from parquet_pass_b_q9_marks import menus, read_marks
from parquet_pass_b_saturated_parents import CoreTopology, remove_caps, unsaturate
from parquet_rim10_search_topology import map_code
from parquet_sixty_43334_194_intrinsic import opening_constraints
from parquet_sixty_43443_remaining_families import move, symmetries
from parquet_sixty_q27_contract_maps import contract
from parquet_sixty_q27_two_core_audit import expand
from parquet_sixty_trivalent_sweep import DATA, fingerprint


def load_cores():
    src = DATA / 'parquet-atlas-remainder'
    with (src / 'ordinary-cores.csv').open() as f:
        rows = [r for r in csv.DictReader(f) if r['group']=='Wheel']
    with gzip.open(src / 'templates-and-inverses.json.gz', 'rt') as f:
        archive = json.load(f)
    assert len(rows) == len({r['core'] for r in rows}) == 532
    assert len({r['template'] for r in rows}) == 65
    assert Counter(r['shape'] for r in rows) == {'1':510, '2':22}
    for row in rows:
        uid = row['core']
        tid, ops = archive['from_template_to_core'][uid]
        assert tid == row['template']
        code = tuple(map(tuple, archive['templates'][tid]))
        assert fingerprint(code) == tid
        for op in ops:
            code = unsaturate(code, op['open_pairs'])
            if op['remove_cap_faces']:
                code, _ = remove_caps(CoreTopology(code), op['remove_cap_faces'])
        assert fingerprint(code) == uid
        yield row, code


def entry(code):
    t = CoreTopology(code)
    sites = sorted(t.optional)
    group = symmetries(t, sites)
    conditions = opening_constraints(code)
    assert conditions['status'] == 'complete'
    assert tuple(sites) == conditions['site_vertex_darts']
    positive = conditions['positive_clauses']
    pairs = conditions['separator_pairs']

    def permitted(m):
        return (all(m & p for p in positive) and
                all(bool(m & a) == bool(m & b) for a,b in pairs))

    masks = set()
    for m in range(1 << len(sites)):
        orbit = {move(m,p) for p in group}
        assert m in orbit
        if m == min(orbit):
            assert all(permitted(u)==permitted(m) for u in orbit)
            if permitted(m):
                masks.add(m)
    return dict(sites=sites, group=group, masks=sorted(masks, key=lambda m:(m.bit_count(),m)),
                positive=positive, pairs=pairs)


def catalogue():
    result = {}
    totals = Counter()
    for row, code in load_cores():
        rec = entry(code)
        n = len(rec['masks'])
        assert len(rec['sites']) == int(row['original_contacts'])
        assert n == int(row['types']), (row['core'], n, row['types'])
        result[row['core']] = rec
        totals[row['shape']] += n
    assert totals == {'1':30827, '2':3497}
    return result


def audit(table):
    """Compare the expanded maps with the independent pass records."""
    def get(name):
        return json.loads((DATA / 'parquet-pass-b-union' / (name+'.json')).read_bytes())

    fibers = get('ordinary-core-union')['fibers']
    trivalent = get('trivalent-q25')['finite_trivalent_core_ids']
    single = {r['id'] for r in get('single-finite')['rows_outside_large']}
    q27 = get('q27-marks')['cores']
    with gzip.open(DATA / 'parquet-construction-roots.json.gz', 'rt') as f:
        later = {k:v for k,v in json.load(f)['types'].items() if v['core'] in table}

    ids, totals, records = set(), Counter(), {}
    tmark = 1 << menus()[1]['33333']
    for row, code in load_cores():
        uid = row['core']
        rec = table[uid]
        t = CoreTopology(code)
        owners, sectors, incidence = Counter(), Counter(), Counter()
        details = []
        for m in rec['masks']:
            opened = {v for i,v in enumerate(rec['sites']) if m & (1 << i)}
            full = map_code(expand(t, opened), None)
            assert contract(full) == (code, m.bit_count())
            k = fingerprint(full)
            assert k not in ids
            ids.add(k)
            q, d, n = read_marks(full)
            if n:
                assert k not in later and not q & (1 << 24)
                sector = 'B'
                tri, b9, b27 = bool(d & tmark), bool(q & (1 << 8)), bool(q & (1 << 26))
                other = bool(q & ~((1 << 8)|(1 << 26)))
                assert tri == (trivalent.get(k) == uid)
                assert (k in single) == (other and not b9 and not b27)
                if b27:
                    owner = 'Q27'
                    incidence['Q27'+('+T' if tri else '')+('+Q9' if b9 else '')+
                              ('+small' if other else '')] += 1
                elif b9:
                    owner = 'Q9_outside_Q27'
                elif tri:
                    owner = 'finite_T_outside_Q27_Q9'
                elif other:
                    owner = 'remaining_single'
                else:
                    owner = 'remaining_higher'
                owners[owner] += 1
            else:
                r = later.pop(k)
                assert r['core'] == uid and r['opened_sites'] == m.bit_count()
                sector = r['sector']
            sectors[sector] += 1
            details.append([m, k, sector])
        records[uid] = details
        assert owners == fibers.get(uid, {}).get('disjoint_counts', {}), (uid, owners)
        assert incidence == q27.get(uid, {}).get('incidence', {})
        assert sum(sectors.values()) == int(row['types'])
        assert all(sectors[p] == int(row[p]) for p in list(row)[list(row).index('B'):])
        totals.update(sectors)
    assert not later and len(ids)==34324
    print('Distinct expanded maps', len(ids), 'by first pass', dict(totals))
    return records


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--out', type=Path, default=DATA.parent/'tmp/wcat.json')
    cli.add_argument('--audit', type=Path, help='Also verify the expanded maps and write their IDs in a gzip JSON file.')
    args = cli.parse_args()
    result = catalogue()
    args.out.write_text(json.dumps(result,separators=(',',':'))+'\n')
    print('Cores', len(result), 'types', sum(len(r['masks']) for r in result.values()), flush=True)
    if args.audit:
        records = audit(result)
        args.audit.write_bytes(gzip.compress(json.dumps(records, separators=(',',':')).encode(), mtime=0))


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Enable Python assertions')
    main()
