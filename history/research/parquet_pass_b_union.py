"""Reconcile the completed pass-B census by B markings and by the fibers of ordinary contraction."""
from collections import Counter
from hashlib import sha256
from itertools import product
import json

from parquet_sixty_trivalent_sweep import DATA, atomic_json

OUT = DATA / 'parquet-pass-b-union'


def run():
    files = {}

    def read(path):
        raw = path.read_bytes()
        files[str(path.relative_to(DATA))] = sha256(raw).hexdigest()
        return json.loads(raw)

    def ledger(name):
        return read(OUT / (name + '.json'))

    index = read(DATA / 'parquet-pass-b-degree-index.json')
    assert index['complete']
    for name, digest in index['source_sha256'].items():
        assert sha256((DATA / name).read_bytes()).hexdigest() == digest, name

    tri = ledger('trivalent-q25')
    single = ledger('single')
    multi = ledger('multi')
    dodeca = ledger('dodecahedral-chapter')
    cores = ledger('ordinary-core-union')
    q9 = ledger('q9-cores')
    q27 = ledger('q27-marks')
    atlas = ledger('contact-atlas')
    for report in (single, cores, atlas):
        for name, digest in report['source_sha256'].items():
            full = OUT / (name if '.' in name else name + '.json')
            assert sha256(full.read_bytes()).hexdigest() == digest, full

    first = {'33333': tri['trivalent_types'], '43333': single['counts']['outside_trivalent']}
    raw = {w: row['distinct_types_with_this_mark'] for w, row in index['patterns'].items()}
    raw['43333'] = single['counts']['types']
    for pattern, row in multi['by_pattern'].items():
        first[pattern] = row['owned']
        assert raw[pattern] == row['all_types']
    pent = index['pentavalent_only_B_marks']
    first.update(pent['increments'])
    assert sum(pent['increments'].values()) == pent['distinct_unmarked_types']
    words = {a + min(t, t[::-1]) for a in '345' for p in product('34', repeat=4) for t in [''.join(p)]}
    assert words == raw.keys()
    assert all(type(raw[w]) is int and 0 <= first.get(w, 0) <= raw[w] for w in words)
    assert not {w for w in words if w not in first and raw[w]}
    bands = Counter()
    by_mark = {}
    for w in sorted(words):
        band = 'every_B_pentavalent' if w[0] == '5' else str(w.count('4'))
        bands[band] += first.get(w, 0)
        by_mark[w] = dict(containing_mark=raw[w], first_owner=first.get(w, 0),
                          source_certificates=index['patterns'][w]['certificates'])
    by_mark['43333']['source_certificates'] = [*by_mark['43333']['source_certificates'],
                                              'parquet-pass-b-union/single.json']
    assert all(bands[str(k)] == multi['by_least_quadrivalent_count'][str(k)] for k in range(2, 6))
    family = dict(dodecahedral=dodeca['distinct_types'], **cores['disjoint_weight_sums'])
    all_types = sum(bands.values())
    assert all_types == sum(family.values()) == cores['all_types']
    h = {int(size): count for size, count in cores['residual_core_count_by_fiber_size'].items()}
    assert sum(h.values()) == cores['residual_cores'] == atlas['core_count']
    assert sum(s * v for s, v in h.items()) == cores['residual_types'] == atlas['pass_types']
    assert sum(v['types'] for v in cores['fibers'].values()) == cores['residual_types']
    assert q9['positive_types'] - q9['outside_q27_types'] == q27['summary']['with_q9']
    assert cores['all_cores'] == cores['residual_cores'] + cores['dodecahedral_singleton_cores']
    assert cores['largest_residual_fibers'][0]['types'] == max(h)
    return dict(scope='Residual pass B, containing (3,6,6,6,6), after the sixteen prior nonconstant '
                      'words have been retired. Count unmarked convex angle-labelled facet maps up to reflection.',
                complete=True, distinct_types=all_types, degree_patterns=len(words),
                positive_patterns=sum(bool(n) for n in raw.values()), zero_patterns=sum(not n for n in raw.values()),
                ownership_order=['33333','43333',*multi['owner_order'],*sorted(pent['increments'])],
                ownership_convention='Use the first available nonempty marking in the order given. '
                                     'All other nonpentavalent patterns are empty.',
                by_degree_pattern=by_mark, by_least_quadrivalent_count_or_all_pentavalent=dict(bands),
                by_disjoint_construction_source=family, ordinary_cores=cores['all_cores'],
                ordinary_singleton_fibers=cores['dodecahedral_singleton_cores'] + h[1],
                cores_outside_dodecahedral=cores['residual_cores'], types_outside_dodecahedral=cores['residual_types'],
                top_family_cumulative=cores['top_family_cumulative'],
                contact_classes_outside_dodecahedral=atlas['graph_classes'],
                contact_classes_embedding_in_icosahedron=atlas['icosahedral_classes'],
                q9_q27_intersection=q27['summary']['with_q9'], t22_q25_intersection=tri['Q25_T22_intersection'],
                files_sha256=files)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Enable certificate assertions')
    result = run()
    atomic_json(OUT / 'classification.json', result)
    print({k: result[k] for k in ('distinct_types', 'degree_patterns', 'ordinary_cores',
                                  'ordinary_singleton_fibers', 'contact_classes_outside_dodecahedral')})
