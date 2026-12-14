"""Count every pass-B type in the fiber of its maximal ordinary-edge core.

The decorated-dodecahedron chapter has no opening sites, and its only B
belts are T22 and Q25. All remaining core identifiers have an observed
expansion with a B outside these two belts. Hence the two core sets are
disjoint, even before unmarked map identifiers are compared.
"""
from collections import Counter
from hashlib import sha256
import json

from parquet_sixty_trivalent_sweep import DATA, atomic_json


def run():
    directory = DATA / 'parquet-pass-b-union'
    digests = {}

    def read(name):
        raw = (directory / (name + '.json')).read_bytes()
        digests[name] = sha256(raw).hexdigest()
        return json.loads(raw)

    dodeca = read('dodecahedral-chapter')
    tri = read('trivalent-q25')
    q9 = read('q9-cores')
    q27 = read('q27-marks')
    small = read('core-example')
    high = read('multi-cores')
    single = read('single')
    dodeca_count = dodeca['distinct_singleton_ordinary_cores']
    assert dodeca_count == dodeca['distinct_types'] == tri['exclusive_T22_Q25_union']

    trivalent = tri['finite_trivalent_core_ids']
    tri_marks = tri['finite_trivalent_ids_by_full_markings']
    assert tri_marks.keys() == trivalent.keys()
    assert not any({'Q25', 'T22'} & set(marks) for marks in tri_marks.values())
    tri_rest = Counter(key for uid, key in trivalent.items()
                       if not {'Q9', 'Q27'} & set(tri_marks[uid]))
    q27_weights = {key: r['types'] for key, r in q27['cores'].items() if r['types']}
    q9_weights = {key: r['Q9_without_Q27'] for key, r in q9['by_core'].items()}
    assert all(weight > 0 for weight in q9_weights.values())
    for key, row in q9['by_core'].items():
        incidence = q27['cores'].get(key, {}).get('incidence', {})
        both = sum(v for marks, v in incidence.items() if 'Q9' in marks.split('+'))
        assert both == row['Q9_and_Q27']
    small_weights = small['outside_trivalent_and_three_large_per_core']
    high_weights = high['owned_types_per_core']
    terms = dict(Q27=q27_weights, Q9_outside_Q27=q9_weights,
                 finite_T_outside_Q27_Q9=tri_rest, remaining_single=small_weights,
                 remaining_higher=high_weights)
    totals = {name: sum(weights.values()) for name, weights in terms.items()}

    areas = dict(Q27=set(q27_weights), Q9=set(q9_weights),
                 other_single=set(small['observed_members_per_core']),
                 finite_trivalent=set(trivalent.values()),
                 higher=set(high['degree_marks_per_core']))
    keys = set.union(*areas.values())
    fibers = {}
    sizes = Counter()
    for key in sorted(keys):
        counts = {name: table[key] for name, table in terms.items() if table.get(key)}
        total = sum(counts.values())
        assert total > 0, key
        fibers[key] = dict(types=total, sources=[name for name, ids in areas.items() if key in ids],
                           disjoint_counts=counts)
        sizes[total] += 1
    assert set.union(*(set(w) for w in terms.values())) == keys
    outside = sum(totals.values())
    assert sum(size * n for size, n in sizes.items()) == outside
    assert dodeca_count + outside == (tri['trivalent_types'] + single['counts']['outside_trivalent']
                                      + totals['remaining_higher'])
    finite_single = areas['Q27'] | areas['Q9'] | areas['other_single']
    low = finite_single | areas['finite_trivalent']
    largest = sorted(fibers.items(), key=lambda pair: (-pair[1]['types'], pair[0]))
    return dict(
        scope='All unmarked pass-B types in maximal ordinary-edge core fibers.',
        singleton_chapter='Every dodecahedral member has only T22/Q25 B marks, no contraction and '
                         'no opening site. Every residual core has a member with another B belt. '
                         'An equality of cores would make this member an opening of a core with no site.',
        dodecahedral_singleton_cores=dodeca_count, residual_cores=len(keys),
        all_cores=dodeca_count + len(keys), residual_types=outside, all_types=dodeca_count + outside,
        all_single_quad_cores=tri['Q25'] + len(finite_single), finite_single_cores=len(finite_single),
        residual_trivalent_or_single_cores=len(low), further_cores_from_higher=len(keys - low),
        disjoint_weight_sums=totals, residual_core_count_by_fiber_size=dict(sorted(sizes.items())),
        largest_residual_fibers=[dict(core=key, types=row['types']) for key, row in largest[:20]],
        top_family_cumulative={n: sum(row['types'] for _, row in largest[:n]) for n in (1, 10, 100, 1000)},
        fibers=fibers, source_sha256=digests)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run with assertions enabled')
    result = run()
    atomic_json(DATA / 'parquet-pass-b-union' / 'ordinary-core-union.json', result)
    print({k: result[k] for k in ('all_types', 'all_cores', 'residual_types', 'residual_cores',
                                  'disjoint_weight_sums', 'top_family_cumulative')})
