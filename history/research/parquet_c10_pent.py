"""Verify the decagonal (4,5) belt and the two pentagonal-cap control censuses."""
from collections import Counter
from functools import partial

from flint import ctx

from parquet_c16_direct_caps import WORDS, pivot
from parquet_c20_collar import code
from parquet_c20_direct_caps import bracelets
from parquet_gj_angle_checks import fold_cosine
from parquet_layer_links import fold_id
from parquet_rim10_realization import certify_realization
from parquet_rim10_search_topology import encode
from parquet_sixty_33443_rim_screen import first_disk
from parquet_sixty_43343_interval import IntervalSurface
from parquet_sixty_q27_three_triangle_regular_cores import references
from parquet_sixty_single_quad_completion import _frames
from parquet_z_3344_paired_anchors import save
from parquet_z_skew_closures import traverse
from parquet_z_trivalent_totals import OUT, read

BASE = (10,) * 10
ALLOWED = {w for w in WORDS if max(w) <= 10}


def uniform_disk(a, b, edge_words):
    states = ((b, a), (a, b)) * 5
    folds = tuple(fold_id(fold_cosine(10, y, x)) for x, y in states)
    frames = _frames(states, folds, BASE)
    return encode(first_disk(dict(edge_words=edge_words, corner_words=((),)*10), frames, BASE))


def cap_censuses():
    # The direct pass 20 computation starts with a true C10, before replacing
    # it by the C20 skirt. Its closed base-bearing maps include all our caps.
    data = read('parquet-c20-direct-caps.json')
    assert data['complete']
    control = {}
    for k in (4, 5):
        seen, layers = {}, set()
        for row in data['rows']:
            if row['pair'] != [3, k]:
                continue
            assert all(row[h].get('free', 0) == 0 for h in ('forward', 'backward'))
            layers.add(row['first_layer'])
            for certificate in row['realized'].values():
                faces = [(ring, tuple(w)) for ring, w in certificate['faces']]
                if all(w in ALLOWED for _, w in faces):
                    seen[code(faces)] = faces
        assert len(layers) == len(bracelets())
        control[str(k)] = sorted(seen)
    assert (len(control['4']), len(control['5'])) == (2, 25)
    return control


def rectangle_pentagon():
    panels = ((4,)*4, (5,)*5) * 5
    assert all({w for w in ALLOWED if w[:2] == (p[0],)*2} == {p} for p in panels)
    start = uniform_disk(4, 5, panels)
    rule = partial(pivot, words=ALLOWED)
    tails, forward = traverse(start, False, IntervalSurface, pivot_rule=rule)
    replay, backward = traverse(start, True, IntervalSurface, pivot_rule=rule)
    assert tails.keys() == replay.keys()
    models = {}
    for key, facets in sorted(tails.items()):
        metric = certify_realization(facets)
        assert metric['status'] == 'realized'
        faces = [(f.ring, f.word) for f in facets]
        assert all(w in ALLOWED for _,w in faces)
        models[code(faces)] = dict(faces=faces, vertices=metric['vertices'])
    assert len(models) == len(tails) == 40
    regular = {code([(r, (len(r),)*len(r)) for r in fs]): name
               for name, _, fs, _ in references()}
    names = sorted(regular[k] for k in models if k in regular)
    assert names == [f'J{i}' for i in range(76,84)]
    mixed = Counter(any(len(set(w)) > 1 for _,w in record['faces'])
                    for record in models.values())
    assert len(names) == mixed[False]
    return dict(visited_forward=forward, visited_backward=backward, types=len(models),
                all_equiangular_controls=names, with_mixed_faces=mixed[True], models=models)


def census():
    caps = cap_censuses()
    families = rectangle_pentagon()
    keys = [set(caps[str(k)]) for k in (4,5)] + [set(families['models'])]
    return dict(seed=BASE, scope='Residual decagonal (3,4), (3,5), (4,5) belts.',
                cap_source='parquet-c20-direct-caps.json, faces before collar replacement',
                cap_types=caps, rectangle_pentagon=families,
                distinct_in_union=len(set.union(*keys)))


if __name__ == '__main__':
    with ctx.workprec(192):
        result = census()
    save(OUT/'parquet-c10-pent.json', result)
    p = result['rectangle_pentagon']
    print('4,5 belt:', p['types'], 'closed types, including', p['with_mixed_faces'],
          'with mixed faces. Three belts together:', result['distinct_in_union'])
