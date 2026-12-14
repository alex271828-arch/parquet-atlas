"""Reproduce pass 16 from the angular census, continuation tests, and cap search."""
from collections import Counter
from flint import ctx
from parquet_c16_belts import census as angular_census
from parquet_c16_direct_caps import census as cap_census
from parquet_c16_quad import check as quadrivalent_check
from parquet_c16_trivalent import trivalent_checks
from parquet_c20_collar import code
from parquet_z_3344_paired_anchors import save
from parquet_z_trivalent_totals import OUT


def catalogue():
    angular = angular_census()
    tri, quad = trivalent_checks(), quadrivalent_check()
    caps = cap_census()
    assert list(angular['ordinary']) == list(tri['ordinary']) == list(caps['ordinary'])
    assert quad['nonfamily_types'] == 0 and caps['complete']
    models = []
    for key, model in sorted(caps['models'].items()):
        faces = model['faces']
        assert code(faces) == key
        words = [tuple(w) for _,w in faces]
        inventory = Counter(f'C{w[0]}' if len(set(w))==1 else 'Z' for w in words)
        for w in words:
            assert w == (w[0],)*w[0] and w[0] in caps['ordinary'] or (
                len(w)==4 and any(w[i:]+w[:i]==(3,3,6,6) for i in range(4)))
        assert inventory['C16'] == 1
        vertex_count = len({v for ring,_ in faces for v in ring})
        edge_count = sum(map(len,words))//2
        assert vertex_count-edge_count+len(words) == 2
        names = {'TTTT':'square cupola', 'ZZZZ':'horizontally cut square cupola'}
        models.append(dict(type=key,cap=names[model['first_layer']],vertices=vertex_count,
                           edges=edge_count,facets=len(faces),inventory=dict(inventory)))
    assert caps['closed_types']==len(models)==2
    for suffix,record in (('belts',angular),('direct-caps',caps),('trivalent',tri),('quadrivalent',quad)):
        save(OUT/f'parquet-c16-{suffix}.json',record)
    return dict(pass_name='16',follows='20',seed=[16]*16,scope='outside four standard families',
                ordinary=angular['ordinary'],mixed=angular['mixed'],
                endpoint_compatible_belts=angular['edges_before_folds']['up_to_dihedral'],
                fold_compatible_belts=angular['edges_after_folds']['up_to_dihedral'],
                nonfamily_belt=tri['trivalent_nonfamily_ring'],closed_types=len(models),
                angular_census='parquet-c16-belts.json',cap_certificates='parquet-c16-direct-caps.json',
                types=models)


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Enable the exact comparison and certificate checks.')
    with ctx.workprec(192):
        record=catalogue()
    save(OUT/'parquet-pass-16.json',record)
    print(record['fold_compatible_belts'], 'angular belts;', record['closed_types'], 'nonfamily types.')
