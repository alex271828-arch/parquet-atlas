"""Exhaust the residual C12 belts and reconcile their unmarked realizations."""
from collections import Counter

from flint import ctx
from parquet_c12_collar import check as collar_checks
from parquet_c12_mixed_quad import check as mixed_apex_checks
from parquet_c12_quad import check as quadrivalent_checks
from parquet_c12_trivalent import trivalent_checks
from parquet_c16_direct_caps import census as cap_census
from parquet_c20_belts import (closed_rings, dihedral_counts, oriented_stars,
                              representatives, transitions)
from parquet_c20_collar import code
from parquet_face_domains import canonical_face, get_catalogue
from parquet_z_3344_paired_anchors import save
from parquet_z_trivalent import A, FACE, RETIRED
from parquet_z_trivalent_totals import OUT

N = 12
LABELS = (3,4,5,6,8,10,12)


def angular_census():
    catalogue = get_catalogue(RETIRED | {(16,)*16, (20,)*20})
    fans = oriented_stars(N,LABELS)
    compatible = transitions(fans,False,N,catalogue)
    folded = transitions(fans,True,N,catalogue)
    assert all(rows==(fan[::-1],) for fan,rows in folded.items())
    rings = representatives(closed_rings(folded,N))
    after = dihedral_counts(folded,N)
    assert len(rings)==after['up_to_dihedral']
    expected = {(3,3,3),(3,5),(3,6),(3,8),(3,10),(4,4),(4,5)}
    assert {min(ring[0],ring[0][::-1]) for ring in rings}==expected
    return dict(seed=N,ordinary=LABELS,mixed=(FACE,A),oriented_fans=fans,
                edges_before_folds=dihedral_counts(compatible,N),edges_after_folds=after,
                angular_rings=rings)


def verify_caps():
    caps = cap_census(N//2,LABELS)
    names = {'TTT':'triangular roof', 'TTZ':'trapezoidal roof', 'ZZZ':'hexagonal roof'}
    models = []
    layer_types = {row['first_layer']:row['closed'] for row in caps['stages']}
    assert layer_types.keys()=={'TTT','TTZ','TZZ','ZZZ'} and layer_types['TZZ']==[]
    for key,model in sorted(caps['models'].items()):
        faces = model['faces']
        assert code(faces)==key and layer_types[model['first_layer']]==[key]
        inventory = Counter()
        vertices = set()
        for ring,w in faces:
            vertices.update(ring)
            word = tuple(w)
            if word==(word[0],)*word[0] and word[0] in LABELS:
                inventory[f'C{word[0]}']+=1
            else:
                assert canonical_face(word)==canonical_face(FACE)
                inventory['Z']+=1
        edge_count = sum(len(ring) for ring,_ in faces)//2
        assert len(vertices)-edge_count+len(faces)==2 and inventory['C12']==1
        models.append(dict(type=key,cap=names[model['first_layer']],vertices=len(vertices),
                           edges=edge_count,facets=len(faces),inventory=dict(inventory)))
    assert caps['complete'] and len(models)==caps['closed_types']==len(names)
    return caps, sorted(models,key=lambda m:m['vertices'])


def run():
    angular = angular_census()
    ordinary, collar = trivalent_checks(), collar_checks()
    quad, exceptional = quadrivalent_checks(), mixed_apex_checks()
    caps, models = verify_caps()
    assert tuple(ordinary['ordinary'])==tuple(collar['ordinary'])==tuple(caps['ordinary'])==LABELS
    assert quad['nonfamily_types']==exceptional['closed_types']==0
    assert collar['cap_seam_signs']=={k:row['strict_seam_signs'] for k,row in caps['seams'].items()}
    assert all(bool(row['closed'])==collar['cap_panel_words'][row['first_layer']]['permitted']
               for row in caps['stages'])
    classes = {tuple(f) for f in ordinary['exclusions']}
    classes.update((tuple(ordinary['prism_only']),tuple(quad['exterior']),tuple(collar['fan'])))
    assert classes=={min(r[0],r[0][::-1]) for r in angular['angular_rings']}
    records = {'belts':angular, 'trivalent':ordinary, 'collar':collar, 'quadrivalent':quad,
               'mixed-quad':exceptional,'direct-caps':caps}
    for suffix,record in records.items():
        save(OUT/f'parquet-c12-{suffix}.json',record)
    return dict(pass_name='12',follows='16',seed=[12]*12,scope='outside four standard families',
                ordinary=LABELS,mixed=(FACE,A),endpoint_compatible_belts=angular['edges_before_folds']['up_to_dihedral'],
                fold_compatible_belts=angular['edges_after_folds']['up_to_dihedral'],
                nonfamily_belt=collar['fan'],closed_types=len(models),
                angular_census='parquet-c12-belts.json',cap_certificates='parquet-c12-direct-caps.json',
                types=models)


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions to verify the pass certificates.')
    with ctx.workprec(192):
        report=run()
    save(OUT/'parquet-pass-12.json',report)
    print(report['fold_compatible_belts'],'angular belts;',report['closed_types'],'nonfamily types.')
