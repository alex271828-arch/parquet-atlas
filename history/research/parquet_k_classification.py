"""Cross-check every K marking on every exact unmarked witness against the census."""
import json
from collections import Counter

from flint import ctx

from parquet_face_domains import canonical_face, relabel
from parquet_k_anchored import GEOMETRIC, OUTPUT
from parquet_k_prism_checks import prism_checks
from parquet_k_rim import K
from parquet_pentagon_witnesses import marked_layer


def read(name):
    return json.loads((OUTPUT/name).read_text())


def markings(faces, seed=K):
    """Read every orientation of each facet of the requested type."""
    for i,(vs,word) in enumerate(faces):
        if canonical_face(word)!=canonical_face(seed):
            continue
        ways=set()
        for d in (-1,1):
            for j in range(len(seed)):
                if relabel(word,j,d)!=seed:
                    continue
                root=relabel(vs,j,d)
                labels={v:k for k,v in enumerate(root)}
                def number(v):
                    if v not in labels:
                        labels[v]=len(labels)
                    return labels[v]
                normalized=[(list(range(len(seed))),seed)]
                normalized.extend(([number(v) for v in ring],w) for n,(ring,w) in enumerate(faces) if n!=i)
                ways.add(marked_layer(normalized,seed))
        yield ways


def summary():
    census=read('parquet-k-belts.json')
    anchored=[r for r in census['belts'] if r['category']=='anchored']
    choices={}
    for row in anchored:
        belt=tuple(map(tuple,row['corner_states']))
        for assignment in row['survivors']:
            layer=tuple(tuple(map(tuple,assignment[key])) for key in ('edge_words','corner_words'))
            choices[belt,layer]=row['index_in_category']
    counts=Counter()
    overlaps=Counter()
    witnesses=read('parquet-k-closed-witnesses.json')
    for w in witnesses:
        faces=[(f['vertices'],tuple(f['angles'])) for f in w['facets']]
        types=[]
        for ways in markings(faces):
            matched={choices[a] for a in ways if a in choices}
            assert len(matched)==1,(w['unmarked_map_sha256'],ways)
            types.extend(matched)
        assert len(types)==w['K_faces']
        markings_seen=tuple(sorted(set(types)))
        counts.update(markings_seen)
        if len(markings_seen)>1:
            overlaps[markings_seen]+=1
    assert overlaps=={(9,47):4}
    assert set(counts)==GEOMETRIC
    assert dict(counts)=={8:1,9:5,10:4,46:4,47:11,48:12}
    assert len({w['unmarked_map_sha256'] for w in witnesses})==33
    return {'seed':K,'excluded_nonconstant_words':census['excluded_face_words'],
            'angular_belts':census['compatible_angular_belts'],
            'assignments_over_51_anchored_belts':{
                 k:sum(r[k]['up_to_symmetry'] for r in anchored)
                 for k in ('raw_after_exclusions','after_outer_links','after_positive_lengths')},
            'unmarked_types_by_marked_belt':dict(sorted(counts.items())),
            'shared_between_belts':[{'belts':pair,'types':n} for pair,n in overlaps.items()],
            'unmarked_types_by_number_of_K_faces':dict(Counter(w['K_faces'] for w in witnesses)),
            'total_unmarked_types':len(witnesses),'prismatic_rim_checks':prism_checks()}


if __name__=='__main__':
    with ctx.workprec(192):
        print(json.dumps(summary(),indent=2))
