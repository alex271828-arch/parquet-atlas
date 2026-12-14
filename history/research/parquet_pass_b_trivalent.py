"""Unmarked union of the trivalent B belts, Q25 and their Q9 intersection.

On a decorated dodecahedron an old vertex face has 3+k-d sides: each
of its k incident bevels clips a tip and each of its d adjacent collapsed
panels removes one chord. Five sides forces (k,d)=(2,0) or (3,1), so the
only B markings are T22 and Q25, respectively. Cupola seats allow at
most one incident bevel. Panels, bevels, crowns and cupola walls have
other words. Diminution removes the old vertex triangles of the deep
center; its added walls and crowns have other words too. The program
also reads every B on all 735 exceptional Q25 witnesses directly.
"""
from collections import Counter, defaultdict
from hashlib import sha256
import json
from pathlib import Path

from parquet_rim10_search_topology import map_code
from parquet_sixty_43443_controls import physical_b_layers
from parquet_sixty_q27_contract_maps import contract
from parquet_sixty_trivalent_sweep import DATA, atomic_json, encode_code, fingerprint


def run():
    inputs = {}
    def hashed(path):
        raw = path.read_bytes()
        inputs[str(path.relative_to(DATA)) if path.is_relative_to(DATA) else str(path)] = sha256(raw).hexdigest()
        return json.loads(raw)

    def read(name):
        return hashed(DATA/name)

    census = read('parquet-pass-b-roadmap-evidence/trivalent.json')
    for name,r in census['evidence'].items():
        path=Path(r['path'])
        if not path.is_absolute():
            path=DATA.parent/path
        assert sha256(path.read_bytes()).hexdigest()==r['sha256'],name
    assert census['all_trivalent_seed_belts_exhausted']
    tri=read('parquet-sixty-pentagon-trivalent.json')
    quad=read('parquet-sixty-single-quad/summary.json')
    names={tuple(map(tuple,s['corner_states'])):f'T{i}' for i,s in enumerate(tri['belts'],1)}
    for i,s in enumerate(quad['patterns']['acute']['belts'],1):
        b=tuple(map(tuple,s['corner_states']))
        assert b not in names
        names[b]=f'Q{i}'
    def markings(faces):
        return {names.get(m.belt,'degree-'+''.join(map(str,m.degrees))) for m in physical_b_layers(faces)}

    sweep=DATA/'parquet-sixty-trivalent-sweep'
    types={}
    core_ids={}
    core_codes={}
    def add(uid,facets,expected=None):
        if uid in types:return
        code=map_code([(f['vertices'],f['angles']) for f in facets],None)
        assert uid==fingerprint(code) and (expected is None or expected==code)
        s=markings(facets)
        assert any(n[0]=='T' for n in s)
        types[uid]=s
        core,splits=contract(code)
        core_ids[uid]=fingerprint(core)
        assert core_codes.setdefault(core_ids[uid],core)==core
    for p in sorted([*sweep.glob('layers/*/*.json'),*sweep.glob('controls/layers/*/*.json'),
                      sweep/'coplanar.json',sweep/'trivalent-caps.json']):
        d=hashed(p)
        for r in d['closures'] if 'closures' in d else d['result']['maps']:
            if r['metric_status']=='realized':
                code=encode_code(r['unmarked_code'])
                assert fingerprint(code)==r['unmarked_map_sha256']
                add(r['unmarked_map_sha256'],r['facets'],code)
    assert len(types)==4073
    assert sha256('\n'.join(sorted(types)).encode()).hexdigest()==census['small_sweep']['unmarked_map_id_set_sha256']
    penta=read('parquet-sixty-six-belts.json')['closures_by_panel_size'][0]['witness']
    add(penta['unmarked_map_sha256'],penta['faces'])
    for name,key in [('trivalent','metric_witness'),('quadrivalent','independent_metric_witness')]:
        for uid,r in read(f'parquet-rim8-{name}-closures.json')['models'].items():
            add(uid,r[key]['facets'])
    assert len(types)==4320 and not any({'T22','Q25'}&s for s in types.values())
    small_marks=Counter(n for s in types.values() for n in s)
    small_q9=sorted(u for u,s in types.items() if 'Q9' in s)
    small_signature=Counter(','.join(sorted(s)) for s in types.values())
    q25=DATA/'parquet-sixty-single-quad'
    old=hashed(q25/'belt25-family.json')
    final=hashed(q25/'q25-classification.json')
    exc=hashed(q25/'q25-exceptional-census/counts.json')
    exceptions=set(final['new_type_hashes'])
    assert len(exceptions)==48
    ex_marks={}
    for uid,row in exc['types'].items():
        filename=next(iter(row['witnesses'].values()))
        d=hashed(q25/'q25-exceptional-census'/filename)
        faces=d['faces']
        assert fingerprint(map_code([(f['vertices'],f['angles']) for f in faces],None))==uid
        ms=markings(faces)
        assert 'Q25' in ms
        if uid not in exceptions:
            assert ms<={'T22','Q25'}
        else:
            ex_marks[uid]=sorted(ms)
    assert set(ex_marks)==exceptions
    nt22=census['disjoint_summands']['T22_n10']
    t22_exceptions=sum('T22' in ms for ms in ex_marks.values())
    q9_exceptions={u for u,ms in ex_marks.items() if 'Q9' in ms}
    assert not set(types)&exceptions
    ntri=nt22+len(types)
    overlap=old['also_trivalent_n10']+t22_exceptions
    assert ntri==census['exact_distinct_closed_types']
    q25_total=final['distinct_closed_PP_types']
    nt22q25=nt22+q25_total-overlap
    common_small_q25=set(types)&exceptions
    assert not common_small_q25
    from parquet_pass_b_single_q9_cores import write_codes
    write_codes(DATA/'parquet-pass-b-union'/'trivalent-finite-core-codes.json.gz',core_codes)
    return dict(scope='Finite trivalent witnesses read intrinsically; T22 and Q25 counted by decorated-dodecahedral orbits and their 48 exceptional neighbors.',
                trivalent_types=ntri,finite_trivalent_outside_T22=len(types),T22=nt22,
                Q25=q25_total,Q25_T22_intersection=overlap,Q25_nonT22_trivalent=0,
                Q25_beyond_trivalent=q25_total-overlap,Q9_Q25=len(q9_exceptions),
                Q9_trivalent=len(small_q9),finite_trivalent_Q9_ids=small_q9,
                exclusive_T22_Q25_union=nt22q25,
                exceptional_Q25_mark_histogram=dict(Counter(','.join(ms) for ms in ex_marks.values())),
                number_by_mark_on_finite_trivalent=dict(small_marks),
                finite_trivalent_mark_combinations=dict(sorted(small_signature.items())),
                finite_trivalent_ids_by_full_markings={uid:sorted(ms) for uid,ms in sorted(types.items())},
                finite_trivalent_core_ids=dict(sorted(core_ids.items())),
                distinct_finite_trivalent_cores=len(set(core_ids.values())),
                exact_unmarked_union_of_trivalent_and_Q25=ntri+q25_total-overlap,
                source_sha256=inputs)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable certificate assertions')
    r=run()
    atomic_json(DATA/'parquet-pass-b-union'/'trivalent-q25.json',r)
    print({k:v for k,v in r.items() if isinstance(v,int)})
    print(r['exceptional_Q25_mark_histogram'])
