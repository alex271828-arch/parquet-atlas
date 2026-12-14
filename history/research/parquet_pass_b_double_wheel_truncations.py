"""Regenerate the full two-wheel parent families with arbitrary subsets of apex cuts."""
from collections import Counter
from itertools import combinations
import json
import gzip

from parquet_pass_b_vertex_parents import OUT, CoreTopology, atomic_json, candidates, clip, fingerprint, remove_caps
from parquet_sixty_q27_contract_maps import contract


def run():
    families=json.loads((OUT/'vertex-parent-families.json').read_bytes())
    contacts=json.loads((OUT/'contact-atlas.json').read_bytes())['classes']
    programs=families['core_roots']
    wheels,=(row['cores'] for row in contacts if row['component_names']==['pentagonal wheel']*2)
    root_to_wheel={programs[uid]:uid for uid in wheels}
    assert len(root_to_wheel)==26
    rows=[r for r in families['roots'] if r['key'] in root_to_wheel]
    archive=json.load(gzip.open(OUT/'residual-core-codes.json.gz','rt'))
    all_codes=set()
    output={}
    for r in rows:
        code=r['darts']
        t=CoreTopology(code)
        tips=[s[0] for s in t.stars if all(t.label[d]==3 for d in s)]
        assert all(len(s)==5 for s in t.stars if s[0] in tips)
        expected={c for c,p in programs.items() if p==r['key']}
        generated={}
        for k in range(len(tips)+1):
            for choice in combinations(tips,k):
                unc=clip(code,dict(tips=choice,contacts=[]))
                c,n=contract(unc)
                uid=fingerprint(c)
                generated.setdefault(uid,choice)
        assert set(generated)==expected
        # A shorter one-operation description works on the completed two-wheel itself.
        wheel=root_to_wheel[r['key']]
        model=CoreTopology(archive[wheel])
        faces=candidates(model,{5})
        by_removal={}
        for n in range(len(faces)+1):
            for choice in combinations(faces,n):
                child,_=remove_caps(model,choice) if choice else (tuple(map(tuple,archive[wheel])),None)
                by_removal.setdefault(fingerprint(child),choice)
        assert set(by_removal)==expected
        assert len(generated[wheel])==len(tips)==len(faces)
        assert r['key'] in expected
        assert all_codes.isdisjoint(generated)
        all_codes.update(generated)
        output[r['key']]=dict(wheel_core=root_to_wheel[r['key']],tips=tips,number=len(generated),
                               choices={c:list(s) for c,s in generated.items()},wheel_face_choices=by_removal)
    return dict(roots=len(rows),unmarked_cores=len(all_codes),pp_types=sum(r['pp_types'] for r in rows),
                families=output)


if __name__=='__main__':
    r=run()
    atomic_json(OUT/'double-wheel-vertex-families.json',r)
    print(r['roots'],r['unmarked_cores'],r['pp_types'])
