"""The 14 rigid five-link belts with a trivalent anchor have no closed type."""
from parquet_c5_anchored import OUT,ROOT,load,save
from parquet_c5_witnesses import canonical
from parquet_trivalent_survey import move_pattern
from parquet_c5_anchored_five import BELTS

def run():
    groups=load(BELTS)['groups'];rings=groups['strict_fixed']
    rows=load(OUT/'parquet-c5-anchored-five-screen.json.gz')
    ids=[r['id'] for r in rows if r['layers']]
    assert len(rings)==14 and ids==[9,14]
    checked=load(ROOT/'five-9.1.0.json.gz')
    assert not checked['free'] and not checked['models'] and not checked['stats']['pending']
    (e,cc),=rows[-1]['layers']
    assert e[3]==[5]*5 and list(map(tuple,(rings[13][3],rings[13][4])))==[(6,5),(5,6)]
    assert e[2]==[3,6,6,3] and e[4]==[6,3,3,6]
    # Re-root on the pentagon opposite the seed edge. The two known seed
    # vertices have valence three. On either side the Z sector adjacent to
    # the first outer pentagon vertex is obtuse (the other end of that leg).
    def allows(r):
        for k in range(5):
            for d in (-1,1):
                v=move_pattern(r,k,d)
                if v[:2]==((6,5),(5,6)) and v[2][0]==e[2][2] and v[-1][-1]==e[4][-1]:return True
        return False
    possible=[r for rs in groups.values() for r in rs if allows(tuple(map(tuple,r)))]
    assert not possible
    max4=[q for q in load(OUT/'parquet-c5-anchored-belts.json')['belts'] if allows(tuple(map(tuple,q)))]
    assert not max4
    inventory=load(OUT/'parquet-pass-5.json')
    wanted={canonical(tuple(map(tuple,r))) for r in rings}
    actual={canonical(tuple(map(tuple,v['fans']))):v['witnesses'] for v in inventory['belts'].values()}
    assert all(actual[r]==0 for r in wanted)
    save(OUT/'parquet-c5-anchored-five-closures.json.gz',dict(
        angular=14,whole_rim_survivors=ids,ring9=checked['stats'],ring14_compatible_pentavalent=[],
        ring14_compatible_max4=max4,closing=[],models={}))
    print('max4 reroot candidates:',len(max4))
if __name__=='__main__':run()
