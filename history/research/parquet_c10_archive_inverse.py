"""Geometrically realize every pass-10 inverse TT candidate beyond the previous Z catalogue."""
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from flint import ctx
from parquet_c10_archive import OUT,read,save,host,code,shell_faces
from parquet_z_3344_dodecahedra import geometry
from parquet_c10_witnesses import physical_belts
from parquet_z_skew_recipes import bits

def verify(job):
    key,child,source=job
    if source[0]=='ordinary dodecahedral':
        b,mask=source[1:]
        block=host()[0]['blocks'][b]
        recipe={k:block[k] for k in ('whole_cupolas','cut_cupolas','collapsed')}
        recipe['bevel_mask']=mask
    else:
        assert source[0]=='shell'
        recipe=source[1]
    assert not recipe.get('modified_centers')
    h=host()[0]
    mandatory=set()
    for f in recipe['collapsed']:
        ring=h['host_faces'][f]
        for a,b in zip(ring,ring[1:]+ring[:1]):
            mandatory.add(h['host_edges'].index(sorted((a,b))))
    for j in sorted(set(bits(recipe['bevel_mask']))-mandatory):
        smaller={**recipe,'bevel_mask':recipe['bevel_mask']^(1<<j)}
        try: fs=shell_faces(smaller)
        except (AssertionError,ValueError): continue
        if code(fs)!=key: continue
        with ctx.workprec(192):
            assert geometry(smaller,smaller['bevel_mask'],[],[])==key
        return key,dict(recipe=smaller,deleted_edge=j,belts=Counter(b for _,b in physical_belts(fs)),faces=fs)
    raise AssertionError(key)

if __name__=='__main__':
    d=read('parquet-c10-archive.json.gz')
    jobs=[(k,v,d['models'][v['parent']]['source']) for k,v in d['new_inverse_candidates'].items()]
    with ProcessPoolExecutor(max_workers=3) as pool:
        models=dict(pool.map(verify,jobs))
    assert models.keys()==d['new_inverse_candidates'].keys()
    save(OUT/'parquet-c10-archive-inverse.json.gz',models)
    print(len(models),'verified')
