"""Recover ordinary, modified-center dodecahedral pass-10 recipes."""
from collections import Counter
from itertools import combinations, product
from concurrent.futures import ProcessPoolExecutor
from flint import ctx
from parquet_c10_archive import OUT,read,save,host,code,nonfamily,physical_belts,shell_faces
from parquet_z_3344_dodecahedra import geometry
from parquet_z_skew_recipes import census
from parquet_pass_b_tri_dodecahedral import replace_center
from parquet_rim10_known_maps import rebuilt_core
from parquet_z_skew_recipes import bits
from parquet_z_trivalent_totals import add_seats

def check(entry):
    key,record=entry
    v=record['recipe']
    with ctx.workprec(192):
        assert geometry(v,v['bevel_mask'],v.get('modified_centers',[]),v.get('phases',[]))==key
    return key

def collect(archive):
    normal={k:dict(source=r['source'],belts=r['belts']) for k,r in archive['models'].items() if r['source'][0]=='ordinary dodecahedral'}
    assert len(normal)==48262
    old,around,_,pairs=host()
    new=census(10,trivalent_mark=False)
    assert all(list(map(tuple,old[k]))==list(map(tuple,new[k])) for k in ('host_edges','host_faces'))
    assert new['recipes']==227
    enhanced={}
    modifications={}
    def add(dst,fs,recipe):
        if not nonfamily(fs): return
        k=code(fs)
        dst.setdefault(k,dict(recipe=recipe,belts=Counter(b for _,b in physical_belts(fs))))
    for history,group in ((True,old),(False,new)):
        for block in group['blocks']:
            eligible=[i for i in block['collapsed'] if set(around[i])<=set(block['collapsed'])]
            if history and not eligible: continue
            for m in block['bevel_masks']:
                core=rebuilt_core(around,set(block['collapsed']),{pairs[i] for i in bits(m)})
                base=add_seats(core,block['whole_cupolas'],block['cut_cupolas'])
                recipe={k:block[k] for k in ('collapsed','whole_cupolas','cut_cupolas')}
                recipe['bevel_mask']=m
                if not history: add(enhanced,base,recipe)
                # Each removed disk is precisely the center plus its five
                # edge walls and five vertex triangles. Adjacent centers
                # share their wall and both end triangles on the host edge.
                disks={i:{j for j,(r,w) in enumerate(base) if set(core[i][0]).intersection(r)} for i in eligible}
                for i,j in combinations(eligible,2):
                    shared=disks[i]&disks[j]
                    assert bool(shared)==(i in around[j])
                    if shared:
                        assert sorted(len(base[k][0]) for k in shared)==[3,3,4]
                assert all(any(j in around[i] for i,j in combinations(xs,2)) for xs in combinations(eligible,4))
                for n in (1,2,3):
                    for centers in combinations(eligible,n):
                        if any(j in around[i] for i,j in combinations(centers,2)):continue
                        if n==3:
                            assert set(eligible)==set(around) and not history
                        for phases in product((1,2,3),repeat=n):
                            fs=base
                            for i,phase in zip(centers,phases):fs=replace_center(fs,fs.index(core[i]))[phase-1]
                            add(modifications,fs,{**recipe,'modified_centers':centers,'phases':phases})
    assert normal.keys().isdisjoint(enhanced)
    return normal,enhanced,modifications

if __name__=='__main__':
    archive=read('parquet-c10-archive.json.gz')
    ordinary,extra,special=collect(archive)
    sets={name:set() for name in ('ordinary','one_center','two_centers','three_centers')}
    sets['ordinary']=ordinary.keys()|extra.keys()
    for k,r in special.items():sets[{1:'one_center',2:'two_centers',3:'three_centers'}[len(r['recipe']['modified_centers'])]].add(k)
    assert sum(len(s) for s in sets.values())==len(set.union(*sets.values()))
    oldcert=read('parquet-z-3344-dodecahedra-all.json')['types']
    oldcert2=read('parquet-z-skew-special-parents.json')['types']
    triple=sets['three_centers']
    assert len(triple)==9 and triple <= archive['models'].keys()|read('parquet-c10-pent.json')['rectangle_pentagon']['models'].keys()
    prior=oldcert.keys()|oldcert2.keys()|triple
    extra_models={**extra,**special}
    verify={k:v for k,v in extra_models.items() if k not in prior}
    print('counts',dict((name,len(s)) for name,s in sets.items()),'fresh geometry',len(verify),flush=True)
    with ProcessPoolExecutor(max_workers=3) as pool:
        assert verify.keys()==set(pool.map(check,verify.items()))
    save(OUT/'parquet-c10-archive-family-keys.json.gz',dict(
        source='The 48262 ordinary recipes with a trivalent Z, all 227 other ordinary recipes, and all mutually nonadjacent eligible modified centers on either group',
        sets={s:sorted(keys) for s,keys in sets.items()},recipes=extra_models,
        prior_certified=len(extra_models)-len(verify),freshly_certified=len(verify),
        center_intersections='Every adjacent eligible pair shares its wall rectangle and its two end triangles. Other eligible pairs have disjoint removed facet sets.',
        maximum_disjoint_centers=3,three_center_shell='All twelve original host panels collapsed.'))
