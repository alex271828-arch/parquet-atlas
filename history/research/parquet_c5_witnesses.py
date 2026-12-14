"""Pentagon markings in the reduced-budget closed maps inherited from earlier catalogues."""
from collections import Counter
from functools import cache
from parquet_c6_archive import ALLOWED as PREVIOUS
from parquet_c10_archive import small, later_4444
from parquet_c10_witnesses import physical_fans
from parquet_c20_collar import code
from parquet_sixty_q27_three_triangle_regular_cores import references
from parquet_trivalent_survey import move_pattern
from parquet_z_3344_paired_anchors import save
from parquet_z_single_quad_marks import host
from parquet_z_trivalent_totals import OUT

BASE=(5,)*5
ALLOWED=PREVIOUS-{(6,)*6}
Z=(3,3,6,6)
A=(3,6,3,6)

@cache
def canonical(r):
    return min(move_pattern(r,i,s) for i in range(5) for s in (1,-1))

def marks(fs):
    return [(i,canonical(r)) for i,r in physical_fans(fs,BASE)]

def allowed(fs):
    return any(tuple(w)==BASE for _,w in fs) and all(tuple(w) in ALLOWED for _,w in fs)

def standards():
    bottom=tuple(range(5));top=tuple(range(5,10))
    prism=[(bottom,BASE),(top,BASE)];anti=prism.copy()
    for i in range(5):
        j=(i+1)%5
        prism.append(((bottom[i],bottom[j],top[j],top[i]),(4,)*4))
        anti.extend([((bottom[i],bottom[j],top[i]),(3,)*3),((top[i],top[j],bottom[j]),(3,)*3)])
    return {'pentagonal prism':prism,'pentagonal antiprism':anti}

def dodecahedron():
    # Removing J58's pyramid restores the pentagon bounded by the five
    # oriented base edges of its triangles.
    rings=next(r for k,_,r,_ in references() if k=='J58')
    star=[r for r in rings if len(r)==3]
    apex,=set.intersection(*(set(r) for r in star))
    nxt={v:r[(i+1)%3] for r in star for i,v in enumerate(r)
         if v!=apex and r[(i+1)%3]!=apex}
    base=[min(nxt)]
    while nxt[base[-1]]!=base[0]:
        base.append(nxt[base[-1]])
    assert len(base)==5
    faces=[(r,BASE) for r in rings if len(r)==5]+[(tuple(base),BASE)]
    assert len(faces)==12 and set(Counter(v for r,_ in faces for v in r).values())=={3}
    return faces

def run():
    models={};scan=Counter()
    def add(key,fs,src):
        if not allowed(fs):return
        assert code(fs)==key
        if key in models:
            models[key]['sources'].append(src);return
        models[key]=dict(faces=fs,sources=[src],marks=marks(fs))
    for k,src,fs in small(seed=5):
        if src is None:scan.update(fs)
        else:add(k,fs,src)
    for block in host()[0]['blocks']:
        assert len(set(block['collapsed'])|set(block['whole_cupolas']))<12
        scan['ordinary dodecahedral (retained C10)']+=len(block['bevel_masks'])
    assert sum(scan.values())==66424
    for k,src,fs in later_4444():add(k,fs,[src])
    earlier=sorted(models)
    controls={}
    for k,title,rings,_ in references():
        fs=[(r,(len(r),)*len(r)) for r in rings]
        if allowed(fs):
            key=code(fs);controls[key]=(k,title);add(key,fs,['regular-faced',k])
    fs=dodecahedron()
    key=code(fs)
    controls[key]=('Dodecahedron','Dodecahedron')
    add(key,fs,['regular-faced','Dodecahedron'])
    families={}
    for title,fs in standards().items():
        key=code(fs);families[key]=title;add(key,fs,['standard',title])
    return dict(scanned=scan,archive_keys=earlier,regular_faced=controls,standards=families,models=models)

if __name__=='__main__':
    result=run()
    save(OUT/'parquet-c5-witnesses.json.gz',result)
    print({k:len(v) for k,v in result.items()})
