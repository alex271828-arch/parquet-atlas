"""Resolve archived trapezoid branches and the regular-faced controls on the C6 budget."""
from collections import Counter
from functools import cache
from parquet_c8_archive import ALLOWED as PRIOR
from parquet_c10_archive import archived,candidates,small,later_4444
from parquet_c10_witnesses import physical_fans
from parquet_c20_collar import code
from parquet_sixty_q27_three_triangle_regular_cores import references
from parquet_trivalent_survey import move_pattern
from parquet_z_3344_controls import single_clip
from parquet_z_3344_paired_anchors import save
from parquet_z_five_skew import clipped_antiprism
from parquet_z_single_quad_marks import host
from parquet_z_trivalent_totals import OUT

N=6
BASE=(N,)*N
TRI=(3,)*3
RECT=(4,)*4
ALLOWED={w for w in PRIOR if max(w)<=N}

def within(fs):
    return any(tuple(w)==BASE for _,w in fs) and all(tuple(w) in ALLOWED for _,w in fs)

@cache
def canonical(r):
    return min(move_pattern(r,i,s) for i in range(N) for s in (1,-1))

def marks(fs):
    return [(f,canonical(r)) for f,r in physical_fans(fs,BASE)]

def standards():
    bottom=tuple(range(N));top=tuple(range(N,2*N))
    bases=[(bottom,BASE),(top,BASE)]
    prism=bases.copy();anti=bases.copy()
    for i in range(N):
        j=(i+1)%N
        prism.append(((bottom[i],bottom[j],top[j],top[i]),RECT))
        anti.extend([((bottom[i],bottom[j],top[i]),TRI),((top[i],top[j],bottom[j]),TRI)])
    return {'hexagonal prism':prism,'hexagonal antiprism':anti,
            'singly clipped triangular antiprism':single_clip(3),
            'doubly clipped triangular antiprism':clipped_antiprism(6)[1]}

def run():
    special={code(fs):name for name,fs in standards().items()}
    models={};targets={};scan=Counter()
    def add(k,fs,src):
        if not within(fs):return
        assert k==code(fs)
        if k in models:
            models[k]['sources'].append(src);return
        models[k]=dict(faces=fs,sources=[src],standard=special.get(k),marks=marks(fs))
        for j,child in candidates(fs,BASE):
            if not archived(child):
                key=code(child)
                targets.setdefault(key,dict(parent=k,rectangle=j,faces=child,marks=marks(child)))
    for k,src,fs in small(seed=N):
        if src is None:scan.update(fs)
        else:add(k,fs,src)
    inv=host()[0]
    # Every ordinary archive block retains a C10 as an original uncovered
    # seat or a cut cupola crown. The mask only bevels old edges.
    for block in inv['blocks']:
        used=set(block['collapsed'])|set(block['whole_cupolas'])
        assert len(used)<12
        scan['ordinary dodecahedral (retained C10)']+=len(block['bevel_masks'])
    assert sum(scan.values())==66424
    for k,src,fs in later_4444():add(k,fs,[src])
    from_archive=set(models)
    controls={}
    for k,title,rings,_ in references():
        fs=[(r,(len(r),)*len(r)) for r in rings]
        if within(fs):
            key=code(fs);controls[key]=(k,title);add(key,fs,['regular-faced',k])
    for name,fs in standards().items():add(code(fs),fs,['standard',name])
    inverses={k:v for k,v in targets.items() if k not in models}
    return dict(scanned=scan,archive_keys=sorted(from_archive),standards=special,
                regular_faced=controls,models=models,inverses=inverses,
                inverse_known=sorted(targets.keys()&models.keys()))

if __name__=='__main__':
    d=run()
    save(OUT/'parquet-c6-archive.json.gz',d)
    print('archive, standards, regular, union, extra inverse candidates:',
          *(len(d[k]) for k in ('archive_keys','standards','regular_faced','models','inverses')))
    print('physical marks:',sum(len(m['marks']) for m in d['models'].values()))
