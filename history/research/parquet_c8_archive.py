"""Reread all previously classified small-degree Z trapezoids in pass 8."""
from collections import Counter
from functools import cache
from parquet_c10_archive import archived, candidates, small, later_4444
from parquet_c10_pent import ALLOWED as LARGER
from parquet_c10_witnesses import physical_fans, inventory_key
from parquet_c20_collar import code
from parquet_trivalent_survey import move_pattern
from parquet_z_3344_controls import single_clip
from parquet_z_3344_paired_anchors import save
from parquet_z_five_skew import clipped_antiprism
from parquet_z_trivalent_totals import OUT

N=8
BASE=(N,)*N
ALLOWED=frozenset(w for w in LARGER if max(w)<=N)

def standard_examples():
    a,b=tuple(range(N)),tuple(range(N,2*N))
    prism=[(a,BASE),(b,BASE)]
    anti=prism.copy()
    for i in range(N):
        j=(i+1)%N
        prism.append(((a[i],a[j],b[j],b[i]),(4,)*4))
        anti.extend([((a[i],a[j],b[i]),(3,)*3),((b[i],b[j],a[j]),(3,)*3)])
    return {'octagonal prism':prism, 'octagonal antiprism':anti,
            'singly clipped square antiprism':single_clip(4),
            'doubly clipped square antiprism':clipped_antiprism(8)[1]}

@cache
def standard_keys():
    return {inventory_key(fs):code(fs) for fs in standard_examples().values()}

def nonfamily(fs):
    if not any(tuple(w)==BASE for _,w in fs) or any(tuple(w) not in ALLOWED for _,w in fs):
        return False
    inv=inventory_key(fs)
    return inv not in standard_keys() or code(fs)!=standard_keys()[inv]

@cache
def canonical(r):
    return min(move_pattern(r,i,d) for i in range(N) for d in (1,-1))

def marks(fs):
    return [(i,canonical(r)) for i,r in physical_fans(fs,BASE)]

def trees(fs):
    return [dict(ring=r,physical=n) for r,n in sorted(Counter(r for _,r in marks(fs)).items())]

def census():
    models={};inverse={};standard=Counter()
    def register(k,origin,fs):
        if not any(tuple(w)==BASE for _,w in fs) or any(tuple(w) not in ALLOWED for _,w in fs):
            return
        assert k==code(fs)
        if not nonfamily(fs):
            standard[k]+=1
            return
        row=dict(source=origin,faces=fs,belts=trees(fs))
        assert k not in models or models[k]['belts']==row['belts']
        models.setdefault(k,row)
        for j,smaller in candidates(fs,BASE):
            if archived(smaller): continue
            assert nonfamily(smaller)
            key=code(smaller)
            inverse.setdefault(key,dict(parent=k,removed_rectangle=j,faces=smaller,belts=trees(smaller)))
    for k,source,fs in small(seed=N):
        if source is None:
            scan=fs
        else:register(k,source,fs)
    # Ordinary dodecahedral host: panels C10 or C5, vertex truncations have at
    # most six sides, edge bevels are rectangles; cupola crowns are C10/C5.
    scan['ordinary dodecahedral (no octagon)']=48262
    assert sum(scan.values())==66424
    for k,source,fs in later_4444():
        register(k,[source],fs)
    inverses={k:v for k,v in inverse.items() if k not in models}
    return dict(scanned=dict(scan),standard_controls={name:code(fs) for name,fs in standard_examples().items()},
                encountered_standard=standard,models=models,inverses=inverses,
                inverse_in_archive=len(inverse)-len(inverses))
if __name__=='__main__':
    out=census()
    save(OUT/'parquet-c8-archive.json.gz',out)
    both=out['models'].values()
    print('pass-8 archive',len(out['models']),'over',len({tuple(tuple(x) for x in b['ring']) for r in both for b in r['belts']}),'belts;',len(out['inverses']),'new inverse candidates')
