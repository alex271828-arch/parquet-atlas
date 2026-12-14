"""Excise and reglue the shallow pentagonal cupola on the free pass-10 layer 91.1.

The decagon opposite the cut is an arbitrary convex equiangular decagon. A
common sufficiently small displacement of its ten vertices along the standard
cupola spokes works at every admissible seat. Catalogue both parities of the
walls, then forget all marks before combining the returned maps.
"""
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from flint import ctx
from parquet_c10_belts import advance, window
from parquet_c10_antiprism import symmetric_fold
from parquet_c10_witnesses import nonfamily, physical_belts
from parquet_c10_archive import BASE, later_4444, small
from parquet_c20_collar import code
from parquet_rim10_known_maps import cupola, neighbors, rebuilt_core
from parquet_z_single_quad_marks import host
from parquet_z_trivalent_totals import read, OUT, add_seats
from parquet_z_skew_recipes import bits
from parquet_z_3344_paired_anchors import save
from parquet_gj_angle_checks import c, s, fold_cosine
from parquet_mixed_chains import REAL
from parquet_z_3344_controls import single_clip
from parquet_z_five_skew import clipped_antiprism

BOTH = frozenset({1,41,*range(73,81),89,90})
ONE = 82


def exact_phases():
    walls = fold_cosine(10,3,4), fold_cosine(10,4,3)
    flank, rectangle = walls
    assert flank/(1-flank*flank).sqrt() == -c(10)*rectangle/(1-rectangle*rectangle).sqrt()
    assert rectangle*s(10) == REAL(1)/2
    result = {}
    for row in read('parquet-pass-10.json')['belts']:
        belt = row['id']
        if row['nonfamily'] != 'realized':
            continue
        ring = tuple(map(tuple,row['sectors']))
        if belt == 1:
            hinges = [symmetric_fold()] * 10
        else:
            j = next(i for i in range(10) if len(ring[i]) == 2)
            x = window(ring[j])[0]
            hinges = [None]*10
            for n in range(10):
                i = (j+n)%10
                x = advance(ring[i],x)
                hinges[i] = x
            assert x == window(ring[j])[0]
        phases = [p for p in (0,1) if all(REAL.gt(x+walls[(i-p)%2],0)
                                         for i,x in enumerate(hinges))]
        if phases:
            result[belt] = phases
        if belt == 82:
            assert len(phases)==1 and ring[phases[0]][-1]==10
    assert {i for i,p in result.items() if len(p)==2} == BOTH
    assert {i for i,p in result.items() if len(p)==1} == {ONE}
    return result


def parent_models():
    """Unique non-archive sources and all possible standard-family ancestors."""
    archive = read('parquet-c10-archive.json.gz')['models']
    small_cases = {}
    def add(fs, specified=None, source='direct'):
        key = code(fs)
        assert specified is None or key == specified
        if key not in archive:
            small_cases.setdefault(key, (source,fs))
    for path in ('parquet-c10-pv.json.gz','parquet-c10-antiprism-T.json'):
        for k,r in read(path)['models'].items():
            add(r['faces'], k)
    for k,r in read('parquet-c10-archive-inverse.json.gz').items():
        add(r['faces'],k)
    for r in read('parquet-c10-collar.json')['rectangle_belt']['models']:
        add(r['faces'],r['type'])
    for k,r in read('parquet-c10-pent.json')['rectangle_pentagon']['models'].items():
        add(r['faces'],k)
    for row in read('parquet-c20-direct-caps.json')['rows']:
        for model in row['realized'].values():
            add(model['faces'])
    # The newly exposed seat may have been one of the four series members.
    n=10
    a,b=tuple(range(n)),tuple(range(n,2*n))
    base=[(a,BASE),(b,BASE)]
    prism=base+[((a[i],a[i-1],b[i-1],b[i]),(4,)*4) for i in range(n)]
    anti=base+[((a[i],a[i-1],b[i]),(3,)*3) for i in range(n)]
    anti.extend(((b[i],b[i-1],a[i-1]),(3,)*3) for i in range(n))
    assert [code(anti)]==read('parquet-c10-antiprism-T.json')['standard']
    controls = (prism,anti,single_clip(5),clipped_antiprism(10)[1])
    assert all(not nonfamily(fs) for fs in controls)
    for fs in controls:
        add(fs,source='standard')
    return small_cases


def children(faces):
    fs=[(tuple(r),tuple(w)) for r,w in faces]
    fresh=max(v for r,_ in fs for v in r)+1
    around=neighbors(fs)
    for seat,belt in physical_belts(fs):
        if belt in BOTH:
            phases=(0,1)
        elif belt==ONE:
            # Triangular flanks stand on the old shared decagon sides.
            phases=(int(fs[around[seat][0]][1] != BASE),)
            (p,)=phases
            assert all((fs[f][1]==BASE)==(j%2==p) for j,f in enumerate(around[seat]))
        else:
            continue
        rim=fs[seat][0]
        for p in phases:
            rotated=rim[p:]+rim[:p]
            newfaces=fs[:seat]+fs[seat+1:]+cupola(rotated,True,fresh)
            key=code(newfaces)
            counts=Counter(b for _,b in physical_belts(newfaces))
            assert counts[91] and nonfamily(newfaces)
            yield key,(seat,belt,p),dict(sorted(counts.items()))


def batch(items):
    inventory,around,_,pairs=host()
    rows=[]
    for parent,source,fs in items:
        if fs is None:
            _,n,mask=source
            b=inventory['blocks'][n]
            core=rebuilt_core(around,set(b['collapsed']),{pairs[j] for j in bits(mask)})
            fs=add_seats(core,b['whole_cupolas'],b['cut_cupolas'])
        assert code(fs)==parent
        group=list(children(fs))
        assert group,(parent,source)
        rows.append((parent,group))
    return rows


def run(workers):
    phases=exact_phases()
    archive=read('parquet-c10-archive.json.gz')['models']
    eligible={k:r for k,r in archive.items() if phases.keys() & set(map(int,r['belts']))}
    todo=[(k,r['source'],None) for k,r in eligible.items() if r['source'][0]=='ordinary dodecahedral']
    nonordinary={k for k,r in eligible.items() if r['source'][0]!='ordinary dodecahedral'}
    for rows in (small(),later_4444()):
        for k,source,fs in rows:
            if k in nonordinary:
                todo.append((k,source,fs));nonordinary.remove(k)
    assert not nonordinary
    for k,(source,fs) in parent_models().items():
        if any(i in phases for _,i in physical_belts(fs)):
            todo.append((k,source,fs))
    assert len(todo)==len({k for k,s,f in todo})
    out={};by_belt=Counter();physical=0
    jobs=[todo[j:j+48] for j in range(0,len(todo),48)]
    with ProcessPoolExecutor(max_workers=workers) as pool:
        for result in pool.map(batch,jobs):
            for k,group in result:
                for child,(seat,belt,p),counts in group:
                    rec=out.setdefault(child, dict(parent=k,seat=seat,phase=p,source_belt=belt,belts=counts))
                    assert rec['belts']==counts
                    by_belt[belt]+=1
                    physical+=1
    # If the rim already bounds a face on its other side, no three-dimensional
    # parent exists. Close the 11 walls/crown of a single shallow cupola directly.
    bare=tuple(range(10))
    isolated=[(bare,BASE),*cupola(bare,True,10)]
    key=code(isolated)
    assert nonfamily(isolated) and Counter(i for _,i in physical_belts(isolated))=={91:1,41:1}
    assert key not in out
    out[key]=dict(parent='basal face',phase=0,source_belt=None,belts={91:1,41:1},faces=isolated)
    return dict(seam_phase_by_belt=phases,parent_types=len(todo),physical_attachments=physical,
                attachment_incidence_by_parent_belt=by_belt,distinct_children=len(out),models=out)

if __name__=='__main__':
    import argparse
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--workers',type=int,default=6)
    with ctx.workprec(192):
        data=run(p.parse_args().workers)
    save(OUT/'parquet-c10-xys-caps.json.gz',data)
    print({k:v for k,v in data.items() if k!='models'},flush=True)
