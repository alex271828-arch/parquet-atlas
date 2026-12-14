"""Reread every archived pass-Z map on the pass-10 budget and undo eligible shallow bevels."""
from collections import Counter,defaultdict
from concurrent.futures import ProcessPoolExecutor
from functools import cache
import argparse
import json

from parquet_c10_witnesses import nonfamily, physical_belts
from parquet_c20_collar import code
from parquet_rim10_known_maps import rebuilt_core, edge, sides
from parquet_sixty_43334_folded_q27 import ARCHIVE, core_codes
from parquet_sixty_q27_core_geometry import CoreTopology
from parquet_sixty_q27_icosahedral_circulations import incident_data
from parquet_sixty_q27_two_core_audit import expand
from parquet_z_3344_controls import single_clip
from parquet_z_3344_icosidodecahedron import opened_map, parent_rings
from parquet_z_3344_paired_anchors import load,save
from parquet_z_3344_reconcile import frontier_evidence
from parquet_z_3443_closures import RECORDS
from parquet_z_3443_earlier import explicit_maps
from parquet_z_3443_recent import shell_faces
from parquet_z_single_quad_marks import host
from parquet_z_skew_recipes import bits
from parquet_z_trivalent_totals import OUT,read,add_seats

RECT=(4,)*4
BASE=(10,)*10
ZWORDS={(3,3,6,6),(3,6,6,3),(6,6,3,3),(6,3,3,6)}

def archived(faces):
    degree=Counter(v for ring,_ in faces for v in ring)
    return any(3 in (d:=tuple(degree[v] for v in r)) and max(d)<=4
               for r,w in faces if tuple(w) in ZWORDS)

def candidates(faces, base=BASE):
    rects=[i for i,(r,w) in enumerate(faces) if tuple(w)==RECT]
    if not rects or sum(tuple(w)==base for r,w in faces)<2:
        return
    degree=Counter(v for r,_ in faces for v in r)
    inc=defaultdict(list)
    for i,(r,w) in enumerate(faces):
        for a,b in sides(r): inc[edge(a,b)].append(i)
    for i in rects:
        ring=faces[i][0]
        if any(degree[v]!=3 for v in ring): continue
        adj=[next(f for f in inc[edge(a,b)] if f!=i) for a,b in sides(ring)]
        caps=[j for j,f in enumerate(adj) if tuple(faces[f][1])==base]
        if caps not in ([0,2],[1,3]): continue
        ends={}
        for j in set(range(4))-set(caps):
            r,w=faces[adj[j]]
            a,b=ring[j],ring[(j+1)%4]
            if tuple(w) not in ZWORDS or w[r.index(a)]!=6 or w[r.index(b)]!=6: break
            ends[b]=a
        if len(ends)!=2: continue
        rebuilt=[]
        for j,(r,w) in enumerate(faces):
            if j==i: continue
            newr=[];neww=[]
            for v,label in zip(r,w,strict=True):
                v=ends.get(v,v)
                if v in newr:
                    k=newr.index(v)
                    assert neww[k]==label==6 and tuple(w) in ZWORDS and (k==0 or k==len(newr)-1)
                    neww[k]=3
                else: newr.append(v);neww.append(label)
            rebuilt.append((tuple(newr),tuple(neww)))
        yield i,rebuilt

def scan(faces,key,src):
    if not nonfamily(faces):
        return None
    fs=[(tuple(r),tuple(w)) for r,w in faces]
    c=code(fs)
    assert key is None or key==c
    counts=Counter(b for _,b in physical_belts(fs))
    assert sum(counts.values())==sum(w==BASE for _,w in fs)
    inverses={}
    for i,child in candidates(fs):
        if archived(child): continue
        k=code(child)
        inverses[k]=dict(parent=c, rectangle=i, faces=child)
    return c,dict(source=src,belts=dict(sorted(counts.items()))),inverses

def ordinary(job):
    b,masks=job
    inv,around,_,pairs=host()
    block=inv['blocks'][b]
    rows=[]
    for m in masks:
        core=rebuilt_core(around,set(block['collapsed']),{pairs[j] for j in bits(m)})
        fs=add_seats(core,block['whole_cupolas'],block['cut_cupolas'])
        row=scan(fs,None,('ordinary dodecahedral',b,m))
        if row: rows.append(row)
    return rows

def later_4444():
    from parquet_z_4444_reroot_pilot import new_models
    for k,m in new_models().items():
        yield k,'4444-earlier',m['faces']
    for k,m in read('parquet-z-4444-continuous-summary.json')['models'].items():
        yield k,'4444-continuous',read(m['record'])['realized'][k]['faces']

def small(seed=10):
    reports=Counter()
    corner='decagon' if seed==10 else f'{seed}-corner'
    for k,(source,fs) in explicit_maps().items():
        reports['pre-3344 explicit']+=1
        yield k,[source],fs
    prior=read('parquet-z-3344-controls.json.gz')
    ledger=read('parquet-z-3344-known-types.json.gz')['types']
    target=ledger.keys()-prior['types'].keys()
    assert len(target)==17808
    seen=set()
    for n,m in prior['singly_clipped'].items():
        k=m['unmarked_sha256']
        assert k in target;seen.add(k)
        reports['singly clipped']+=1
        yield k,['singly clipped',int(n)],single_clip(int(n))
    ico=read('parquet-z-3344-icosidodecahedron.json')['types']
    edges,tri,*_=incident_data()
    parent=parent_rings(edges,tri)
    for k in sorted((target & ico.keys())-seen):
        mask=ico[k]['mask']
        seen.add(k);reports['icosidodecahedral']+=1
        yield k,['icosidodecahedral',mask],opened_map(mask,*parent)
    q=read('parquet-z-3344-q27-cores.json.gz')
    codes=core_codes(json.loads((ARCHIVE/'classification.json').read_text()))
    for core,masks in q['opening_masks'].items():
        keys=(target & masks.keys())-seen
        seen.update(keys)
        if not keys: continue
        code_core=codes[core]
        # An optional split replaces only 3 by 6,6 or preserves a 5.
        # Thus it neither creates nor erases a corner labelled 8 or 10.
        if seed!=6 and all(d[0]!=seed for d in code_core):
            reports[f'Q27 with no {corner}']+=len(keys)
            continue
        topo=CoreTopology(code_core)
        sites=sorted(topo.optional)
        group='Q27 tested after opening' if seed==6 else f'Q27 with a {corner}'
        for k in sorted(keys):
            m=masks[k]; reports[group]+=1
            yield k,['Q27',core,m],expand(topo,{sites[j] for j in bits(m)})
    assert target & q['catalogue'].keys()<=seen
    shells=read('parquet-z-3344-dodecahedra-all.json')['types']
    for k in sorted((target & shells.keys())-seen):
        seen.add(k);reports['dodecahedral special']+=1
        yield k,['shell',shells[k]['recipe']],shell_faces(shells[k]['recipe'])
    explicit=dict(read('parquet-z-3344-direct.json.gz')['models'])
    extra,_,_=frontier_evidence()
    explicit.update(extra)
    cap=read('parquet-z-3344-hexagonal-cap.json')['variants']['singly_clipped']
    explicit[cap['unmarked_sha256']]=cap
    for k in sorted(target-seen):
        reports['3344 direct']+=1
        yield k,['3344 direct'],explicit[k]['faces']
    for k,r in read('parquet-z-3443-summary.json')['types'].items():
        if r['new']:
            m=load(RECORDS/(r['example_layer'].split('/')[1]+'.json.gz'))
            reports['3443 direct']+=1
            yield k,['3443',r['example_layer']],m['types'][k]['faces']
    for k,r in read('parquet-z-3444-types.json.gz')['new_models'].items():
        reports['3444 direct']+=1
        yield k,['3444'],r['faces']
    assert sum(reports.values())+48262==66424, reports
    yield None,None,reports

def run(workers):
    models={}; inverse={}; counts={}
    def register(row):
        if row is None: return
        k,record,children=row
        assert k not in models
        models[k]=record
        for child,v in children.items(): inverse.setdefault(child,v)
    inv=host()[0]
    jobs=[(j,b['bevel_masks'][s:s+100]) for j,b in enumerate(inv['blocks']) for s in range(0,len(b['bevel_masks']),100)]
    assert sum(len(ms) for j,ms in jobs)==48262
    # Evaluate the smaller finite catalogues while the parallel decoration sweep runs.
    with ProcessPoolExecutor(max_workers=workers) as pool:
        batches=pool.map(ordinary,jobs)
        for key,source,fs in small():
            if source is None: counts.update(fs)
            else: register(scan(fs,key,source))
        for batch in batches:
            for row in batch: register(row)
    counts['ordinary dodecahedral']=48262
    assert sum(counts.values())==66424
    for k,s,fs in later_4444():
        row=scan(fs,k,[s])
        if row and k not in models: register(row)
    invout={k:v for k,v in inverse.items() if k not in models}
    distinct=Counter(b for v in models.values() for b in v['belts'])
    occurrences=Counter()
    for r in models.values(): occurrences.update(r['belts'])
    return dict(archive_scanned=counts,within_budget_nonfamily=len(models),models=models,
                by_belt=dict(sorted(distinct.items())), physical=dict(sorted(occurrences.items())),
                new_inverse_candidates=invout, inverse_candidates_in_archive=len(inverse)-len(invout))

if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__);ap.add_argument('--workers',type=int,default=4);a=ap.parse_args()
    data=run(a.workers)
    save(OUT/'parquet-c10-archive.json.gz',data)
    print(data['within_budget_nonfamily'],data['by_belt'],'new inverses',len(data['new_inverse_candidates']))
