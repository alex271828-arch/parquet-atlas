"""Exhaust fixed and free boundary cases of the (3,5)/(6,3) C10 bracelets."""
import argparse
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from functools import cache
from time import monotonic

from flint import ctx
from parquet_c10_anchored import frames
from parquet_c10_pent import ALLOWED, BASE
from parquet_c16_direct_caps import pivot
from parquet_c20_collar import code
from parquet_rim10_realization import certify_realization
from parquet_rim10_search_topology import encode, Invalid
from parquet_sixty_33443_rim_screen import first_disk
from parquet_sixty_43343_interval import IntervalSurface
from parquet_sixty_single_quad_completion import IncompatiblePanels
from parquet_z_3344_paired_anchors import load, save
from parquet_z_trivalent_totals import OUT, read

PARTS = OUT.parent / 'tmp' / 'parquet-c10-pv-layers'

@cache
def data():
    rings = {r['id']: tuple(map(tuple,r['sectors'])) for r in read('parquet-c10-belts.json')['belts']}
    layers = {r['id']: r['layers'] for r in read('parquet-c10-anchored-layers.json')}
    return rings,layers

@cache
def frame(belt):
    return frames(data()[0][belt])

def layer(belt, index):
    panels,wedges = data()[1][belt][index-1]
    return encode(first_disk(dict(edge_words=tuple(map(tuple,panels)),corner_words=tuple(map(tuple,wedges))),frame(belt),BASE))

def explore(root, reverse):
    pending=[root]
    counts=Counter()
    terminals={}
    free=[]
    while pending:
        facets=pending.pop()
        counts['visited']+=1
        try:
            skin=IntervalSurface(facets)
        except Invalid:
            counts['invalid']+=1
            continue
        if not skin.starts:
            faces=[(f.ring,f.word) for f in facets]
            assert len(skin.rays)-len(skin.halfedges)//2+len(faces)==2
            # Marked code distinguishes geometrically different incidences of
            # the base, including when one unmarked map has several decagons.
            rooted=code([(faces[0][0],(110,)*10),*faces[1:]])
            terminals.setdefault(rooted,facets)
            counts['closed']+=1
            continue
        where=pivot(skin,reverse,words=ALLOWED)
        if where is None:
            counts['free']+=1
            free.append(dict(faces=[(f.ring,f.word) for f in facets],rim=list(skin.starts)))
            continue
        edge,options=where
        if not options:
            counts['dead']+=1
        pending.extend(skin.advance(edge,choice) for choice in options)
    return terminals,free,dict(counts)

def run(job):
    belt,index=job
    target=PARTS/f'{belt}.{index}.json.gz'
    if target.exists():
        with ctx.workprec(192):
            record=load(target)
            if 'reverse' not in record and 'error' not in record:
                reverse,free,counts=explore(layer(belt,index),True)
                assert not free and not record['free']
                assert set(reverse)==set(record['models'])|set(record['infeasible'])
                record['reverse']=counts
                save(target,record)
        return
    with ctx.workprec(192):
        tic=monotonic()
        try:
            root=layer(belt,index)
        except (Invalid,IncompatiblePanels) as e:
            record=dict(error=str(e))
        else:
            terminals,free,forward=explore(root,False)
            models={}
            infeasible={}
            for rooted,facets in terminals.items():
                faces=[(f.ring,f.word) for f in facets]
                metric=certify_realization(facets)
                if metric['status']=='realized':
                    models[rooted]=dict(key=code(faces),faces=faces,vertices=metric['vertices'])
                elif metric['status']=='infeasible':
                    infeasible[rooted]=metric
                else:
                    raise ArithmeticError(metric)
            backward,reverse_free,reverse=explore(root,True)
            assert not free and not reverse_free and backward.keys()==terminals.keys()
            record=dict(forward=forward,reverse=reverse,free=free,models=models,infeasible=infeasible)
        record['seconds']=round(monotonic()-tic,3)
        save(target,record)
        if len(record.get('models',{})) or record.get('free') or record['seconds']>5:
            print(belt,index,record.get('forward',{}),round(record['seconds'],1),flush=True)

def combine():
    from parquet_c10_witnesses import physical_belts
    from parquet_z_3344_controls import single_clip
    from parquet_z_five_skew import clipped_antiprism
    models={}
    counts={}
    stages={}
    standards={code(single_clip(5)),code(clipped_antiprism(10)[1])}
    assert len(standards)==2
    observed_standard=set()
    for b in range(73,81):
        accepted=set()
        def add(faces,vertices):
            key=code(faces)
            if key in standards:
                observed_standard.add(key)
            else:
                models.setdefault(key,dict(faces=faces,vertices=vertices))
                accepted.add(key)
            return key
        if b==73:
            direct=read('parquet-c20-direct-caps.json')
            assert direct['complete']
            rows=[r for r in direct['rows'] if r['pair']==[3,5]]
            for row in rows:
                for m in row['realized'].values():
                    assert all(tuple(w) in ALLOWED for _,w in m['faces'])
                    add(m['faces'], m['vertices'])
            stages[b]=dict(source='parquet-c20-direct-caps.json', layers=len(rows))
        else:
            phases=[]
            for j in range(1,len(data()[1][b])+1):
                r=load(PARTS/f'{b}.{j}.json.gz')
                if 'error' in r:
                    phases.append(dict(layer=j, reason=r['error']))
                    continue
                assert not r['free'] and not r['infeasible']
                keys=[]
                for m in r['models'].values():
                    key=add(m['faces'],m['vertices'])
                    assert key==m['key']
                    keys.append(key)
                phases.append(dict(layer=j,forward=r['forward'],reverse=r['reverse'],closed=sorted(set(keys))))
            stages[b]=dict(layers=phases)
        counts[b]=sorted(accepted)
    assert observed_standard==standards
    for key,model in models.items():
        reference={b for _,b in physical_belts(model['faces']) if 73<=b<=80}
        assert reference=={b for b,keys in counts.items() if key in keys}
    return dict(complete=True,by_belt=counts,models=models,stages=stages,excluded_standard=sorted(standards))

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--belts',type=int,nargs='+',default=list(range(74,81)))
    parser.add_argument('--workers',type=int,default=4)
    parser.add_argument('--start',type=int,default=1)
    parser.add_argument('--end',type=int,default=1000)
    args=parser.parse_args()
    PARTS.mkdir(exist_ok=True)
    jobs=[(b,i) for b in args.belts for i in range(args.start,min(args.end,len(data()[1][b]))+1)]
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        for _ in pool.map(run,jobs):
            pass
    if args.start==1 and args.end>=171 and set(args.belts)==set(range(74,81)):
        with ctx.workprec(192):
            result=combine()
        save(OUT/'parquet-c10-pv.json.gz',result)
        print({b:len(keys) for b,keys in result['by_belt'].items()},'distinct',len(result['models']))
