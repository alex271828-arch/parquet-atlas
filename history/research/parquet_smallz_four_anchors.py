"""Close the trivalent tips of the exposed 4444 rims at their exact folds.

The root computation exhausts the subbranch in which an exposed vertex
already has two incident first-layer faces and its final degree is three.
Other branches of the same first layer continue with a common free fold.
"""
from collections import Counter,defaultdict
from concurrent.futures import ProcessPoolExecutor,as_completed
import argparse
from time import monotonic
from flint import ctx

from parquet_c5_quad import WORDS,LABELS
from parquet_c5_z_forest_frontiers import directed_cycle
from parquet_c20_collar import code
from parquet_hp_outer import ball
from parquet_layer_links import fold_cosine,fold_id
from parquet_rim10_realization import certify_realization
from parquet_rim10_search_topology import Invalid,encode
from parquet_sixty_33443_rim_screen import first_disk
from parquet_sixty_43343_interval import IntervalSurface
from parquet_small_z_anchored_growth import covered_elsewhere
from parquet_z_3344_paired_anchors import load,save
from parquet_z_3344_frontiers import disk_record
from parquet_z_3344_anchors import unpack
from parquet_z_3344_polar_pivot import choose
from parquet_z_4444_continuous_cover import obligations,rim_pass
from parquet_z_4444_global_rim import two_roots,serialize
from parquet_z_4444_global_rim_fixed import frames,point
from parquet_z_4444_neighbor_support_cover import Cover
from parquet_smallz_four_growth import consistent,menu
from parquet_c5_quad import ADJACENT
from parquet_c6_quad_rims import gap_possible
from parquet_z_trivalent import FACE
from parquet_z_trivalent_totals import OUT


def search(start,ring,reroot=False,checkpoint=None):
    todo=[start];stats=Counter();closed={};free=[]
    if checkpoint is not None and checkpoint.exists():
        old=load(checkpoint)
        todo=[unpack(d) for d in old['pending']]
        stats.update(old['stats']);closed=old['closed'];free=old['free']
    tick=monotonic()
    while todo:
        if checkpoint is not None and monotonic()-tick>20:
            save(checkpoint,dict(pending=[disk_record(f) for f in todo],stats=stats,closed=closed,free=free))
            tick=monotonic()
        fs=todo.pop();stats['visited']+=1
        try:s=IntervalSurface(fs)
        except Invalid:
            stats['invalid']+=1
            continue
        if not s.starts:
            assert len(s.rays)-len(s.halfedges)//2+len(fs)==2
            key=code([(f.ring,f.word) for f in fs])
            if key not in closed:
                status=certify_realization(fs)
                assert status['status'] in ('realized','infeasible')
                closed[key]=status
            stats[closed[key]['status']]+=1
            continue
        if covered_elsewhere(fs,ring):
            stats['other enumerated Z']+=1
            continue
        if reroot:
            from parquet_smallz_four_reroot import outside
            if outside(s):
                stats['outside residual Z layers']+=1
                continue
        if directed_cycle([(f.ring,f.word) for f in fs]):
            stats['long base cycle']+=1
            continue
        q=choose(s)
        if q is None:
            stats['undetermined fold']+=1
            free.append(disk_record(fs))
        else:
            edge,options=q
            options=[o for o in options if o[1] in WORDS]
            if not options:
                stats['empty edge']+=1
            todo.extend(s.advance(edge,o) for o in options)
    if checkpoint is not None:
        save(checkpoint,dict(pending=[],stats=stats,closed=closed,free=free))
    return dict(stats=stats,closed=closed,free=free)


def check(job):
    spec,group=job;b=spec['belt']
    with ctx.workprec(192):
        cv=Cover(1024);rc=cv.covers[b]
        ring=tuple(map(tuple,spec['sectors']))
        rows=[]
        for row in group:
            rim=tuple((tuple(labels),tuple(ids)) for labels,ids in row['rim'])
            mask=sum(1<<j for j in row['bins']);params=defaultdict(list)
            for i,(labels,ids) in enumerate(rim):
                if len(labels)!=2:continue
                for x in two_roots(ring,ids[0],labels,fold_id(rc.lo),fold_id(rc.hi),LABELS):
                    if cv.point(b,x)&mask:params[x].append(i)
            results=[]
            ordered=sorted(params.items(),key=lambda t:serialize(t[0]))
            for n,(x,sites) in enumerate(ordered):
                expression=serialize(x)
                es,spokes=point(ring,expression)
                hs=tuple(map(ball,map(fold_cosine,spokes)))
                tests=obligations(hs,words=WORDS,allowed=LABELS,adjacent=ADJACENT,gap_possible=gap_possible)
                if not rim_pass(rim,tests,True) or consistent(rim,lambda v:menu(v,hs))=='inconsistent':
                    result=dict(verdict='point excluded by exterior collar')
                else:
                    frame=frames(ring,es)
                    if frame is None:
                        result=dict(verdict='coincident planes')
                    else:
                        p,c=(tuple(map(tuple,row[k])) for k in ('edge_words','corner_words'))
                        try:
                            fs=encode(first_disk(dict(edge_words=p,corner_words=c),frame,FACE))
                            ck=OUT.parent/'tmp'/f'smallz-4444-{b}-{row["orbit"]}-{n}.json.gz' if b==323 else None
                            result=dict(verdict='fixed fold walked',**search(fs,ring,reroot=b==323,checkpoint=ck))
                        except Invalid:
                            result=dict(verdict='invalid initial disk')
                results.append(dict(fold=expression,sites=sites,**result))
            rows.append(dict(orbit=row['orbit'],points=results))
        return dict(belt=b,layers=rows)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--belts',type=int,nargs='+')
    args=parser.parse_args()
    src=load(OUT/'parquet-smallz-4444-growth-1024.json.gz')['belts']
    specs={r['belt']:r for r in load(OUT/'parquet-c5-z-roots.json.gz')['all_four_angular']}
    folder=OUT.parent/'tmp'/'parquet-smallz-four-anchors'
    folder.mkdir(parents=True,exist_ok=True)
    jobs=[(specs[b['belt']],[r for r in b['layers'] if r['bins']]) for b in src
          if any(r['bins'] for r in b['layers']) and
          (args.belts is None or b['belt'] in args.belts) and
          not (folder/f"{b['belt']}.json.gz").exists()]
    with ProcessPoolExecutor(4) as pool:
        for f in as_completed([pool.submit(check,j) for j in jobs]):
            d=f.result()
            save(folder/f"{d['belt']}.json.gz",d)
    rows=[load(p) for p in sorted(folder.glob('*.json.gz'))]
    data=[r for b in rows for layer in b['layers'] for r in layer['points']]
    print('exact anchor cases',len(data),'verdicts',Counter(r['verdict'] for r in data))
    print('walks',sum((Counter(r['stats']) for r in data if 'stats' in r),Counter()))
    if args.belts is None:
        save(OUT/'parquet-smallz-4444-anchors.json.gz',rows)

if __name__=='__main__':main()
