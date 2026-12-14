"""Resume the three exact outer-tip anchors of the exceptional 323.69 rim."""
from concurrent.futures import ProcessPoolExecutor,as_completed

from flint import ctx
from parquet_rim10_search_topology import encode
from parquet_sixty_33443_rim_screen import first_disk
from parquet_smallz_four_anchors import search,check
from parquet_z_3344_paired_anchors import load,save
from parquet_z_4444_global_rim_fixed import point,frames
from parquet_z_trivalent import FACE
from parquet_z_trivalent_totals import OUT

POINTS=('Div(Add(3, Mul(-2, Sqrt(5))), 3)','Div(Neg(Sqrt(5)), 3)','Div(Sub(2, Sqrt(5)), 3)')


def job(n):
    spec=next(v for v in load(OUT/'parquet-c5-z-roots.json.gz')['all_four_angular'] if v['belt']==323)
    r=tuple(map(tuple,spec['sectors']))
    group=next(b for b in load(OUT/'parquet-smallz-4444-polar.json.gz')['belts'] if b['belt']==323)
    row=next(l for l in group['layers'] if l['orbit']==69)
    p,c=(tuple(map(tuple,row[k])) for k in ('edge_words','corner_words'))
    ck=OUT.parent/'tmp'/f'smallz-4444-323-69-{n}.json.gz'
    with ctx.workprec(192):
        es,_=point(r,POINTS[n])
        start=encode(first_disk(dict(edge_words=p,corner_words=c),frames(r,es),FACE))
        return n,search(start,r,reroot=True,checkpoint=ck)['stats']


if __name__=='__main__':
    with ProcessPoolExecutor(3) as pool:
        for f in as_completed([pool.submit(job,n) for n in range(3)]):
            print(*f.result(),flush=True)
    src=load(OUT/'parquet-c5-z-roots.json.gz')['all_four_angular']
    spec=next(s for s in src if s['belt']==323)
    group=next(b for b in load(OUT/'parquet-smallz-4444-polar.json.gz')['belts'] if b['belt']==323)
    result=check((spec,[l for l in group['layers'] if l['bins']]))
    save(OUT.parent/'tmp'/'parquet-smallz-four-anchors'/'323.json.gz',result)
