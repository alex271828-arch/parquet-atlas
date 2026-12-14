"""Check exact sections through two broad four-link trapezoid frontiers."""
from collections import defaultdict
from flint import ctx
from parquet_layer_links import dot
from parquet_rim10_realization import intrinsic_steps, positive_lengths, exact_expression
from parquet_rim10_search_topology import encode, vector
from parquet_sixty_33443_rim_screen import first_disk
from parquet_sixty_43343_interval import IntervalSurface
from parquet_smallz_four_anchors import search
from parquet_z_3344_paired_anchors import load,save
from parquet_z_4444_global_rim_fixed import point,frames
from parquet_z_trivalent import FACE
from parquet_z_trivalent_totals import OUT
from parquet_mixed_chains import REAL


def metric(disk):
    edges={};rows=[]
    for f in disk:
        a,b={},{}
        for u,v,q in zip(f.ring,f.ring[1:]+f.ring[:1],intrinsic_steps(f.word),strict=True):
            i=edges.setdefault(tuple(sorted((u,v))),len(edges))
            if q[0]!=0:a[i]=q[0]
            if q[1]!=0:b[i]=q[1]
        rows.extend((a,b))
    lengths=positive_lengths(rows,len(edges));coords={disk[0].ring[0]:(REAL(0),)*3}
    pending=list(disk)
    while pending:
        f=next(f for f in pending if any(v in coords for v in f.ring))
        pending.remove(f);k=next(i for i,v in enumerate(f.ring) if v in coords)
        for i in range(k,k+len(f.ring)):
            j=i%len(f.ring);v,w=f.ring[j],f.ring[(j+1)%len(f.ring)]
            h=lengths[edges[tuple(sorted((v,w)))]]
            p=tuple(a+h*d for a,d in zip(coords[v],vector(f.directions[j])))
            assert coords.setdefault(w,p)==p
    assert len(coords)-len(edges)+len(disk)==1
    slack=[dot(vector(f.normal),tuple(b-a for a,b in zip(p,coords[f.ring[0]])))
           for f in disk for v,p in coords.items() if v not in f.ring]
    return dict(vertices=len(coords),edges=len(edges),strict_tests=len(slack),
                strictly_supporting=all(REAL.gt(x,0) for x in slack),
                lengths={f'{u}-{v}':exact_expression(lengths[i]) for (u,v),i in edges.items()})


def main():
    data=load(OUT/'parquet-smallz-4444-growth-1024.json.gz')
    specs={r['belt']:r for r in load(OUT/'parquet-c5-z-roots.json.gz')['all_four_angular']}
    out={}
    with ctx.workprec(192):
        for b,i in [(84,399),(78,3)]:
            gr=next(q for q in data['belts'] if q['belt']==b)
            r=next(l for l in gr['layers'] if l['orbit']==i)
            p,c=[tuple(map(tuple,r[k])) for k in ('edge_words','corner_words')]
            ring=tuple(map(tuple,specs[b]['sectors']))
            e,_=point(ring,'Div(-1, 2)')
            fs=encode(first_disk(dict(edge_words=p,corner_words=c),frames(ring,e),FACE))
            md=metric(fs)
            walk=search(fs,ring)
            out[f'{b}.{i}']=dict(metric=md,walk=walk,first_faces=len(fs),rim=r['rim'])
            print(b,i,md['strictly_supporting'],walk['stats'],flush=True)
    save(OUT/'parquet-smallz-4444-sections.json.gz',out)

if __name__=='__main__':main()
