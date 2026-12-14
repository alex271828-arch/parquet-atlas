"""Grow each bracelet at the isolated dimer fold using the forced second-layer sectors."""
from collections import Counter
from functools import cache
from flint import ctx
from parquet_c8_quad import D,SEED,WORDS,fold_id,_frames,first_disk,encode
from parquet_c8_dimer_square_pin import isolant
from parquet_layer_links import known_rays,extra_rays,dot
from parquet_rim10_search_topology import Invalid
from parquet_sixty_43343_interval import IntervalSurface
from parquet_sixty_single_quad_lazy import candidate,strict_convex
from parquet_octagon_rim import link_fold
from parquet_c8_anchored import trace
from parquet_z_3344_paired_anchors import save
from parquet_z_trivalent_totals import OUT

@cache
def forced(fan):
    add={3:3,4:6,6:4}
    labels=fan.labels
    assert labels in ((3,3,3),(3,6),(6,3),(4,3),(3,4))
    a,b=add[labels[-1]],add[labels[0]]
    rays=known_rays(labels,fan.folds)
    new=extra_rays(rays,dot(rays[0],rays[-1]),a,b)
    assert new is not None and strict_convex(rays+[new])
    full=labels+(a,b)
    return (a,link_fold(rays+[new],full,len(labels))),(b,link_fold(rays+[new],full,0))

def run(word):
    x,y,_=isolant()
    ring=(D,D[::-1])*4
    T=(3,3,3);Z=(3,3,6,6)
    words=tuple(w for c in word for w in ((4,)*4,T if c=='T' else Z))
    fr=_frames(ring,tuple(map(fold_id,(y,x)*4)),SEED)
    start=encode(first_disk(dict(edge_words=words,corner_words=(T,)*8),fr,SEED))
    first=IntervalSurface(start)
    targets={}
    for e,fan in first.starts.items():
        i,d=first.halfedges[e]
        a,h=forced(fan)[0];b,j=forced(first.ends[e])[1]
        assert h==j
        targets[i,d]=h,tuple(w for w in WORDS if w[:2]==(b,a))
    def grow(reverse):
        stack=[start];stats=Counter();allmaps={}
        while stack:
            fs=stack.pop();stats['visited']+=1
            try: skin=IntervalSurface(fs)
            except Invalid:
                stats['invalid']+=1;continue
            choices=[]
            for edge in skin.starts:
                key=skin.halfedges[edge]
                if key in targets:
                    h,ws=targets[key];choices.append((len(ws),edge,h,ws))
            if choices:
                if reverse:choices.reverse()
                _,e,h,ws=min(choices,key=lambda v:v[0])
                for w in ws:
                    option=candidate(skin,e,h,w)
                    if option:
                        stack.append(skin.advance(e,option))
            else:
                stats['completed_rim']+=1
                result,models,free=trace(fs,reverse,2500)
                assert not result['pending'] and not free
                stats.update({'outer_'+k:v for k,v in result.items()})
                allmaps.update(models)
        return stats,allmaps
    a,m=grow(False);b,n=grow(True)
    assert m.keys()==n.keys()
    return dict(word=word,forward=a,reverse=b,models=m)

if __name__=='__main__':
    from sys import argv
    w=argv[1]
    with ctx.workprec(192): d=run(w)
    save(OUT/f'parquet-c8-dimer-grown-{w}.json.gz',d)
    print(w,d['forward'],len(d['models']),flush=True)
