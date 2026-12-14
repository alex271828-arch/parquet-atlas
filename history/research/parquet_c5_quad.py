"""Isolated cyclic folds and whole-rim tests at five quadrivalent pentagon corners."""
from collections import Counter
from fractions import Fraction
from itertools import product
from math import prod

from flint import arb, ctx

from parquet_belt_symmetry import belt_symmetries
from parquet_c20_belts import oriented_stars, closed_rings, representatives
from parquet_c6_quad_rims import cut_words, cyclic_choices
from parquet_face_domains import get_catalogue
from parquet_hp_outer import spokes
from parquet_layer_belts import layer_word_domains
from parquet_sixty_44444_belts import compare, end, reverse, composite, strict_eval
from parquet_sixty_44444_intervals import transfer
from parquet_z_3344_paired_anchors import save,load
from parquet_z_4444_isolated_rim import rim_types
from parquet_z_trivalent import RETIRED
from parquet_z_trivalent_totals import OUT

SEED=(5,)*5
LABELS=(3,4,5,6)
CAT=get_catalogue(RETIRED|{(n,)*n for n in (6,8,10,12,16,20)})
WORDS=tuple(sorted({w for k in LABELS for w in CAT.corner_words(k)}))
ADJACENT={w[:2] for w in WORDS}
FANS=tuple(s for s in oriented_stars(5,LABELS) if len(s)==3)
BASE=OUT/'parquet-c5-quad.json.gz'


def candidate(ring):
    path=tuple((5,s) for s in ring)
    for j,c in enumerate(path):
        walk=path[j:]+path[:j]
        for k,expected in ((0,1),(1,-1)):
            p=end(c,k)
            value=compare(composite(walk,p),p)
            if value!=expected:return None,(j,k,value)
    return path,None


def box(path):
    den=1<<65
    lo,hi=-den,den
    while hi-lo>2:
        k=(lo+hi)//2;p=('rat',k,den)
        s=compare(composite(path,p),p)
        if s<0:hi=k
        elif s>0:lo=k
        else:
            lo,hi=k-1,k+1
            break
    vals=[]
    for q,sign in ((lo,1),(hi,-1)):
        p=('rat',q,den)
        assert compare(strict_eval(path,p),p)==sign
        x=arb(q)/den;v=(x,(1-x*x).sqrt());tmp=[]
        for c in path:
            v=transfer(*c,v);tmp.append(v[0])
        assert tmp[-1]>x if sign==1 else tmp[-1]<x
        vals.append(tmp[:-1]+[x])
    return (lo,hi,den),[a.union(b) for a,b in zip(*vals)]


def local_layers(ring,edges):
    sectors=[h for j,s in enumerate(ring) for h in spokes(5,s,edges[j-1],edges[j])]
    es,bs=layer_word_domains(ring,CAT)
    rows=[[(b,e,c,cut_words(e,b,c,i,5)) for b,e,c in product(bs[i],es[i],bs[(i+1)%5])]
          for i in range(5)]
    for flag in (0,-1):
        e,b=(tuple(v[flag] for v in sides) for sides in (es,bs))
        assert sum((cut_words(e[i],b[i],b[(i+1)%5],i,5) for i in range(5)),())==tuple(rim_types(e,b))
    return cyclic_choices(rows,belt_symmetries(SEED,ring),sectors,WORDS,LABELS,ADJACENT,True)


def check(job):
    i,ring=job
    with ctx.workprec(192):
        path,why=candidate(ring)
        if why:return dict(belt=i,ring=ring,reason=why)
        br,edges=box(path)
        layers=local_layers(ring,edges)
        return dict(belt=i,ring=ring,bracket=br,layers=layers)


def run(workers):
    from multiprocessing import Pool
    raw={a:tuple(b for b in FANS if (a[-1],b[0]) in ADJACENT) for a in FANS}
    def match(a,b):
        l=(5,a[::-1]);r=(5,b)
        return compare(end(l,0),end(r,1))<0 and compare(end(r,0),end(l,1))<0
    adj={a:tuple(b for b in cs if match(a,b)) for a,cs in raw.items()}
    counts=[]
    for graph in (raw,adj):
        indexed=closed_rings(graph,5)
        rings=representatives(indexed)
        counts.append((len(indexed),len(rings)))
    print('raw/local:',counts,flush=True)
    with Pool(workers,maxtasksperchild=50) as pool:
        out=list(pool.imap(check,enumerate(rings,1),chunksize=3))
    save(BASE,dict(raw=counts[0],local=counts[1],rows=out))
    positive=[r for r in out if r.get('layers')]
    print('cyclic, positive rings, layers:',sum('bracket' in r for r in out),len(positive),sum(len(r['layers']) for r in positive))
if __name__=='__main__':
    import sys
    run(int(sys.argv[1]))
