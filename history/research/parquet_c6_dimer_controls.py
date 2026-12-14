"""Recover the hexagon folds independently from angles in closed control maps."""
from collections import defaultdict, Counter
from functools import cache
from flint import ctx
from parquet_c6_archive import BASE, canonical, physical_fans
from parquet_gj_angle_checks import fold_cosine
from parquet_hp_window import boundary_transfer
from parquet_hp_outer import ball
from parquet_layer_links import fold_id,fold_cosine as decode
from parquet_rim10_realization import exact_expression
from parquet_z_3344_paired_anchors import load,save
from parquet_z_trivalent_totals import OUT

def edge(u,v):return (u,v) if u<v else (v,u)

@cache
def quad(k,p,i):
    return fold_id(boundary_transfer(k,p,decode(i)))


def recover(fs):
    stars=defaultdict(dict)
    for ring,word in fs:
        for j,v in enumerate(ring):
            a,b=ring[j-1],ring[(j+1)%len(ring)]
            for i,u in ((a,b),(b,a)):
                stars[v].setdefault(i,[]).append((u,word[j]))
    ordered=[]
    for v,nb in stars.items():
        u=next(iter(nb));last=None;dirs=[];labels=[]
        for _ in nb:
            dirs.append(edge(v,u))
            w,lab=next(s for s in nb[u] if s[0]!=last)
            last,u=u,w;labels.append(lab)
        assert edge(v,u)==dirs[0] and len(set(dirs))==len(dirs)
        ordered.append((dirs,tuple(labels)))
    folds={}
    def put(e,h):
        assert folds.get(e,h)==h
        folds[e]=h
    for es,w in ordered:
        if len(w)==3:
            for j,e in enumerate(es):
                put(e,fold_id(fold_cosine(w[j-1],w[j],w[(j+1)%3])))
    count=-1
    while count!=len(folds):
        count=len(folds)
        for es,w in ordered:
            if len(w)!=4 or not any(e in folds for e in es) or all(e in folds for e in es):continue
            j=next(i for i,e in enumerate(es) if e in folds)
            for _ in es:
                # The selected sector lies between rays j and j+1.
                fan=(w[j-1],w[j-2],w[(j+1)%4])
                put(es[(j+1)%4],quad(w[j],fan,folds[es[j]]))
                j=(j+1)%4
    return folds


def run():
    import gzip,json
    rows=defaultdict(Counter);unknown=Counter()
    for line in gzip.open(OUT/'parquet-pass-6-maps.jsonl.gz','rt'):
        m=json.loads(line);fs=m['faces']
        wanted=[(i,b) for i,b in m['hexagon_marks'] if b in ('Q102','Q128')]
        if not wanted:continue
        folds=recover(fs)
        for i,b in wanted:
            ring=fs[i][0]
            joined={}
            for f,w in fs:
                if len(w) in (4,5) and len(set(w))==1:
                    for j,v in enumerate(f):joined[edge(v,f[j-1])]=w[0]
            x={folds[key] for j,v in enumerate(ring) if (key:=edge(v,ring[j-1])) in folds and key not in joined}
            if not x:unknown[b]+=1;continue
            assert len(x)==1
            rows[b][exact_expression(decode(x.pop()))]+=1
    return dict(known={k:dict(v) for k,v in rows.items()},not_locally_determined=unknown)


if __name__=='__main__':
    with ctx.workprec(224):z=run()
    save(OUT/'parquet-c6-dimer-control-folds.json',z)
    print(z)
