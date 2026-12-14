"""Excise and refill the two decagonal sections on the free quadrivalent pentagon rims."""
from collections import Counter
from functools import cache
from flint import ctx
from parquet_c5_quad_growth import WORDS,BASE,OUT,SEED,load,save,frames,IntervalSurface,pivot,encode,first_disk,code,ROOT
from parquet_c10_lookup import records,decode
from parquet_c10_belts import window,advance
from parquet_c10_witnesses import physical_fans
from parquet_f_cap_witnesses import oriented_faces
from parquet_gj_angle_checks import c,s
from parquet_layer_links import dot,cross
from parquet_mixed_chains import REAL
from parquet_rim8_frames import neg
from parquet_rim10_search_links import vector
from parquet_rim10_search_topology import Facet,Invalid
from parquet_rim10_realization import exact_expression,intrinsic_system,positive_lengths,ImpossibleLengths
from parquet_z_3344_controls import single_clip
from parquet_z_five_skew import clipped_antiprism
from parquet_sixty_q27_exact_read import read_exact

DEC=(10,)*10
TRI=(3,)*3
SQUARE=(4,)*4
CAPFILE=OUT/'parquet-c5-quad-caps.json.gz'

def rim_cap(i):
    e,b=[tuple(map(tuple,part)) for part in load(BASE)['rows'][i-1]['layers'][0]]
    root=encode(first_disk(dict(edge_words=e,corner_words=b),frames(i),SEED))
    known,=load(ROOT/f'{i}.1.0.json.gz')['free']
    goal=[tuple(f[1]) for f in known]
    stack=[root]
    while stack:
        fs=stack.pop()
        if len(fs)>len(goal) or any(f.word!=w for f,w in zip(fs,goal)):continue
        try:sk=IntervalSurface(fs)
        except Invalid:continue
        plan=pivot(sk,False,words=WORDS)
        if plan is None:
            assert [f[1] for f in fs]==goal and len(fs)==len(goal)
            break
        edge,opts=plan
        stack.extend(sk.advance(edge,o) for o in opts)
    else:raise AssertionError('Free cap not reconstructed')
    nxt=dict(iter(sk.starts));assert len(nxt)==len(sk.starts)==10
    v=min(nxt);ring=[];walls=[];ds=[]
    normal=neg(vector(fs[0].normal))
    while v not in ring:
        ring.append(v);j,k=sk.halfedges[v,nxt[v]]
        ds.append(vector(k));walls.append(-dot(vector(fs[j].normal),normal));v=nxt[v]
    assert len(ring)==10 and v==ring[0]
    assert all(dot(d,normal)==0 and dot(ds[k-1],d)==-c(10) and dot(cross(ds[k-1],d),normal)==-s(10)
               for k,d in enumerate(ds))
    # Every off-rim vertex has a path strictly upwards from the section.
    above=set(ring)
    while True:
        more={w for v in above for d,w in sk.rays[v].items() if REAL.lt(dot(vector(d),normal),0)}
        if more<=above:break
        above|=more
    assert above==set(sk.rays) and all(walls[k]==walls[k%2] for k in range(10))
    return [(f.ring,f.word) for f in fs],ring,walls

def parents():
    path=OUT/'parquet-pass-10-maps.jsonl.gz'
    data=records(path);next(data)
    for row in data:
        if sum(row['belts'].values())!=1:continue
        fs,*_=decode(row['darts'])
        if all(tuple(w) in WORDS or tuple(w)==DEC for r,w in fs):
            yield row['key'],fs
    for fs in (single_clip(5),clipped_antiprism(10)[1]):
        if len([1 for r,w in fs if tuple(w)==DEC])==1:yield code(fs),fs

@cache
def hinges(r):
    if all(len(f)==3 for f in r):
        assert r==((3,3,3),)*10
        return (window(r[0]),)*10
    j=next(i for i,f in enumerate(r) if len(f)==2)
    x=window(r[j])[0];z=[None]*10
    for k in range(10):
        i=(j+k)%10;x=advance(r[i],x);assert x is not None
        z[i]=(x,x)
    return z

def glue(fs,j,disk,seam,phase):
    r=fs[j][0]; label={v:r[(i+phase)%10] for i,v in enumerate(seam)}
    fresh=max(max(vs) for vs,w in fs)+1
    for vs,w in disk:
        for v in vs:
            if v not in label:label[v]=fresh;fresh+=1
    return fs[:j]+fs[j+1:]+[(tuple(label[v] for v in vs),w) for vs,w in disk]

def run():
    models={};bad={};maybe={};stat=Counter()
    floor=list(parents())
    for i in (997,1005):
        disk,seam,walls=rim_cap(i)
        for k,fs in floor:
            (j,r),=list(physical_fans(fs,DEC))
            for phase in (0,1):
                bounds=hinges(r);stat[i,'tested']+=1
                sums=[(a+walls[(e-phase)%10],b+walls[(e-phase)%10],a!=b) for e,(a,b) in enumerate(bounds)]
                if any(REAL.le(b,0) for a,b,_ in sums):stat[i,'fold_reject']+=1;continue
                # Equality at the endpoint of an open four-link window is harmless.
                strict=all(REAL.gt(a,0) or a==0 and variable for a,b,variable in sums)
                child=glue(fs,j,disk,seam,phase);key=code(child)
                if key not in models and key not in bad:
                    oriented=oriented_faces([(tuple(v),tuple(w)) for v,w in child])
                    facets=[Facet(tuple(v),tuple(w),(),()) for v,w in oriented]
                    edges,rows=intrinsic_system(facets)
                    try:ls=positive_lengths(rows,len(edges))
                    except ImpossibleLengths as exc:
                        bad[key]=dict(boundary=key,positive_edge=exc.positive_edge,
                                      multipliers=[exact_expression(y) for y in exc.multipliers]);continue
                    if strict:models[key]=dict(faces=child,lengths=[exact_expression(x) for x in ls],sources=[])
                    else:maybe[key]=dict(faces=child,source=k);continue
                if key in models:models[key]['sources'].append([i,k,phase])
                stat[i,'strict']+=strict
    return dict(caps=[997,1005],parents=len(floor),counts={str(k):v for k,v in stat.items()},
                models=models,excluded=bad,unresolved=maybe)
if __name__=='__main__':
    with ctx.workprec(192):
        d=run();save(CAPFILE,d)
        print(d['counts'],d['parents'],len(d['models']),len(d['excluded']),len(d['unresolved']))
