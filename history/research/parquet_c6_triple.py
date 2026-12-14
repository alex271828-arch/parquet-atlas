"""Fold and whole-layer census of the uniform three-triangle hexagon belt."""
from functools import partial
from flint import ctx
from parquet_c8_triple import isolate,Q,T,Z,c,s,REAL,boundary_transfer,_frames,fold_id,encode,first_disk
from parquet_c8_triple_exceptional import root_test
from parquet_c16_direct_caps import pivot
from parquet_c20_collar import code
from parquet_rim10_realization import certify_realization
from parquet_sixty_43343_interval import IntervalSurface
from parquet_z_skew_closures import traverse
from parquet_z_3344_paired_anchors import save,load
from parquet_z_trivalent_totals import OUT

BASE=(6,)*6
LABELS=(3,4,5,6)
WORDS={(k,)*k for k in LABELS}|{w[j:]+w[:j] for w in (Z,(3,6,3,6)) for j in range(4)}

def census():
    d=isolate(6,LABELS)
    save(OUT/'parquet-c6-triple-folds.json',d)
    rows=[]
    for i,r in enumerate(d['local'],1):
        if any(r['far']):
            assert not r['pairs'] and len([p for p in r['far'] if p])==1
            allowed=next(p for p in r['far'] if p)
            # All six corner panels must have a far 6, on only three basal
            # panels. A triangle can supply just one. Thus all three must
            # be Z with a trivalent upper corner, or no solution is possible.
            status='covered Z' if any(a[0]=='Z' for a in allowed) else 'insufficient far sixes'
            assert all(a[0]=='T' and {a[1],a[2]}=={3,6} or a==('Z',6,3,5) for a in allowed)
            row=dict(status=status)
        else:
            row=root_test(r,n=6)
            row['status']='rim tested'
        row['root']=i
        rows.append(row)
    return rows

def symmetric():
    x=-s(12)/((1-c(12))*REAL(3).sqrt())
    assert boundary_transfer(6,Q,x)==x
    return x

def start(letters):
    x=symmetric()
    fr=_frames((Q,)*6,(fold_id(x),)*6,BASE)
    return encode(first_disk(dict(edge_words=tuple(T if l=='T' else Z for l in letters),corner_words=(T,)*6),fr,BASE))

def terminal(letters):
    root=start(letters)
    rule=partial(pivot,words=WORDS)
    models,stats=traverse(root,False,IntervalSurface,pivot_rule=rule)
    reverse,rev=traverse(root,True,IntervalSurface,pivot_rule=rule)
    assert models.keys()==reverse.keys()
    data={}
    for k,facets in models.items():
        metric=certify_realization(facets)
        assert metric['status'] in ('realized','infeasible')
        faces=[(f.ring,f.word) for f in facets]
        assert code(faces)==k
        data[k]=dict(**metric,faces=faces)
    return dict(models=data,forward=stats,reverse=rev)

if __name__=='__main__':
    from sys import argv
    with ctx.workprec(256):
        if len(argv)==1:
            results=census()
            save(OUT/'parquet-c6-triple-rims.json.gz',results)
            print([(q['root'],q.get('survivors',q['status'])) for q in results if q.get('survivors') or 'survivors' not in q])
        else:
            letters=argv[1];out=terminal(letters)
            save(OUT/f'parquet-c6-triple-{letters}.json.gz',out);print(letters,out['forward'],len(out['models']))
