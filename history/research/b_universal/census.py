"""Disjoint stages. Derive control bases, reconstruct without any recipes,
then compare full map codes. 'generate' reads only the supplied base maps.
Run each stage in a separate process. Assertions must remain enabled.
"""
import argparse
from collections import Counter
from itertools import combinations,product
from multiprocessing import get_context
from pathlib import Path
from time import monotonic
import gzip, json

import wheels, bevels
from wheels import CoreTopology, OUT
from fusion import fuse
from fold_test import valid
from length_test import phase,marks,verdict
from parquet_pass_b_saturated_parents import unsaturate

def dump_maps(path,maps):
    data=json.dumps(sorted(maps),separators=(',',':')).encode()
    path.write_bytes(gzip.compress(data,mtime=0))

def load_maps(path):
    raw=json.loads(gzip.decompress(path.read_bytes()))
    maps={tuple(map(tuple,m)) for m in raw}
    assert len(raw)==len(maps)
    return maps

def summary(path,table):
    data=json.dumps(table,indent=2,sort_keys=True)
    path.write_text(data+'\n')
    print(data,flush=True)

def group(c):
    top=max(a for a,_,_ in c)
    return 'C'+str(top) if top>6 else ('small with P' if any(a==5 for a,_,_ in c) else 'small without P')

def count(codes):
    return {'total':len(codes),'by_faces':Counter(map(group,codes))}

def peel(c):
    return wheels.reduce(c)[0]

def derive(folder,pool):
    source=set(wheels.controls())
    fused=set(pool.imap_unordered(fuse,source,chunksize=15))
    middle=set(pool.imap_unordered(peel,fused,chunksize=15))
    base={bevels.suppress(c) for c in middle}
    assert all(not wheels.wheels(CoreTopology(c)) and fuse(c)==c and bevels.suppress(c)==c for c in base)
    assert middle<=set.union(*(bevels.variants(b) for b in base))
    dump_maps(folder/'bases.json.gz',base)
    summary(folder/'derive.json',dict(status='from archived ordinary cores',ordinary=count(source),
            fused=count(fused),after_wheels=count(middle),bases=count(base)))

def restore(b):
    t=CoreTopology(b)
    pairs=[]
    for s in t.stars:
        if len(s)==4:
            choices=[(s[i],s[i+2]) for i in range(2) if t.label[s[i]]==t.label[s[i+2]]==3
                     and t.label[s[i-1]]==t.label[s[i+1]] in (3,4)]
            if choices:pairs.append([None]+choices)
    cands=set()
    trials=0
    for selection in product(*pairs):
        u=unsaturate(b,[p for p in selection if p])
        r=wheels.tips(CoreTopology(u)) if pairs else wheels.tips(t)
        for size in range(len(r)+1):
            for subset in combinations(r,size):
                cands.add(wheels.restore(u,subset))
                trials+=1
    return trials,cands

def classify(c):
    t=CoreTopology(c)
    choices=marks(t)
    if not choices: return 'no possible B'
    if not valid(t): return 'fold conflict'
    return verdict(t,choices)

def generate(bases,folder,pool):
    base=load_maps(bases)
    mid=set.union(*(bevels.variants(b) for b in base))
    choices=set()
    n=0
    for trials,found in pool.imap_unordered(restore,sorted(mid),chunksize=3):
        n+=trials
        choices.update(found)
    stats=Counter()
    kept=set()
    ordered=sorted(choices)
    for c,result in zip(ordered,pool.imap(classify,ordered,chunksize=8)):
        stats[result]+=1
        if result=='kept':kept.add(c)
    assert sum(stats.values())==len(ordered)
    dump_maps(folder/'survivors.json.gz',kept)
    summary(folder/'generate.json',dict(status='necessary tests from supplied bases only',
            bases=count(base),with_bevels=count(mid),raw_choices=n,distinct_choices=count(choices),
            verdicts=stats,survivors=count(kept)))

def compare(folder):
    source=set(wheels.controls())
    kept=load_maps(folder/'survivors.json.gz')
    summary(folder/'compare.json',dict(source=len(source),generated=len(kept),
            missing=len(source-kept),extra=len(kept-source),equal_full_codes=source==kept))
    if source!=kept:raise RuntimeError('sets differ')

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('action',choices=('derive','generate','compare'))
    parser.add_argument('--out',type=Path,default=OUT)
    parser.add_argument('--bases',type=Path)
    parser.add_argument('--workers',type=int,default=4)
    args=parser.parse_args()
    if not __debug__:raise RuntimeError('enable assertions')
    args.out.mkdir(parents=True,exist_ok=True)
    start=monotonic()
    if args.action=='compare':
        compare(args.out)
    else:
        if args.action=='generate':phase.install()
        with get_context('fork').Pool(args.workers) as pool:
            if args.action=='derive':derive(args.out,pool)
            else:generate(args.bases or args.out/'bases.json.gz',args.out,pool)
    print('Wall seconds',round(monotonic()-start,2))
