"""Build the standalone, unmarked pass-10 catalogue; verify decoded maps and all belts."""
import argparse
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from functools import cache
import gzip
import json
import os
from parquet_c10_archive import OUT,read,small,later_4444,host,bits,rebuilt_core,add_seats
from parquet_c10_lookup import belt_dictionary,belt_counts,decode,digest
from parquet_rim10_search_topology import map_code

@cache
def ledger(): return read('parquet-pass-10-closures.json.gz')['models']

@cache
def header():
    counts=read('parquet-pass-10-closures.json.gz')['summary']
    records=read('parquet-pass-10.json')['belts']
    belts={r['id']:dict(sectors=r['sectors'],**counts['by_belt'][str(r['id'])]) for r in records if str(r['id']) in counts['by_belt']}
    return dict(format='Pass-10 angle-labelled dart maps v1',types=counts['unmarked_nonfamily'],physical_decagons=counts['physical_decagons'],
                families=counts['disjoint_structural_families'],belts=belts,encoding='Each subsequent UTF-8 JSON line is one unmarked type. Dart indices start at zero. A triple [k,n,t] gives angle (k-2)*pi/k at the origin, next dart n along the face, and opposite dart t. The face cycles follow n. Vertex cycles follow next(opposite). The key is SHA-256 of the Python repr of the tuple of integer triples in canonical order, minimized over root darts and both orientations.')

@cache
def indices():return belt_dictionary(header())

def entry(faces,wanted=None):
    ds=map_code(faces,None)
    k=digest(ds)
    if wanted is not None and k!=wanted:raise ValueError(f'Unexpected key {k}, wanted {wanted}')
    if k not in ledger():return None
    info=ledger()[k]
    fs,fc,_=decode(ds)
    # Recanonicalize the recovered unmarked polygon data in both orientations.
    assert map_code(fs,None)==ds
    assert belt_counts(ds,fc,indices())=={int(i):n for i,n in info['belts'].items()}
    return k,json.dumps(dict(key=k,family=info['family'],belts=info['belts'],darts=ds),separators=(',',':')).encode('ascii')

def ordinary(job):
    j,masks=job
    group,around,_,pairs=host()
    block=group['blocks'][j]
    result=[]
    for m in masks:
        core=rebuilt_core(around,set(block['collapsed']),{pairs[i] for i in bits(m)})
        row=entry(add_seats(core,block['whole_cupolas'],block['cut_cupolas']))
        assert row and read('parquet-c10-archive.json.gz')['models'][row[0]]['source']==['ordinary dodecahedral',j,m]
        result.append(row)
    return result

def extra():
    for k,src,fs in small():
        if src is not None and k in ledger():yield k,fs
    for k,_,fs in later_4444():
        if k in ledger():yield k,fs
    for file,field in [('parquet-c10-archive-inverse.json.gz',None),('parquet-c10-pv.json.gz','models'),
                       ('parquet-c10-antiprism-T.json','models'),('parquet-c10-residual-summary.json.gz','models'),
                       ('parquet-c10-antiprism-seats.json.gz','models')]:
        rows=read(file)
        if field:rows=rows[field]
        for k,row in rows.items():yield k,row['faces']
    for k,r in read('parquet-c10-pent.json')['rectangle_pentagon']['models'].items():yield k,r['faces']
    for r in read('parquet-c10-collar.json')['rectangle_belt']['models']:yield r['type'],r['faces']
    for r in read('parquet-c20-direct-caps.json')['rows']:
        if r['pair']==[3,4]:
            for v in r['realized'].values():yield None,v['faces']

def build(workers):
    blocks=host()[0]['blocks']
    jobs=[(i,b['bevel_masks'][j:j+128]) for i,b in enumerate(blocks) for j in range(0,len(b['bevel_masks']),128)]
    seen={}
    with ProcessPoolExecutor(workers) as pool:
        batches=pool.map(ordinary,jobs)
        for k,fs in extra():
            if k in seen:continue
            row=entry(fs,k)
            if row:seen[row[0]]=row[1]
        for pack in batches:
            for k,data in pack:
                assert k not in seen or seen[k]==data
                seen[k]=data
    assert seen.keys()==ledger().keys(),ledger().keys()-seen.keys()
    # Equal dart encodings yield the same deterministic key; each verified
    # distinct key therefore certifies a distinct canonical encoding.
    path=OUT/'parquet-pass-10-maps.jsonl.gz'
    temp=path.with_suffix('.building')
    with temp.open('wb') as output:
        with gzip.GzipFile(filename='',mode='wb',fileobj=output,mtime=0,compresslevel=5) as f:
            f.write(json.dumps(header(),separators=(',',':')).encode() + b'\n')
            for k in sorted(seen):f.write(seen[k]+b'\n')
    os.replace(temp,path)
    print(len(seen),path,path.stat().st_size,flush=True)

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Verification needs assertions')
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--workers',type=int,default=5)
    build(p.parse_args().workers)
