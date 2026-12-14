"""Read the standalone pass-10 catalogue using Python's standard library.

python3 parquet_c10_lookup.py --catalogue parquet-pass-10-maps.jsonl.gz --summary
python3 parquet_c10_lookup.py --catalogue parquet-pass-10-maps.jsonl.gz --family PV
python3 parquet_c10_lookup.py --catalogue parquet-pass-10-maps.jsonl.gz --key a28d8228eb92
python3 parquet_c10_lookup.py --catalogue parquet-pass-10-maps.jsonl.gz --verify

A family query streams matching identifiers and their belt multiplicities.
A key (or unique prefix) returns vertex cycles, angle labels, and the original
canonical darts. A label k denotes the angle (k-2)π/k.
"""
import argparse
from collections import Counter
import gzip
from hashlib import sha256
import json
from pathlib import Path

def cycles(permutation):
    n=len(permutation)
    if sorted(permutation)!=list(range(n)):
        raise ValueError('Invalid permutation')
    done=set()
    out=[]
    for i in range(n):
        if i in done: continue
        row=[]; j=i
        while j not in done:
            done.add(j);row.append(j);j=permutation[j]
        if j!=i:raise ValueError('Broken permutation cycle')
        out.append(row)
    return out

def decode(darts):
    labels,following,twin=map(list,zip(*darts))
    n=len(labels)
    if any(t<0 or t>=n or t==i or twin[t]!=i for i,t in enumerate(twin)):
        raise ValueError('Invalid edge involution')
    around=[following[t] for t in twin]
    faces=cycles(following)
    vertices=cycles(around)
    if len(vertices)-n//2+len(faces)!=2:raise ValueError('Euler characteristic differs from 2')
    vid={d:v for v,ds in enumerate(vertices) for d in ds}
    result=[([vid[d] for d in f],[labels[d] for d in f]) for f in faces]
    if any(len(r)!=len(set(r)) for r,w in result):raise ValueError('A face boundary repeats a vertex')
    return result,faces,vertices

def belt_dictionary(header):
    result={}
    for index,item in header['belts'].items():
        r=list(map(tuple,item['sectors']))
        for i in range(10):
            for step in (-1,1):
                v=tuple(r[(i+j*step)%10][::step] for j in range(10))
                if result.setdefault(v,int(index))!=int(index):raise ValueError('Ambiguous belt dictionary')
    return result

def belt_counts(darts,face_cycles,belt_ids):
    hist=Counter()
    for ring in face_cycles:
        if len(ring)!=10 or any(darts[d][0]!=10 for d in ring):continue
        fans=[]
        for d in ring:
            cur=darts[darts[d][2]][1]; fan=[]
            while cur!=d:
                fan.append(darts[cur][0]);cur=darts[darts[cur][2]][1]
            fans.append(tuple(reversed(fan)))
        hist[belt_ids[tuple(fans)]]+=1
    return hist

def digest(darts):
    return sha256(repr(tuple(map(tuple,darts))).encode('ascii')).hexdigest()

def records(path):
    with gzip.open(path,'rt',encoding='utf-8') as f:
        yield from map(json.loads,f)

def show(args):
    stream=records(args.catalogue)
    header=next(stream)
    if args.summary:
        print(json.dumps(header,indent=2)); return
    if args.verify:
        lookup=belt_dictionary(header); members=set(); groups=Counter(); physical=Counter()
        for m in stream:
            key=m['key']; ds=m['darts']
            if key in members or digest(ds)!=key:raise ValueError(f'Identifier mismatch: {key}')
            members.add(key)
            _,fc,_=decode(ds)
            hist=belt_counts(ds,fc,lookup)
            if hist!={int(i):n for i,n in m['belts'].items()}:raise ValueError(f'Belt mismatch: {key}')
            groups[m['family']]+=1;physical.update(hist)
        if len(members)!=header['types'] or groups!=header['families'] or sum(physical.values())!=header['physical_decagons']:
            raise ValueError('Summary mismatch')
        if any(physical[int(i)]!=m['physical_decagons'] for i,m in header['belts'].items()):
            raise ValueError('Per-belt totals mismatch')
        print(f'Verified {len(members):,} distinct maps and {sum(physical.values()):,} physical decagons.')
        return
    if args.family is not None and args.family not in header['families']:
        raise SystemExit('Unknown family. Choices: '+', '.join(header['families']))
    hit=None
    for r in stream:
        if args.family is not None:
            if r['family']==args.family:
                print(json.dumps({k:r[k] for k in ('key','family','belts')},separators=(',',':')))
        elif r['key'].startswith(args.key):
            if hit is not None:raise SystemExit('Ambiguous identifier prefix')
            hit=r
            if len(args.key)==64:break
    if args.key is not None:
        if hit is None:raise SystemExit('No matching identifier')
        fs=decode(hit['darts'])[0]
        hit['faces']=[dict(vertices=r,angles=w) for r,w in fs]
        print(json.dumps(hit,indent=2))

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--catalogue',type=Path,default=Path(__file__).resolve().parents[1]/'output'/'parquet-pass-10-maps.jsonl.gz')
    g=p.add_mutually_exclusive_group(required=True)
    g.add_argument('--summary',action='store_true');g.add_argument('--family');g.add_argument('--key');g.add_argument('--verify',action='store_true')
    show(p.parse_args())
