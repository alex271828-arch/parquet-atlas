"""Replay the second-layer census over all compatible first-layer quotient maps.

First run parquet_c5_h82_branch_first_rows.cpp and parquet_c5_h82_first_quotients.cpp.
The quotient file lists shape, typing, and the identifications along the initial rim.
The search counts rooted, arity-labelled layers; Q domains are carried jointly.
"""
import argparse
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor
import csv
from functools import lru_cache
from pathlib import Path
import os
import subprocess
import sys
import tempfile
import threading

from parquet_c5_h82_branch_sweep import parents


# Native words in the shared disk enumerator, in recorded face orientation.
NATIVE = ((6,6,3,3),(6,3,3,6),(3,3,6,6),(3,6,6,3),(3,6,3,6),(6,3,6,3),(5,)*5,(4,)*4,(3,)*3)
SLOTS = (8,4,2,3)
WORKER = threading.local()
PROCESSES = []


def first_words(typing):
    words = [SLOTS[int(c)] for c in typing]
    return (6, *words[::3], *(words[i] for i in range(15) if i % 3))


@lru_cache(None)
def disk(shape):
    cells = [shape[3*i:3*i+3] for i in range(5)]
    vs = [tuple(range(5))]
    left, middle, right = [0]*5, [0]*5, [0]*5
    fresh = iter(range(5,40))
    for i, (kind, _, _) in enumerate(cells):
        j = (i+1)%5
        right[i] = next(fresh)
        if kind == 'T':
            left[j] = right[i]
            vs.append((j,i,right[i]))
        else:
            left[j] = next(fresh)
            vs.append((j,i,right[i],left[j]))
        middle[i] = next(fresh)
    for i, (_, a, b) in enumerate(cells):
        for k, u, v in ((a,left[i],middle[i]),(b,middle[i],right[i])):
            vs.append((i,u,v) if k=='T' else (i,u,next(fresh),v))
    darts = {(a,b) for f in vs for a,b in zip(f,f[1:]+f[:1])}
    side = {b:a for a,b in darts if (b,a) not in darts}
    first = min(side); rim = [first]
    while side[rim[-1]] != first:
        rim.append(side[rim[-1]])
    return vs,rim


def quotient(shape,q):
    faces,rim = disk(shape)
    assert len(rim) == len(q)
    assign = {x:5+ord(c)-ord('a') for x,c in zip(rim,q)}
    fs = [tuple(assign.get(v,v) for v in f) for f in faces]
    last = {a:i for i,a in enumerate(q)}
    previous=[]
    for i,a in enumerate(q):
        previous.append(last[a]); last[a]=i
    seen=set(); holes=[]
    for i in range(len(q)):
        if i in seen: continue
        h=[]; j=i
        while j not in seen:
            seen.add(j); h.append(assign[rim[j]]); j=previous[(j+1)%len(rim)]
        assert j==i and len(h)>=2 and len(set(h))==len(h)
        if len(h)>2: holes.append(h)
    return fs,holes


def codes(fs, typing=None):
    darts = {(a,b):(i,k) for i,f in enumerate(fs) for k,(a,b) in enumerate(zip(f,f[1:]+f[:1]))}
    results=[]
    for pos in range(5):
        for sign in (1,-1):
            names={}; todo=[(0,pos)]; seen={0}; out=[]
            for i,start in todo:
                f=fs[i]; m=len(f); out.append(m)
                for j in range(m):
                    k=(start+sign*j)%m; a=f[k]; b=f[(k+sign)%m]; v=names.setdefault(a,len(names))
                    out.append(v if typing is None else 8*v+NATIVE[typing[i]][k])
                    d=darts.get((b,a) if sign==1 else (a,b))
                    if d and d[0] not in seen:
                        seen.add(d[0]); todo.append((d[0],(d[1]+int(sign<0))%len(fs[d[0]])))
            assert len(todo)==16
            results.append(tuple(out))
    return results


def seed_groups(records):
    grouped = defaultdict(lambda:defaultdict(set))
    with records.open() as data:
        for line in data:
            shape,typing,q=line.split()
            grouped[shape][q].add(first_words(typing))
    result={}
    for shape, parents_by_q in grouped.items():
        orbits={}
        raw,_=disk(shape); p_codes=codes(raw); parent_aut=p_codes.count(p_codes[0])
        for q,words in parents_by_q.items():
            fs,holes=quotient(shape,q); flags=codes(fs); key=min(flags)
            if key not in orbits:
                orbits[key]=[q,fs,holes,words,flags.count(flags[0]),0]
            rep=orbits[key]; rep[5]+=1
            assert len(words)==len(rep[3])
            if q!=rep[0]:
                # Check the whole set of supported angle decorations, up to D5.
                assert {min(codes(fs,w)) for w in words} == {min(codes(rep[1],w)) for w in rep[3]}
        assert all(aut*size==parent_aut for q,fs,holes,words,aut,size in orbits.values())
        result[shape]=list(orbits.values())
    return result


def initialize(exe):
    WORKER.process = subprocess.Popen([exe, '--batch'], stdin=subprocess.PIPE,
                                      stdout=subprocess.PIPE, text=True)
    PROCESSES.append(WORKER.process)


def visit(one):
    binary,shape,masks,seed,nodes,depth=one
    q,faces,holes,typings,group,_=seed
    with tempfile.TemporaryDirectory() as temp:
        p=Path(temp); env=os.environ.copy()
        env['H82_SEED_FILE']=str(p/'seed'); env['H82_FIRST_ROWS']=str(p/'rows')
        with (p/'seed').open('w') as f:
            print(16,file=f)
            for i,vs in enumerate(faces):
                domain=sum(1<<w for w in {t[i] for t in typings})
                print(len(vs),*vs,domain,file=f)
            print('holes',len(holes),file=f)
            for h in holes: print(len(h),*h,file=f)
        (p/'rows').write_text(''.join(' '.join(map(str,t))+'\n' for t in sorted(typings)))
        process=WORKER.process
        print(shape,masks,nodes,depth,env['H82_SEED_FILE'],env['H82_FIRST_ROWS'],file=process.stdin,flush=True)
        line=process.stdout.readline()
        if not line: raise RuntimeError(f'worker exited for {shape} {q}: {process.poll()}')
    stat=dict(w.split('=') for w in line.split())
    assert int(stat['group'])==group
    return shape,q,{k:int(v) for k,v in stat.items() if k!='elapsed'}


def main():
    a=argparse.ArgumentParser(description=__doc__)
    a.add_argument('binary',type=Path);a.add_argument('quotients',type=Path)
    a.add_argument('--nodes',type=int,default=5000);a.add_argument('--jobs',type=int,default=6)
    a.add_argument('--max-added',type=int,default=100);a.add_argument('--detail',type=Path)
    args=a.parse_args(); grouped=seed_groups(args.quotients)
    jobs=[]; stats=defaultdict(Counter); pairs=parents()
    for label,mask in pairs:
        shape=label.replace(' ','')
        for seed in grouped.get(shape,[]): jobs.append((str(args.binary.resolve()),shape,mask,seed,args.nodes,args.max_added))
    print(f'{len(jobs)} first-layer orbits for {len(grouped)} nonempty parents',file=sys.stderr,flush=True)
    detail=args.detail.open('w') if args.detail else None
    if detail: print('parent,first_rim_identifications,nodes,leaves,group,minimum_orbits,limited,cutoffs',file=detail)
    with ThreadPoolExecutor(args.jobs, initializer=initialize, initargs=(str(args.binary.resolve()),)) as pool:
        for i,(shape,q,r) in enumerate(pool.map(visit,jobs),1):
            row=stats[shape]; row['seeds']+=1;row.update({k:r[k] for k in ('nodes','leaves','open','minimum_orbits','gram_rejected','cutoffs','limited')});row['seeds_exhausted']+=not r['limited']
            if detail: print(shape,q,*(r[k] for k in ('nodes','leaves','group','minimum_orbits','limited','cutoffs')),sep=',',file=detail)
            if i%500==0: print(f'{i}/{len(jobs)} seeds',file=sys.stderr,flush=True)
    if detail: detail.close()
    for process in PROCESSES:
        process.stdin.close()
        if process.wait(): raise RuntimeError('batch worker failed')
    keys=['parent','first_layer_orbits','exhausted_first_layers','accepted_nodes','labelled_layers_seen','labelled_open_seen','orbits_at_least','exact_for_filters','partial_gram_rejections','node_limit_hits','depth_cut_prefixes','maximum_added_faces_in_scope']
    out=csv.writer(sys.stdout);out.writerow(keys)
    for label,_ in pairs:
        r=stats[label.replace(' ','')];out.writerow([label,r['seeds'],r['seeds_exhausted'],r['nodes'],r['leaves'],r['open'],r['minimum_orbits'],int(r['seeds']==r['seeds_exhausted']),r['gram_rejected'],r['limited'],r['cutoffs'],args.max_added if args.max_added<92 else 'unrestricted'])

if __name__=='__main__': main()
