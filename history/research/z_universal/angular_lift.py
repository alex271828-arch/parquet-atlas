"""Develop candidate angular bases over the whole five-word alphabet.

The only input is the file of reduced maps. No existing polyhedron list
is consulted. Every successful type must contract back to its source.
"""
import argparse
from collections import Counter
import csv
import json
from multiprocessing import get_context
from pathlib import Path
import os, shlex, subprocess
from tempfile import TemporaryDirectory
import angular as a
from angular import CoreTopology, load_maps, dump_maps, summary, has_z, base, matrix, feasible

def classify(t):
    if has_z(t):return 'Z'
    if 5 in t.label:return '5'
    if 6 in t.label:return 'A'
    if 4 in t.label:return '4'
    return '3'

def try_expand(c):
    try:
        return a.expand(c)
    except (ValueError,ArithmeticError,AssertionError,StopIteration) as exc:
        return repr(exc)

def develop(folder,out,workers):
    a.phase.install()
    a.whole_alphabet=True
    inputs=sorted(load_maps(folder/'bases.json.gz'))
    with TemporaryDirectory() as tmp:
        a.cache=a.StarCache()
        a.binary=Path(tmp)/'links'
        subprocess.run([*shlex.split(os.environ.get('CXX','c++')),'-std=c++20','-O3',
              '-DZ_LINK_DEPTH=200',a.GROWTH/'link_boxes.cpp','-o',a.binary],check=True)
        with get_context('fork').Pool(workers) as pool:
            trials=set()
            for cs in pool.imap_unordered(a.invert,inputs):
                trials.update(cs)
            print(len(inputs),'prospective bases',len(trials),'candidate cores',flush=True)
            tests=Counter()
            survivors=[]
            for c,s in zip(sorted(trials),pool.imap(a.preliminary,sorted(trials),chunksize=5),strict=True):
                tests[s]+=1
                if s=='possible':survivors.append(c)
            print(tests,flush=True)
            parent={}
            children={}
            undecided={}
            for c,qs in zip(survivors,pool.imap(try_expand,survivors,chunksize=1),strict=True):
                if isinstance(qs,str):
                    undecided[c]=qs
                    print('unresolved',qs,Counter(''.join(str(c[d][0])for d in f) for f in CoreTopology(c).faces),flush=True)
                    continue
                if qs is None:tests['fan excluded']+=1
                elif not qs:tests['no compatible opening']+=1
                else:
                    assert children.keys().isdisjoint(qs)
                    parent[c]=base(c)
                    children.update(dict.fromkeys(qs,c))
    out.mkdir(exist_ok=True,parents=True)
    dump_maps(out/'undecided.json.gz',undecided)
    bases=set(parent.values())
    assert bases<=set(inputs)
    dump_maps(out/'bases.json.gz',bases)
    dump_maps(out/'cores.json.gz',parent)
    dump_maps(out/'types.json.gz',children)
    dump_maps(out/'unused.json.gz',set(inputs)-bases)
    bc={b:i for i,b in enumerate(sorted(bases))}
    cc={c:i for i,c in enumerate(sorted(parent))}
    sets={'Z':set(),'no-Z':set()}
    counts=Counter()
    with (out/'ancestry.tsv').open('w') as f:
        rows=csv.writer(f,delimiter='\t',lineterminator='\n')
        rows.writerow(['type','core','base','first_word'])
        for i,q in enumerate(sorted(children)):
            c=children[q]
            tag=classify(CoreTopology(q))
            sets['Z' if tag=='Z' else 'no-Z'].add(q)
            counts[tag]+=1
            rows.writerow([i,cc[c],bc[parent[c]],tag])
    summary(out/'development.json',dict(candidates=len(inputs),tests=tests,unresolved=len(undecided),
         bases=len(bases),cores=len(parent),types=len(children),by_word_including_standards=counts))
    for tag,types in sets.items():
        cores={children[q] for q in types}
        bs={parent[c] for c in cores}
        sub=out/tag
        sub.mkdir(exist_ok=True)
        dump_maps(sub/'types.json.gz', types)
        dump_maps(sub/'cores.json.gz', cores)
        dump_maps(sub/'bases.json.gz', bs)
        summary(sub/'summary.json',dict(bases=len(bs),cores=len(cores),types=len(types)))

    if undecided:raise RuntimeError(f'{len(undecided)} undecided core certificates')

if __name__=='__main__':
    if not __debug__:raise ValueError('enable assertions')
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('input',type=Path)
    p.add_argument('out',type=Path)
    p.add_argument('--workers',type=int,default=6)
    args=p.parse_args()
    develop(args.input,args.out,args.workers)
