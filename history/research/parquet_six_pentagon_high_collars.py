"""Find vertex-star transitions admitting complete P, Z and ordinary face collars.

Use the closed-row propagation from pp60_exhaust/collar_csp.py, with the
six-pentagon residual allocation in place of the order-60 vertex stars.
Every transition also has to appear in a complete row of the opposite face.
Optional extra input limits which Z words may occur at this order.
"""
from collections import defaultdict
from functools import cache
import argparse
import json
from parquet_six_pentagon_high_balance import ROOT, types, vertex_loss
from parquet_host_frontier import dependencies
from pp60_exhaust.collar_csp import WORDS, NEXT, rot, z_stations, z_rows, mirror, orientations, supported_layers


def solve(n,rows,allowed,domains=None):
    stars,rings,eligible=types(42-n,rows,allowed) if domains is None else domains
    st=sorted({rot(t,i) for s in stars for t in (s,mirror(s)) for i in range(len(s))})
    idx={s:i for i,s in enumerate(st)}
    plus=[idx[rot(s,1)] for s in st]
    minus=[idx[rot(s,-1)] for s in st]
    wordgroups={w:tuple(i for i,s in enumerate(st) if s[0]==w) for w in range(9)}
    offered={(i,j) for i,s in enumerate(st) for j in wordgroups[NEXT[s[0]]]
             if NEXT[st[j][-1]]==s[1] and vertex_loss(s)+vertex_loss(st[j])<=42-n}
    zs=defaultdict(set)
    for (ring,code) in eligible:
        for row in z_rows(z_stations(ring,code)):
            if all(s in idx for s in row):zs[tuple(idx[s] for s in row)].add((ring,code))
    pg=defaultdict(list)
    for s in wordgroups[5]:pg[tuple(WORDS[q][0] for q in st[s][1:])].append(s)
    pg={k:tuple(v) for k,v in pg.items()}
    groups=list(tuple(wordgroups[WORDS.index(rot(WORDS[w],j))] for j in range(len(WORDS[w]))) for w in (0,4,2))
    # Taking minima over rotations and reflections together loses one of the
    # two orientations for asymmetric rings; include both readings explicitly.
    for r in {min(rot(q,i) for i in range(5)) for ring in rings.values()
              for q in orientations(tuple(tuple(reversed(s)) for s in ring))}:
        groups.append(tuple(pg.get(s,()) for s in r))
    hist=[]
    while True:
        allowed_pairs={(i,j) for i,j in offered if (minus[j],plus[i]) in offered}
        zs={row:keys for row,keys in zs.items() if all((i,row[(k+1)%4]) in allowed_pairs for k,i in enumerate(row))}
        new={(i,row[(k+1)%4]) for row in zs for k,i in enumerate(row)}
        adj=defaultdict(set)
        for i,j in allowed_pairs:adj[i].add(j)
        @cache
        def arc(a,b):
            bb=set(b)
            return {i:adj[i]&bb for i in a if adj[i]&bb}
        for g in groups:
            if not all(g):continue
            for a in supported_layers([arc(x,g[(j+1)%len(g)]) for j,x in enumerate(g)]):new.update(a)
        arc.cache_clear()
        hist.append((len(new),len(zs)))
        if new==offered:break
        assert new<=offered
        offered=new
    return set().union(*zs.values()),hist,st,offered


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('n',type=int,default=42,nargs='?')
    args=p.parse_args()
    rows=json.loads((ROOT/'output/parquet-pass-5.json').read_text())['belts']
    allowed,_,_=dependencies()
    kept,hist,st,pairs=solve(args.n,rows,allowed)
    print('remaining',len(kept),'from',len(allowed),'station transitions',hist,flush=True)
