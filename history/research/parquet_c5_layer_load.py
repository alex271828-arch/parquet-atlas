"""Burnside counts for the input to a whole-face first-layer enumeration."""
from collections import Counter
from math import prod
from parquet_c5_anchored import BUDGET,SEED,OUT,load,save
from parquet_belt_symmetry import belt_symmetries
from parquet_trivalent_panel_screen import flip_panel


def count(r):
    words={}
    for i,f in enumerate(r):
        words[i,-1]=BUDGET.edge_words(f[-1],r[(i+1)%5][0])
        for j,v in enumerate(f[1:-1]):words[i,j]=BUDGET.corner_words(v)
    group=belt_symmetries(SEED,r)
    def fixed(k,d):
        seen=set();n=1
        for v,ws in words.items():
            if v in seen:continue
            p=v;ways=list((w,w) for w in ws)
            while p not in seen:
                seen.add(p);i,j=p
                if j<0:
                    p=((k+i)%5 if d==1 else (k-i-1)%5,-1)
                    if d<0:ways=[(a,flip_panel(b)) for a,b in ways]
                else:
                    p=((k+d*i)%5,j if d==1 else len(r[i])-3-j)
                    if d<0:ways=[(a,b[:1]+b[:0:-1]) for a,b in ways]
                assert all(b in words[p] for a,b in ways)
            assert p==v
            n*=sum(a==b for a,b in ways)
        return n
    fix=[fixed(k,d) for k,d in group]
    raw=prod(map(len,words.values()))
    assert max(fix)==raw and sum(fix)%len(group)==0
    return dict(indexed=raw,unmarked_layer_orbits=sum(fix)//len(group),fixed=fix)


def run():
    angular=load(OUT/'parquet-pass-5.json')['belts']
    rows={k:count(tuple(map(tuple,a['fans']))) for k,a in angular.items()}
    assert rows['H82']['indexed']==2**25 and rows['H82']['unmarked_layer_orbits']==3359552
    assert sum(v['indexed'] for k,v in rows.items() if k.startswith('H'))==116000128
    save(OUT/'parquet-c5-layer-load.json.gz',rows)
    for tag in ('T','Q','F','U','H'):
        a=[v for k,v in rows.items() if k.startswith(tag)]
        print(tag,len(a),sum(v['indexed'] for v in a),sum(v['unmarked_layer_orbits'] for v in a))
if __name__=='__main__':run()
