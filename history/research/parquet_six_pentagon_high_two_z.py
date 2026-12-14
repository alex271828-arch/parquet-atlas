"""Rooted collars of exactly two trapezoids sharing their long bases.

For the original unit edge directions assign length two to their common
long edge and one everywhere else. Every face closes with these lengths.
Integration gives a convex parallel polytope with unchanged normal fan.
Verify weak supporting halfspaces of every known face against the
integrated vertices using outward intervals. Rim occurrences may coincide.
"""
from collections import Counter
from fractions import Fraction
from functools import cache
import argparse
import json
from pathlib import Path

from flint import arb, ctx
from parquet_six_pentagon_high_balance import LABEL, ROOT, ZID
from parquet_six_pentagon_high_collars import solve
from parquet_six_pentagon_high_rims import bits
from parquet_small_z_shared_stars import WORDS_SORT
from parquet_small_z_3355_22_spokes import coords
from parquet_small_z_4444_batch_rims import covers
from parquet_small_z_4455_polar import normals
from parquet_small_z_4455_search import read
from parquet_small_z_five_growth import basal_cosines
from parquet_small_z_short_chain import patch
from parquet_layer_links import dot
from pp60_exhaust.flowers_archive import FINISH

OUT=ROOT/'output'


def regime(word):
    slots=[i for i,k in enumerate(map(int,word)) if k in ZID]
    if not slots:return 'disjoint'
    if slots==[2] and WORDS_SORT[int(word[2])][:2]==(3,3):return 'long--long'
    return 'excluded'


def sub(a,b):
    return tuple(s-t for s,t in zip(a,b))


@cache
def fr_at(k,r,box):
    if len(box)==1:
        (i,n),=box
        cover=covers()[k]
        assert cover.ring==r
        e=tuple(a.union(b) for a,b in zip(cover.endpoint(Fraction(i,n)),cover.endpoint(Fraction(i+1,n))))
    else:
        e=basal_cosines(r,box)
        if e is None:return None
    return normals(r,e)


def supports(fr,fs):
    if fr is None:return False
    assert len(fr)==len(fs)
    points={fs[0][0][0]:(arb(0),)*3}
    long_edge=frozenset(fs[0][0][2:4])
    for frame,(vs,w) in zip(fr,fs):
        assert vs[0] in points
        ds=coords(frame,w)
        for i,a in enumerate(vs):
            b=vs[(i+1)%len(vs)]
            length=2 if frozenset((a,b))==long_edge else 1
            v=tuple(x+length*d for x,d in zip(points[a],ds[i]))
            if b in points:
                if not all(x.overlaps(y) for x,y in zip(v,points[b])):return False
                v=tuple(x.intersection(y) for x,y in zip(v,points[b]))
            points[b]=v
    for (n,_),(vs,_) in zip(fr,fs):
        if any(dot(n,sub(x,points[vs[0]]))>0 for a,x in points.items() if a not in vs):
            return False
    return True


def run(n,depth):
    ctx.prec=144
    raw=read(OUT/FINISH)['frontier']
    census=read(OUT/'parquet-small-z-census.json.gz')['belts']
    mesh=read(OUT/'parquet-small-z-new-second.json.gz')['belts']
    rings={k:tuple(map(tuple,census[k]['ring'])) for k in raw}
    rows=json.loads((OUT/'parquet-pass-5.json').read_text())['belts']
    words_by_mode={t:{(rings[k],w) for k,ws in raw.items() for w,m in ws.items() if m and regime(w)==t}
                   for t in ('disjoint','long--long')}
    result={'n':n,'depth':depth,'root_counts':{},'long_base_metric':{}}
    for reg,allowed in words_by_mode.items():
        if n is None:kept=allowed
        else:kept,_,_,_=solve(n,rows,allowed)
        result['root_counts'][reg]={'input':len(allowed),'compatible':len(kept)}
        if reg=='disjoint':continue
        for k,ws in raw.items():
            r=rings[k]
            for w,m in ws.items():
                if (r,w) not in kept:continue
                fs=patch(r,w)
                def test(box,left):
                    if not supports(fr_at(k,r,box),fs):return False
                    if not left:return True
                    dim=min(range(len(box)),key=lambda j:box[j][1])
                    i,b=box[dim]
                    return any(test(box[:dim]+((2*i+v,b*2),)+box[dim+1:],left-1) for v in (0,1))
                ids=bits(m)
                result['long_base_metric'][k+'/'+w]=next((j for j in ids if test(
                    ((j,1024),) if k.startswith('4444.') else tuple(map(tuple,mesh[k]['boxes'][j])),depth)),None)
    return result


if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--vertices',type=int)
    ap.add_argument('--depth',type=int,default=0)
    ap.add_argument('--output',type=Path)
    a=ap.parse_args()
    report=run(a.vertices,a.depth)
    if a.output:a.output.write_text(json.dumps(report,indent=2)+'\n')
    print(report['root_counts'],Counter(i is not None for i in report['long_base_metric'].values()))
