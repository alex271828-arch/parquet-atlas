"""Recover a fold from an odd marked face of degree-four stars and replay the map.

Uses only a marked map and its angles. Input is the bundled reference archive.
The bisection and the reported residuals use floating point.
"""
from collections import Counter
import gzip
import json
import math
from pathlib import Path
import sys
import zipfile

ARCHIVE = Path(__file__).resolve().parents[1]/'output/pdf/parquet-five-face-seeds/seed-checks.zip'
sys.path.insert(0, str(ARCHIVE)+'/normal')
from spherical import links, solve, e

def ring_transfer(stars, ring, initial):
    theta = initial
    for i,v in enumerate(ring):
        rays,sides = stars[v]
        angles=solve(rays,sides,{ring[i-1]:theta})
        if not all(0<t<math.pi for t in angles.values()):
            raise ValueError('outside convex branch')
        theta=angles[ring[(i+1)%len(ring)]]
    return theta-initial

def brackets(stars, ring):
    previous=None
    for j in range(1,2161):
        x=math.pi*j/2161
        try:
            y=ring_transfer(stars,ring,x)
        except ValueError:
            previous=None
            continue
        if previous is not None and y*previous[1]<=0:
            yield (previous[0],x)
        previous=x,y

def replay(stars, initial):
    known=dict(initial)
    done=set()
    residual=0.
    duplicated=0
    while True:
        active=False
        for v,(rays,sides) in stars.items():
            if v in done:continue
            angles={w:known[e(v,w)] for w in rays if e(v,w) in known}
            if len(angles)<len(rays)-3:continue
            preds=solve(rays,sides,angles)
            assert all(0<t<math.pi for t in preds.values())
            for w in rays:
                n=e(v,w)
                if w in angles:
                    duplicated+=1
                    residual=max(residual,abs(preds[w]-angles[w]))
                else:
                    known[n]=preds[w]
            done.add(v)
            active=True
        if not active:break
    return len(done),len(known),residual,duplicated

def run(row):
    stars=links(row['faces'])
    assert min(len(s) for s,_ in stars.values())>=4
    for ring,_ in row['faces']:
        if len(ring)%2==0 or any(len(stars[v][0])!=4 for v in ring):continue
        roots=[]
        for a,b in brackets(stars,ring):
            for _ in range(48):
                m=(a+b)/2
                if ring_transfer(stars,ring,a)*ring_transfer(stars,ring,m)<=0:b=m
                else:a=m
            roots.append((a+b)/2)
        if len(roots)!=1:continue
        angle=roots[0]
        n,edges,err,k=replay(stars,{e(ring[0],ring[-1]):angle})
        if n!=len(stars):continue
        assert err<1e-10
        around=[]
        local=angle
        for i,v in enumerate(ring):
            around.append(math.degrees(local))
            local=solve(*stars[v],{ring[i-1]:local})[ring[(i+1)%len(ring)]]
        return dict(id=row['id'],boundary=ring,interior_folds_around_face_deg=around,
                    seed_edge=e(ring[0],ring[-1]),
                    vertices=n,edges=edges,degree_counts=dict(Counter(len(s) for s,_ in stars.values())),
                    interior_fold_rad=angle,exterior_cos=-math.cos(angle),closure_rad=ring_transfer(stars,ring,angle),
                    redundant_fold_residual_rad=err,rechecked_folds=k)
    raise ValueError('no full replay')
if __name__=='__main__':
    controls=('52ead4665','2b274ebaa','82c64117f','89fa28a32')
    with zipfile.ZipFile(ARCHIVE) as archive, gzip.GzipFile(fileobj=archive.open('ports/pentagons.jsonl.gz')) as f:
        for line in f:
            row=json.loads(line)
            if row['id'].startswith(controls):
                print(json.dumps(run(row)),flush=True)
