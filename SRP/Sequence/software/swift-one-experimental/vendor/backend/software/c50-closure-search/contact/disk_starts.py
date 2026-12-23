"""Numerical starts on the signed disk pair; prove and compare each new regular candidate."""
import argparse,json
from pathlib import Path
from time import monotonic
import numpy as np
from flint import arb,ctx
import probe
from disk import equations
from search import recognize,digest
from extra import registered

def main(a):
    raw=a.input.read_bytes();catalog=a.controls.read_bytes();known=json.loads(catalog)
    assert known['faces_sha256']==digest(raw);fs=json.loads(raw)['faces'];model=next(m for m in recognize(fs) if registered(m,fs))
    probe.evaluate=equations
    bank=[]
    for row in known['rows']:
        if 'compact' not in row:continue
        z=list(map(arb,row['compact']));c=row['charts']
        for s in [1,-1]:bank.append((c,[s*x for x in z],row['index']))
    begin=monotonic();roots={};tries=0
    while tries<a.starts:
        n=min(20000,a.starts-tries)
        for z,c,s in probe.proposals(n,a.seed+tries,n_signs=7):
            key=(*c,*s,*np.round(z,7))
            if key not in roots:roots[key]=dict(seed=z,charts=c,signs=s)
        tries+=n
    numeric=monotonic()-begin
    found=[];matching=set();new=[];unc=0
    for row in roots.values():
        z=row['seed'];c=row['charts'];s=row['signs'];cert=probe.prove(z,c,s,powers=(48,62,80))
        if not cert:unc+=1;continue
        rad=arb(0,arb((1,-cert['radius_power'])));box=[arb(q)+rad for q in cert['center']]
        matches=[i for cc,zz,i in bank if cc==c and all(x.overlaps(y) for x,y in zip(zz,box))]
        matching.update(matches);item=dict(**row,certificate=cert,possible_catalog_indexes=matches)
        found.append(item)
        # New folded-coordinate points must be separated from both reflected
        # copies of each prior box and from all known pairs, including seams.
        if matches or any(not abs(q)<1 for q in box) or box[0].contains(0):continue
        compare=[-q for q in box] if box[0]<0 else box
        if any(cc==c and all(x.overlaps(y) for x,y in zip(compare,zz)) for cc,zz in new):continue
        new.append((c,compare));item['new_representative']=True
    result=dict(scope='Numerical discovery only, plus interval isolation of listed regular disk roots. No complete C50 result.',
                face_sha256=digest(raw),controls_sha256=digest(catalog),model=model,starts=tries,candidates=len(roots),
                isolated=len(found),known_catalog_coordinates_reached=len(matching),new_separated_fold_pairs=len(new),
                unisolated=unc,numerical_seconds=numeric,total_seconds=monotonic()-begin,rows=found)
    with a.out.open('x') as f:json.dump(result,f,separators=(',',':'))
    print({k:v for k,v in result.items() if k not in ('rows','model')})
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('input',type=Path);p.add_argument('controls',type=Path);p.add_argument('out',type=Path)
    p.add_argument('--starts',type=int,default=1000000);p.add_argument('--seed',type=int,default=863549)
    with ctx.workprec(160):main(p.parse_args())
