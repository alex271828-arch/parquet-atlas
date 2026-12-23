"""Check the four-bar fan against synthetic compatible extensions of real outer panels."""
import argparse,json
from pathlib import Path
import numpy as np
from flint import ctx,arb
from compare import digest,recognize
from controls import endpoints as bound
from fan import native,recognized
from lift import add,sub,dot,cross,mul,ray

def main(a):
    raw=a.input.read_bytes();fs=json.loads(raw)['faces'];catalog=a.catalog.read_bytes();d=json.loads(catalog)
    assert d['face_sha256']==digest(raw)
    m=next(m for m in recognize(fs) if recognized(m,fs));v=m['roles'];lib,key=native()
    l,r=v['left'],v['right'];face=next(f for f in fs if len(f)==5 and {l,r}<=set(f) and (f.index(l)-f.index(r))%5 in (1,4))
    i=face.index(l);inc=1 if face[(i+1)%5]==r else -1
    a14,a15=[face[(i+inc*k)%5] for k in (2,3)];tested=0;tested_disks=set()
    for row in d['rows']:
        if row['status']!='proper_disk_no_extension':continue
        P={int(k):list(map(arb,p)) for k,p in row['original_label_coordinates'].items()}
        left,right,p8,p13,p14,p15=[P[z] for z in [l,r,v['b'],v['tip'],a14,a15]]
        u=sub(p14,p13);t=sub(right,p13);half=arb(1)/2
        for sg in [-1,1]:
            p21=add(p13,add(mul(half,u),mul(sg,cross(u,t))))
            s,h=sub(p15,p14),sub(p21,p14);g=dot(s,h)
            if not g>-.5 or not g<1:continue
            for sr in (-1,1):
                p22=add(p14,ray(s,h,half,half,sr));axis=sub(p22,p21)
                p28=add(p21,add(mul(half,axis),cross(axis,sub(p14,p21))))
                pts=[left,right,p8,p13,p21,p28]
                for rf in (-1,1):
                    buf=np.array([bound(y*rf if j==2 else y) for b in pts for j,y in enumerate(b)])
                    if not lib.cross_control(buf.ctypes.data):raise ValueError('Removed a compatible synthetic fan')
                    tested+=1;tested_disks.add(row['catalog_index'])
    assert tested and tested_disks
    out=dict(scope='Synthetic 21,22,28 making the three support bars and four unit spheres consistent with recorded outer panels. Local predicate only.',kernel_sha256=key,
             face_sha256=digest(raw),catalog_sha256=digest(catalog),tested=tested,disks=len(tested_disks))
    with a.out.open('x') as f:json.dump(out,f,indent=2)
    print(out)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    for k in ['input','catalog','out']:p.add_argument(k,type=Path)
    with ctx.workprec(224):main(p.parse_args())
