"""Controls for the shared 14 pivot, using positive outer-panel disks and a synthetic far bar."""
import argparse,json
from pathlib import Path
import numpy as np
from flint import ctx,arb
from compare import native,check_model,recognize,digest
from lift import add,sub,cross,mul
# Endpoints convert Arb balls to closed binary64 intervals with one outward step.
def bound(x):return [np.nextafter(float(x.lower()),-np.inf),np.nextafter(float(x.upper()),np.inf)]

def run(a):
    faces_raw=a.input.read_bytes();catalog_raw=a.catalog.read_bytes()
    fs=json.loads(faces_raw)['faces'];source=json.loads(catalog_raw)
    assert source['face_sha256']==digest(faces_raw)
    m=next(m for m in recognize(fs) if check_model(m,fs))
    labels=m['roles'];left,right=labels['left'],labels['right']
    panel=next(f for f in fs if len(f)==5 and {left,right}<=set(f) and (f.index(left)-f.index(right))%5 in (1,4))
    i=panel.index(left);d=1 if panel[(i+1)%5]==right else -1;tip=panel[(i+2*d)%5]
    lib,key=native();positive=negative=0
    for row in source['rows']:
        if row['status']!='proper_disk_no_extension':continue
        P={int(k):list(map(arb,v)) for k,v in row['original_label_coordinates'].items()}
        l,r,v8,v13,v14=[P[k] for k in [left,right,labels['b'],labels['tip'],tip]]
        u,t=sub(v14,v13),sub(r,v13)
        per=cross(u,t);pts=[l,r,v8,v13]
        for reflection in (-1,1):
            def test(h):
                buf=np.array([bound(z if i!=2 else z*reflection) for p in [*pts,h] for i,z in enumerate(p)])
                return lib.cross_control(buf.ctypes.data)
            for sign in (-1,1):
                # h-v13 = u/2 +/- u-cross-t; these are the two right-angle
                # rotations of t around the 13–14 axis, sharing all unit bars.
                h=add(v13,add(mul(arb(1)/2,u),mul(sign,per)))
                if not test(h):raise ValueError('Lost a synthetic exact local support')
                positive+=1
            if test(sub(v13,t)):raise ValueError('A collinear incompatible pair survived')
            negative+=1
    all_labels=sorted(set().union(*map(set,fs)))
    rng=np.random.default_rng(50);permutation=dict(zip(all_labels,rng.permutation(all_labels).tolist()))
    relabeled=[[permutation[z] for z in f] for f in reversed(fs)]
    mapped={k:permutation[v] for k,v in labels.items()}
    assert any(check_model(t,relabeled) and t['roles']==mapped for t in recognize(relabeled))
    changed=[f for f in fs if set(f)!={labels['tip'],m['halfturn_tip'],tip}]
    assert not check_model(m,changed)
    data=dict(controls='Local 14 unit-bar predicate only. Synthetic far tips for the 19 recorded proper disks, each reflected. Neither a geometric C50 extension nor a full solver replay.',faces_sha256=digest(faces_raw),catalog_sha256=digest(catalog_raw),kernel_sha256=key,
              compatible=positive,incompatible_collinear=negative,relabel_guard=True,missing_triangle_guard=True)
    with a.out.open('x') as f:json.dump(data,f,indent=2)
    print(data)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    for k in ['input','catalog','out']:p.add_argument(k,type=Path)
    with ctx.workprec(224):run(p.parse_args())
