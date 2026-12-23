"""Extend discovered strip placements along generated operations to propose tetrahedron checks."""
from pathlib import Path
from collections import Counter
import json
import numpy as np
from exposure import proposals,verify_tet
from flint import arb,ctx
HERE=Path(__file__).resolve().parent
PARENT=HERE.parent/'C37-strip'
def spheres(p,q,r,ra,rb,rc):
    b=q-p;c=r-p;N=np.cross(b,c);nn=np.dot(N,N)
    if nn<1.e-20:return []
    bb=np.dot(b,b);cc=np.dot(c,c);bc=np.dot(b,c)
    g=(bb+ra-rb)/2;h=(cc+ra-rc)/2
    disp=((cc*g-bc*h)*b+(bb*h-bc*g)*c)/nn
    rad=(ra-np.dot(disp,disp))/nn
    if rad< -1.e-9:return []
    delta=np.sqrt(max(rad,0))*N;base=p+disp
    return [base+delta,base-delta]

def expand(row,model,depth):
    phi=(1+5**.5)/2;poses=[({int(model['labels'][v]):np.array(x) for v,x in row['pose'].items()},())]
    history=[]
    for step in model['steps'][:depth]:
        fresh=[]
        for pts,word in poses:
            a,b,c=[pts[v] for v in step['args']]
            if step['op']=='pentagon':options=[a+phi*(c-b)]
            else:
                options=spheres(a,b,c,1,1,phi**2 if step['op']=='apex' else 1)
            for k,pos in enumerate(options):fresh.append(({**pts,step['vertex']:pos},word+(k,)))
        poses=fresh;history.append(len(poses))
    return poses,history

def main():
    model=json.load(open(PARENT/'model.json'));inp=json.load(open(PARENT/'samples.json'))['samples'];out=[];cts=Counter();bank=set();withw=0
    for row in inp:
        poses,h=expand(row,model,6);print(row['u'],len(poses),h)
        for pts,word in poses:
            tets,rays=proposals(pts,4,True)
            with ctx.workprec(128):P={v:tuple(arb(float(x)) for x in p)for v,p in pts.items()};good=[tuple(t['vertices']) for t in tets if verify_tet(P,t['vertices'])]
            withw+=bool(good)
            bank.update(good);cts[len(tets)]+=1
            out.append(dict(u=row['u'],word=word,witness_count=len(good),points={str(v):p.tolist() for v,p in pts.items()},raycerts=rays))
    (HERE/'bank.tsv').write_text(''.join(' '.join(map(str,r))+'\n' for r in sorted(bank)))
    (HERE/'expanded-samples.json').write_text(json.dumps(dict(samples=out,with_witness=withw,bank_size=len(bank)),indent=2)+'\n')
    print('poles',len(out),'interior witness',withw,'bank size',len(bank))
if __name__=='__main__':main()
