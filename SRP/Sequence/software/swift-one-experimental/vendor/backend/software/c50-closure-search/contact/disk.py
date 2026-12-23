"""Locally isolate the complete disk's two equations in contact-hinge coordinates."""
import argparse,json
from itertools import product
from collections import Counter
from pathlib import Path
import numpy as np
from flint import arb,ctx
import probe
from lift import evaluate,sub,dot,mul,cross,add
from search import recognize,digest
from extra import registered
from controls import positive_bits,parameter

def equations(t,v,c,s,rational=False):return evaluate(t,v,c,s,rational=rational,disk=True)
def controls(a):
    raw=a.input.read_bytes();source=a.catalog.read_bytes();d=json.loads(source);fs=json.loads(raw)['faces']
    assert d['face_sha256']==digest(raw)
    model=next(m for m in recognize(fs) if registered(m,fs));m=model['roles']
    probe.evaluate=equations;out=[];counts=Counter()
    for row in d['rows']:
        if a.proper and row['status']!='proper_disk_no_extension':continue
        P={int(k):tuple(map(arb,v)) for k,v in row['original_label_coordinates'].items()};X={k:P[v] for k,v in m.items() if v in P}
        z=dict(index=row['catalog_index'],classif=row['status'])
        try:
            e=sub(X['e'],X['o']);f=sub(X['f'],X['o']);x=sub(X['x'],X['o']);beta=(1-arb(5).sqrt())/4;tau=arb(3).sqrt()/2
            trans=mul(1/(1-beta**2).sqrt(),sub(f,mul(beta,e)));normal=cross(e,trans)
            j,t=parameter(dot(x,trans)/tau,dot(x,normal)/tau)
            mid=mul(arb(1)/2,add(e,x));off=sub(sub(X['p'],X['o']),mid);bn=mul(-1,cross(sub(x,e),mid))
            k,v=parameter(-dot(off,mid)*4/3,dot(off,bn)*4/3)
            chart=[1-2*j,1-2*k]
            signs=[positive_bits(*[X[y] for y in group]) for group in [('hub','e','a','p'),('q','x','p','d'),('r','p','q','hub'),('middle','hub','a','r'),('left','a','middle','b'),('right','r','middle','tip')]]
            if a.signed:
                edge=sub(X['right'],X['left']);panel=m
                pent=next(f for f in fs if len(f)==5 and panel['left'] in f and panel['right'] in f)
                i=pent.index(panel['left']);step=1 if pent[(i+1)%5]==panel['right'] else -1
                outer=P[pent[(i-step)%5]]
                h=dot(sub(outer,X['left']),cross(edge,sub(X['b'],X['left'])))
                signs.append([0,1] if h.contains(0) else [int(h>0)])
            vals=[]
            for word in product(*signs):
                sig=[2*s-1 for s in word]
                F,H=equations(t,v,chart,sig,True)
                if F.is_finite() and H.is_finite() and not (F.contains(0) and H.contains(0)):continue
                cert=probe.prove([t.mid(),v.mid()],chart,sig,powers=(30,40,50,65,80))
                if cert:
                    # Anchor the Newton isolator to the source through strict interval inclusion.
                    box=[arb(x)+arb(0,arb((1,-cert['radius_power']))) for x in cert['center']]
                    if not all(b.contains(x) for b,x in zip(box,[t,v])):cert=None
                vals.append(dict(word=sig,signed_residuals=[str(F),str(H)],isolation=cert))
            z.update(charts=chart,compact=[str(t),str(v)],branches=vals)
            status='regular matched' if any(x['isolation'] for x in vals) else 'unisolated'
        except (ValueError,ZeroDivisionError):status='singular coordinate or seam'
        counts[status]+=1;out.append(z)
    ret=dict(scope='Targeted new-chart root-membership and independent-Jacobian checks; no completeness from the source disk list.',faces_sha256=digest(raw),catalog_sha256=digest(source),counts=dict(counts),rows=out)
    with a.out.open('x') as f:json.dump(ret,f,separators=(',',':'))
    print(dict(counts))
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('input',type=Path);p.add_argument('catalog',type=Path);p.add_argument('out',type=Path);p.add_argument('--proper',action='store_true')
    p.add_argument('--signed',action='store_true')
    with ctx.workprec(192):controls(p.parse_args())
