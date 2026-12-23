"""Check new arm membership and residuals on known proper C50 disk placements."""
from itertools import product
from pathlib import Path
import argparse,json,sys
import numpy as np
from flint import arb,ctx
from search import recognize,native,OUT,digest
from lift import add,sub,dot,mul,cross
def parameter(co,si):
    if co>0:return 0,si/(1+co)
    if co<0:return 1,si/(1-co)
    raise ValueError('Positive control meets a chart seam')

def positive_bits(p,a,b,c):
    # p-a has dot data against b-a and c-a; its sign is the oriented height.
    h=dot(sub(p,a),cross(sub(b,a),sub(c,a)))
    return [0,1] if h.contains(0) else [int(h>0)]
def endpoints(x):
    return [float(np.nextafter(float(x.lower()),-np.inf)),float(np.nextafter(float(x.upper()),np.inf))]
def check(row,m,lib):
    P={int(k):tuple(map(arb,v)) for k,v in row['original_label_coordinates'].items()}
    X={k:P[v] for k,v in m['roles'].items() if v in P}
    o=X['o'];e=sub(X['e'],o);f=sub(X['f'],o);x=sub(X['x'],o);alpha=arb(1)/2;beta=(1-arb(5).sqrt())/4
    tau=arb(3).sqrt()/2;trans=mul(1/(1-beta**2).sqrt(),sub(f,mul(beta,e)));N=cross(e,trans)
    c,t=parameter(dot(x,trans)/tau,dot(x,N)/tau)
    mid=mul(alpha,add(e,x));off=sub(sub(X['p'],o),mid);binormal=mul(-1,cross(sub(x,e),mid))
    h,v=parameter(-dot(off,mid)*4/3,dot(off,binormal)*4/3)
    signs=[positive_bits(X['hub'],X['e'],X['a'],X['p']),positive_bits(X['q'],X['x'],X['p'],X['d']),positive_bits(X['r'],X['p'],X['q'],X['hub']),
           positive_bits(X['middle'],X['hub'],X['a'],X['r'])]
    mask=sum(1<<(a+2*b+4*k+8*i+16*j) for a,b,k,i,j in product(*signs,[0,1]))
    bounds=[*endpoints(t),*endpoints(v)]
    left=lib.apply_cell(*bounds,c,h,mask,0);pair=lib.apply_cell(*bounds,c,h,mask,1)
    if left!=mask:raise ArithmeticError('a matched branch was incorrectly removed by the first arm')
    return dict(catalog_index=row['catalog_index'],compact=[str(t),str(v)],charts=[c,h],mask=mask,left_mask=left,pair_mask=pair)
def main(a):
    face=a.input.read_bytes();raw=a.catalog.read_bytes();d=json.loads(raw)
    if d['face_sha256']!=digest(face):raise ValueError('Source face mismatch')
    m=recognize(json.loads(face)['faces'])[0];lib,_=native()
    rows=[check(row,m,lib) for row in d['rows'] if row['status']=='proper_disk_no_extension']
    out=dict(face_sha256=digest(face),catalog_sha256=digest(raw),all_first_arm_valid=len(rows),second_arm_excluded=sum(r['pair_mask']==0 for r in rows),rows=rows)
    with a.out.open('x') as f:json.dump(out,f,indent=2)
    print(len(rows),out['second_arm_excluded'])
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('input',type=Path);p.add_argument('catalog',type=Path);p.add_argument('out',type=Path)
    with ctx.workprec(192):main(p.parse_args())
