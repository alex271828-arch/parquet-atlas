"""Targeted recognizer, independent coordinate lookup and prior-exclusion checks."""
import argparse,ctypes,json
from fractions import Fraction
from itertools import product
from pathlib import Path
import numpy as np
from flint import arb,ctx
from search import HERE,FILES,recognize,digest
from transport import prefix,lineage
from extra import registered
from controls import endpoints
def tags(x):
    if isinstance(x,list):return ({x[0]} if x and isinstance(x[0],str) else set())|set().union(*(tags(i) for i in x))
    if isinstance(x,dict):return set().union(*(tags(i) for i in x.values()))
    return set()

def main(a):
    raw=a.input.read_bytes();fs=json.loads(raw)['faces'];m=next(z for z in recognize(fs) if registered(z,fs));catalog=json.loads(a.catalog.read_bytes())
    D=json.loads((a.diag/'run.json').read_bytes());assert D['face_sha256']==catalog['face_sha256']==digest(raw)
    k=digest(b''.join(f.read_bytes() for f in [HERE/'transport.cpp',*FILES]))
    lib=ctypes.CDLL(str(HERE/('transport-'+k[:16]+'.dylib')))
    lib.prepare_transport.argtypes=[ctypes.c_int,ctypes.c_void_p];lib.known_overlap.argtypes=[ctypes.c_void_p]
    count=0
    for row in catalog['rows']:
        if row['status']!='proper_disk_no_extension':continue
        X={int(v):list(map(arb,p)) for v,p in row['original_label_coordinates'].items()};c=row['pyramid_chart']
        uv=list(map(arb,c['center']));fan=sum(int(s<0)<<j for j,s in enumerate(c['signs']))
        for mirror in (0,1):
            P=[[(-z if mirror and j==2 else z) for j,z in enumerate(X[m['roles'][v]])] for v in ('middle','hub','r','left','right','a','p')]
            xx,yy=[int((float(x)+.5)*64/1.5) for x in uv[:2]];tt=int((float(uv[2])*(-1 if mirror else 1)+1)*32)
            R=np.array([[6,xx,yy,tt,fan^(7 if mirror else 0),c['chart'],1]],np.int32)
            idx=prefix(R,64);lib.prepare_transport(64,idx.ctypes.data);values=np.array([endpoints(z) for p in P for z in p])
            if not lib.known_overlap(values.ctypes.data):raise ArithmeticError('Registration failed')
            count+=1
    vertices=sorted(set().union(*map(set,fs)));rng=np.random.default_rng(452);perm=dict(zip(vertices,rng.permutation(vertices).tolist()))
    renamed=[[perm[v] for v in f] for f in reversed(fs)];relabel=recognize(renamed)
    if not any({k:perm[v] for k,v in m['roles'].items()}==z['roles'] and registered(z,renamed) for z in relabel):raise ArithmeticError('Relabeling lost pattern')
    results=[]
    for name in ['full-torus-pilot.json','full-torus-corrected.json']:
        f=HERE.parents[1]/'c50-pyramid-global/roots'/name;z=json.loads(f.read_bytes())['leaves'];ex=[q for q in z if q[5]=='excluded'];used=[q for q in ex if tags(q[6])&{'outer-edge','kernel-all'}]
        results.append(dict(name=name,sha256=digest(f.read_bytes()),excluded=len(ex),invalid_used=len(used),excluded_area=str(sum(Fraction(1,4*2**q[2]) for q in ex))))
    out=dict(scope='Finite coordinate convention and relabeling controls. Each synthetic source pixel contains the individually computed known disk; no old isolation or census replay.',
             source_face_sha256=digest(raw),source_catalog_sha256=digest(a.catalog.read_bytes()),proper_control_images=count,
             verified_model_lineage=lineage(a.foreign,digest((a.diag/'run.json').read_bytes())),relabeled_candidates=len(relabel),prior_torus_audit=results)
    with a.out.open('x') as f:json.dump(out,f,indent=2)
    print(count,len(relabel),results)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    for k in ('input','catalog','foreign','diag','out'):p.add_argument(k,type=Path)
    with ctx.workprec(160):main(p.parse_args())
