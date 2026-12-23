"""Compare two branch-compatible short closures from a strip of four triangles."""
import argparse, ctypes, hashlib, json, subprocess, sys
from collections import Counter
from fractions import Fraction
from pathlib import Path
from time import monotonic
import numpy as np

HERE=Path(__file__).resolve().parent
OUT=HERE.parents[1]
sys.path.insert(0,str(OUT/'c50-loop-survey/contacts'))
from belt import strip_model
FILES=[HERE/'arms.cpp',OUT/'c50-pyramid-global/algebra/linear.cpp',OUT/'c50-pyramid-global/algebra/slice.cpp',OUT/'c50-pyramid-global/algebra/grid.hpp',OUT/'c50-pyramid-global/cover/native.cpp',OUT/'c50-pyramid-global/cover/contract.cpp']
def digest(raw):return hashlib.sha256(raw).hexdigest()

def recognize(faces):
    edges={frozenset((a,b)) for f in faces for a,b in zip(f,f[1:]+f[:1])}
    vertices=set().union(*map(set,faces))
    def linked(a,b):return frozenset((a,b)) in edges
    def common(labels):
        return sorted(v for v in vertices-set(labels) if all(linked(v,b) for b in labels))
    candidates=[]
    for chain,descs,hubs in strip_model(faces):
        for first,second in (descs,descs[::-1]):
            L,E,X,D,outer,fixed=first;R,H,Q,B,inner,outer2=second
            core,E2,E8=fixed[0],fixed[3],fixed[4]
            O12,T,R3=inner[2],inner[3],inner[4]
            if E!=first[1] or set(chain)!={E,B,X,Q,D,H}:continue
            if inner[:3]!=[B,Q,R] or outer[:3]!=[D,X,L] or fixed[:3]!=[core,L,E] or outer2[1:3]!=[R,H]:continue
            u=next((p for p,ne in hubs.items() if set(ne)=={E,B,E2,R3}),None)
            W=next((p for p,ne in hubs.items() if set(ne)=={D,outer[4],H,outer2[3]}),None)
            if u is None or W is None:continue
            for M in common((u,E2,R3)):
                for A in common((M,E2,E8)):
                    for C in common((M,R3,T)):
                        roles=[L,E,core,E2,E8,X,outer[3],D,outer[4],B,Q,u,R3,R,T,H,W,M,A,C,outer2[0],outer2[3]]
                        if len(set(roles))!=len(roles) or not linked(A,C):continue
                        candidates.append(dict(contact=L,mirror_contact=R,pinned_pentagon=fixed,opposite_pentagon=outer,
                            triangles_strip=chain,shared_pivots=[u,Q,R3],left_hub=M,left_ends=[A,C],left_closure=[A,C],
                            right_hub=H,halfturn_tip=outer2[0],right_pentagon=outer2,four_centers=[H,outer[4],D,outer2[3]],missing_vertex=W,
                            roles=dict(o=L,e=E,f=core,a=E2,b=E8,x=X,y=outer[3],d=D,z=outer[4],p=B,q=Q,hub=u,r=R3,
                                       contact2=R,tip=T,middle=M,left=A,right=C,other=H,peak=W)))
    return candidates

def native():
    key=digest(b''.join(f.read_bytes() for f in FILES))
    lib=HERE/('arms-'+key[:16]+'.dylib')
    if not lib.exists():
        temp=lib.with_suffix('.tmp')
        subprocess.run(['clang++','-O3','-std=c++17','-fPIC','-shared','-ffp-contract=off','-fno-fast-math',str(FILES[0]),'-o',str(temp)],check=True)
        temp.replace(lib)
    f=ctypes.CDLL(str(lib))
    f.apply_rows.argtypes=[ctypes.c_int,ctypes.c_int,ctypes.c_int,np.ctypeslib.ndpointer(np.uint32,ndim=2,flags='C_CONTIGUOUS')]
    f.apply_cell.argtypes=[ctypes.c_double]*4+[ctypes.c_int,ctypes.c_int,ctypes.c_uint32,ctypes.c_int]
    f.apply_cell.restype=ctypes.c_uint32
    return f,key

def run(a):
    raw=a.input.read_bytes();models=recognize(json.loads(raw)['faces'])
    if not models:raise ValueError('No matching strip/contact plus both arms on this face list')
    lib,key=native();mode=['left','pair','norm'].index(a.mode)
    start=monotonic();initial=np.array([[x,y,0,0,0xffffffff] for x in range(2) for y in range(2)],dtype=np.uint32)
    a.out.mkdir(exist_ok=True,parents=True);row=initial;history=[];d=0;prev=None
    if (a.out/'run.json').exists():
        prev=json.loads((a.out/'run.json').read_bytes())
        if (prev['faces_sha256'],prev['kernel_sha256'],prev['mode'])!=(digest(raw),key,a.mode):raise ValueError('Incompatible resume')
        q=a.out/prev['frontier'];assert digest(q.read_bytes())==prev['frontier_sha256']
        row=np.load(q)['rows'];history=prev['history'];d=history[-1]['depth']+1
    pc=np.array([i.bit_count() for i in range(256)],dtype=np.uint8)
    while d<=a.depth:
        if d:
            row=np.repeat(row,4,axis=0)
            row[:,2:4]=2*row[:,2:4]+np.tile([[0,0],[0,1],[1,0],[1,1]],(len(row)//4,1)).astype(np.uint32)
        tick=monotonic()
        if d>=2:lib.apply_rows(len(row),d,mode,row)
        row=row[row[:,4]!=0]
        sign=sum(int(t) for t in pc[np.ascontiguousarray(row[:,4]).view(np.uint8)])
        saved=a.out/f'depth-{d}.npz';np.savez_compressed(saved,rows=row)
        assert len(row)<=4*4**d and sign<=128*4**d
        history.append(dict(depth=d,rectangles=len(row),words=sign,open_area=str(Fraction(len(row),4*4**d)),
                            open_signed=str(Fraction(sign,128*4**d)),seconds=monotonic()-tick))
        result=dict(scope='Necessary arm closures for a properly embedded whole body, on both complete fold circles. Singular pivot intervals remain open.',
                    mode=a.mode,faces_sha256=digest(raw),kernel_sha256=key,recognized=models,applied_model=models[0],history=history,
                    frontier=saved.name,frontier_sha256=digest(saved.read_bytes()),elapsed=sum(q['seconds'] for q in history),
                    full_domain_cover=True,absence=len(row)==0,known_count=0 if not len(row) else None)
        pt=a.out/'.run.tmp';pt.write_text(json.dumps(result,indent=2));pt.replace(a.out/'run.json')
        print(d,len(row),float(Fraction(len(row),4*4**d)),float(Fraction(sign,128*4**d)),round(history[-1]['seconds'],3),flush=True)
        if not len(row) or monotonic()-start>=a.seconds:break
        d+=1
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('input',type=Path);p.add_argument('out',type=Path)
    p.add_argument('--mode',choices=['left','pair','norm'],default='pair');p.add_argument('--depth',type=int,default=8)
    p.add_argument('--seconds',type=float,default=60)
    run(p.parse_args())
