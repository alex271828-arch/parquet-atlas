"""One-worker bounded equal-time test of the face-list-only two-arm/outer-pentagon search."""
import argparse,ctypes,json,subprocess
from fractions import Fraction
from pathlib import Path
from time import monotonic
import numpy as np
from search import HERE,FILES,recognize,digest
from extra import registered

def main(a):
    begin=monotonic();raw=a.input.read_bytes();fs=json.loads(raw)['faces'];models=[m for m in recognize(fs) if registered(m,fs)]
    if not models:raise ValueError('No admissible two-arm pattern')
    src=HERE/'extra.cpp';key=digest(b''.join(f.read_bytes() for f in [src,*FILES]));dll=HERE/('extra-'+key[:16]+'.dylib')
    if not dll.exists():subprocess.run(['clang++','-O3','-std=c++17','-fPIC','-shared','-ffp-contract=off','-fno-fast-math',str(src),'-o',str(dll)],check=True)
    lib=ctypes.CDLL(str(dll));lib.extra_rows.argtypes=[ctypes.c_int,ctypes.c_int,ctypes.c_int,np.ctypeslib.ndpointer(np.uint32,ndim=2,flags='C_CONTIGUOUS')]
    assert a.limit_rows>0 and a.batch>0 and 0<=a.max_depth<=25
    a.out.mkdir(exist_ok=True,parents=True);manifest=a.out/'run.json';pc=np.array([i.bit_count() for i in range(256)],np.uint8)
    elapsed=0;d=0;live=np.array([[x,y,0,0,0xffffffff] for x in range(2) for y in range(2)],np.uint32);children=[];added=0
    if manifest.exists():
        prev=json.loads(manifest.read_bytes())
        if (prev['faces_sha256'],prev['kernel_sha256'])!=(digest(raw),key):raise ValueError('Mismatched input')
        q=a.out/prev['file'];assert digest(q.read_bytes())==prev['sha256']
        with np.load(q) as rec:
            live=rec['parents'];children=[rec['children']];added=len(children[0])
        elapsed=prev['seconds'];d=prev['parent_depth']
    offset=0
    while d<a.max_depth and offset<len(live) and monotonic()-begin<a.seconds and len(live)-offset+added<a.limit_rows:
        n=min(a.batch,len(live)-offset);block=live[offset:offset+n]
        new=np.repeat(block,4,axis=0);new[:,2:4]=2*new[:,2:4]+np.tile([[0,0],[0,1],[1,0],[1,1]],(n,1)).astype(np.uint32)
        if d+1>=2:lib.extra_rows(len(new),d+1,3,new)
        new=new[new[:,4]!=0];children.append(new);added+=len(new);offset+=n
        if offset==len(live):
            live=np.vstack(children);children=[];added=0;offset=0;d+=1
            print('level',d,'rectangles',len(live),'t',round(monotonic()-begin,2),flush=True)
    remain=live[offset:];kids=np.vstack(children) if children else np.empty((0,5),np.uint32)
    stamp=f'front-{d}-{len(remain)}-{len(kids)}.npz';p=a.out/stamp
    tmp=a.out/'.write.npz';np.savez_compressed(tmp,parents=remain,children=kids);tmp.replace(p)
    def words(v):return int(pc[np.ascontiguousarray(v[:,4]).view(np.uint8)].sum())
    unsigned=Fraction(4*len(remain)+len(kids),4*4**(d+1));signed=Fraction(4*words(remain)+words(kids),128*4**(d+1))
    result=dict(scope='Full two-circle search. Exact disk arm, opposite arm, and two properly embedded spherical links only; no old chart, supplied roots, cutoff distance or center tests.',
        faces_sha256=digest(raw),kernel_sha256=key,model=models[0],parent_depth=d,parents=len(remain),child_depth=d+1,children=len(kids),
        parent_words=words(remain),child_words=words(kids),open_area=str(unsigned),open_signed=str(signed),seconds=elapsed+monotonic()-begin,
        file=stamp,sha256=digest(p.read_bytes()),complete=not(len(remain)+len(kids)),limit_rows=a.limit_rows,time_slice=a.seconds)
    q=a.out/'.tmp';q.write_text(json.dumps(result,indent=2));q.replace(manifest)
    print({k:v for k,v in result.items() if k not in ['model','scope']},flush=True)
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('input',type=Path);p.add_argument('out',type=Path)
    p.add_argument('--seconds',type=float,default=246);p.add_argument('--limit-rows',type=int,default=1500000);p.add_argument('--batch',type=int,default=128);p.add_argument('--max-depth',type=int,default=20)
    main(p.parse_args())
