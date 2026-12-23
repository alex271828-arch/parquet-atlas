"""Cover the hinge–signed-height rectangle for each choice of initial hub."""
import argparse,ctypes,json,subprocess,sys
from fractions import Fraction
from pathlib import Path
from time import monotonic
import numpy as np
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'contact'))
from search import recognize,digest,FILES as ARM_FILES
FILES=[HERE/'hinge.cpp',HERE.parent/'contact/extra.cpp',*ARM_FILES]
pointer=ctypes.c_void_p
def native():
    key=digest(b''.join(f.read_bytes() for f in FILES));loc=HERE/('mixed-'+key[:16]+'.dylib')
    if not loc.exists():
        tmp=loc.with_suffix('.tmp')
        subprocess.run(['clang++','-O3','-std=c++17','-shared','-fPIC','-ffp-contract=off','-fno-fast-math',str(FILES[0]),'-o',str(tmp)],check=True);tmp.replace(loc)
    n=ctypes.CDLL(str(loc));n.mixed_rows.argtypes=[ctypes.c_int]*3+[pointer]
    n.mixed_cell.argtypes=[ctypes.c_double]*4+[ctypes.c_int,ctypes.c_int,ctypes.c_uint32,ctypes.c_int];n.mixed_cell.restype=ctypes.c_uint32
    n.mixed_transfer.argtypes=[ctypes.c_double]*4+[ctypes.c_int]*3+[pointer]
    n.line_bound.restype=ctypes.c_double
    return n,key
def run(a):
    raw=a.faces.read_bytes();models=recognize(json.loads(raw)['faces'])
    if not models:raise ValueError('Cannot verify input contact, triangular strip, and arms')
    lib,key=native();out=a.out;out.mkdir(parents=True,exist_ok=True)
    target=out/'run.json';prior=json.loads(target.read_bytes()) if target.exists() else None
    meta=dict(face_sha256=digest(raw),kernel_sha256=key,side=a.side)
    if prior:
        if any(prior[k]!=v for k,v in meta.items()):raise ValueError('Different run')
        front=out/prior['frontier'];assert digest(front.read_bytes())==prior['frontier_sha256']
        rows=np.load(front)['rows'];history=prior['history'];first=history[-1]['depth']+1
    else:
        rows=np.asarray([[c,0,0,0xffffffff] for c in range(2)],dtype=np.uint32);history=[];first=0
    t=monotonic();pc=np.array([x.bit_count() for x in range(256)],np.uint8)
    for d in range(first,a.depth+1):
        tick=monotonic()
        if d:
            rows=np.repeat(rows,4,axis=0);rows[:,1:3]=2*rows[:,1:3]+np.tile([[0,0],[0,1],[1,0],[1,1]],(len(rows)//4,1))
        if d>=2:lib.mixed_rows(len(rows),d,a.side,rows.ctypes.data)
        rows=rows[rows[:,3]!=0];count=int(pc[np.ascontiguousarray(rows[:,3]).view(np.uint8)].sum());den=64*4**d
        f=out/f'd{d}.npz';np.savez_compressed(f,rows=rows)
        history.append(dict(depth=d,rectangles=len(rows),words=count,open_signed=str(Fraction(count,den)),open_area=str(Fraction(len(rows),2*4**d)),seconds=monotonic()-tick))
        rec={**meta,'history':history,'frontier':f.name,'frontier_sha256':digest(f.read_bytes()),'model':models[0],'norm_lower':lib.line_bound(),'scope':'Whole-body necessary closures over all contact angles, selected signed heights, inverse branches and sphere signs. No old grid/roots used.'}
        tmp=out/'.run.tmp';tmp.write_text(json.dumps(rec,indent=2));tmp.replace(target)
        print(d,len(rows),round(count/den,5),round(history[-1]['seconds'],2),flush=True)
        if not len(rows) or monotonic()-t>a.seconds:break
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('faces',type=Path);p.add_argument('out',type=Path);p.add_argument('--side',type=int,choices=(0,1),required=True);p.add_argument('--depth',type=int,default=8);p.add_argument('--seconds',type=float,default=30);run(p.parse_args())
