"""Filter a frozen, uniform contact frontier with three bars to one free pentagon."""
import argparse
import ctypes
import json
import subprocess
import sys
from fractions import Fraction
from pathlib import Path
from time import monotonic
import numpy as np

ROOT=Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT.parent/'contact'))
from search import digest,recognize,FILES
from extra import registered

def check_model(m,faces):
    if not registered(m,faces):return False
    v=m['roles'];left,right=v['left'],v['right']
    panel=next(f for f in faces if len(f)==5 and {left,right}<=set(f) and (f.index(left)-f.index(right))%5 in (1,4))
    i=panel.index(left);step=1 if panel[(i+1)%5]==right else -1
    x14=panel[(i+2*step)%5];x16=panel[(i+4*step)%5];far=m['halfturn_tip']
    tris={frozenset(f) for f in faces if len(f)==3}
    return all(frozenset(f) in tris for f in [(v['b'],left,x16),(right,v['tip'],x14),
               (v['tip'],far,x14),(v['tip'],v['contact2'],far)])

def native():
    src=ROOT/'bar3.cpp';key=digest(b''.join(z.read_bytes() for z in [src,*FILES]))
    dll=ROOT/('cross-'+key[:14]+'.dylib')
    if not dll.exists():
        subprocess.run(['clang++','-O3','-std=c++17','-fPIC','-shared','-ffp-contract=off','-fno-fast-math',str(src),'-o',str(dll)],check=True)
    lib=ctypes.CDLL(str(dll))
    lib.cross_rows.argtypes=[ctypes.c_int,ctypes.c_int,np.ctypeslib.ndpointer(np.uint32,ndim=2,flags='C_CONTIGUOUS')]
    lib.cross_control.argtypes=[ctypes.c_void_p]
    return lib,key

def words(rows):return sum(int(x).bit_count() for x in rows[:,4])
def run(a):
    raw=a.input.read_bytes();fs=json.loads(raw)['faces']
    old_r=(a.parent/'run.json').read_bytes();parent=json.loads(old_r)
    if parent['faces_sha256']!=digest(raw) or not parent['mode']&1:raise ValueError('Wrong input scope')
    m=parent['model']
    if m not in recognize(fs) or not check_model(m,fs):raise ValueError('No registered common-vertex circuit')
    depth=parent['history'][-1]['depth'];old=a.parent/parent['frontier']
    if digest(old.read_bytes())!=parent['frontier_sha256']:raise ValueError('Wrong checkpoint')
    lib,key=native();src=np.load(old)['rows'];n=len(src)
    if a.sample:
        idx=np.sort(np.random.default_rng(8150).choice(n,size=min(a.sample,n),replace=False));src=src[idx]
    rows=src.copy();before=words(rows);clock=monotonic()
    for j in range(0,len(rows),2048):lib.cross_rows(len(rows[j:j+2048]),depth,rows[j:j+2048])
    elapsed=monotonic()-clock;assert np.all((rows[:,4]&src[:,4])==rows[:,4])
    rows=rows[rows[:,4]!=0];after=words(rows);a.out.mkdir(parents=True,exist_ok=True)
    p=a.out/'frontier.npz';np.savez_compressed(p,rows=rows)
    out=dict(scope='Necessary whole-body predicate with one shared panel orientation and opposite-star sign. An untested sample has no global meaning.',
             faces_sha256=digest(raw),kernel_sha256=key,model=m,parent_manifest_sha256=digest(old_r),
             parent_frontier_sha256=parent['frontier_sha256'],sample_seed=8150 if a.sample else None,
             global_frontier=not bool(a.sample),source_rectangles=n,depth=depth,
             rectangles_before=len(src),rectangles_after=len(rows),words_before=before,words_after=after,
             seconds=elapsed,frontier=p.name,frontier_sha256=digest(p.read_bytes()))
    if not a.sample:
        out.update(open_area=str(Fraction(len(rows),4*4**depth)),open_signed=str(Fraction(after,128*4**depth)),complete=not len(rows))
    with (a.out/'run.json').open('x') as f:json.dump(out,f,indent=2)
    print({k:out[k] for k in ('rectangles_before','rectangles_after','words_before','words_after','seconds')},flush=True)
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for n in ['input','parent','out']:p.add_argument(n,type=Path)
    p.add_argument('--sample',type=int,default=0)
    run(p.parse_args())
