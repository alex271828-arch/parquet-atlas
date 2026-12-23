"""Require mutual support from the identical two signed placements."""
import argparse, ctypes, hashlib, json, subprocess, sys
from datetime import datetime
from pathlib import Path
from time import monotonic
import numpy as np
from search import HERE, build as directed_build, contact, digest, verify

def native():
    src=HERE/'reciprocal.cpp'
    key=digest(b''.join(f.read_bytes() for f in [src,HERE/'overlap.cpp',*contact.FILES]))
    fp=HERE/('reciprocal-'+key[:14]+'.dylib')
    if not fp.exists():subprocess.run(['clang++','-O3','-std=c++17','-fPIC','-shared','-ffp-contract=off','-fno-fast-math',str(src),'-o',str(fp)],check=True)
    lib=ctypes.CDLL(str(fp));p=ctypes.c_void_p;i=ctypes.c_int
    lib.start_images.argtypes=[i];lib.append_images.argtypes=[p,i,i,i]
    lib.prep_reciprocal.argtypes=[p,i,i];lib.reciprocal_rows.argtypes=[p,i,i,p]
    return lib,key

def words(rows):return sum(int(w).bit_count() for w in rows[:,4])

def run(a):
    start=monotonic()
    if a.out.exists():raise FileExistsError(a.out)
    raw=a.faces.read_bytes();parent=a.parent.read_bytes();report=json.loads(parent)
    near,far=report['apex_models'];opp,perm=verify(json.loads(raw)['faces'],near)
    if (opp!=far or any(perm[perm[k]]!=k for k in perm) or report['sample'] or
        report['faces_sha256']!=digest(raw)):raise ValueError('Input not an authenticated involutive whole-body chart')
    faces={tuple(sorted(f)) for f in json.loads(raw)['faces']}
    m=near['roles']
    invariant_roles=[('p','d'),('o','contact2'),('r','z'),('e','other')]
    if any(perm[m[a]]!=m[b] or perm[m[b]]!=m[a] for a,b in invariant_roles):raise ValueError('Named common squared distances are not invariant')
    fp=a.parent.with_suffix('.npz');data=fp.read_bytes()
    if digest(data)!=report['frontier_sha256']:raise ValueError('Wrong input frontier')
    with np.load(fp) as bank:original=np.ascontiguousarray(bank['rows'],np.uint32)
    if len(original)!=report['rounds'][-1]['live_rectangles'] or words(original)!=report['rounds'][-1]['remaining_words']:raise ValueError('Incomplete parent')
    lib,key=native();d=report['depth']
    lib.start_images(d);lib.append_images(original.ctypes.data,0,len(original),2)
    prep=monotonic()-start
    benchmarks=[];levels=[0,1,2] if a.compare else [a.invariants]
    for level in levels:
        rows=original.copy();tick=monotonic();lib.prep_reciprocal(rows.ctypes.data,len(rows),level);hist=[]
        while True:
            t=monotonic();old=rows[:,4].copy();diag=np.zeros(2,np.int64)
            lib.reciprocal_rows(rows.ctypes.data,len(rows),level,diag.ctypes.data)
            if np.any(rows[:,4] & ~old):raise ArithmeticError('Branch mask enlarged')
            n=words(rows);wb=sum(int(w).bit_count() for w in old)
            hist.append(dict(round=len(hist)+1,old_words=wb,remaining_words=n,words_excluded=wb-n,live_rectangles=int(np.count_nonzero(rows[:,4])),free_words=int(diag[1]),invariant_pair_failures=int(diag[0]),seconds=monotonic()-t))
            print(level,hist[-1],flush=True)
            if wb==n:break
            if len(hist)>2:raise ArithmeticError('Exact symmetric matching cannot remove more vertices beyond the first simultaneous pass')
        benchmarks.append(dict(invariants=level,seconds=monotonic()-tick,rounds=hist))
    fp=a.out.with_suffix('.npz');np.savez_compressed(fp,rows=rows[rows[:,4]!=0])
    result=dict(scope='Whole-body necessary compatibility between placements exchanged by a checked involution. Common distances are squared Euclidean distances between exchanged vertex pairs.',parent_sha256=digest(parent),parent_asset_sha256=digest(data),faces_sha256=digest(raw),native_sha256=key,depth=d,apex_models=[near,far],face_involution=perm,benchmarks=benchmarks,rounds=hist,frontier_sha256=digest(fp.read_bytes()),invariant_pairs=[[m[a],m[b]] for a,b in invariant_roles],prepared_seconds=prep,seconds=monotonic()-start,sample=0,absence_complete=n==0)
    a.out.write_text(json.dumps(result,indent=2))
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in ['faces','parent','out']:p.add_argument(name,type=Path)
    p.add_argument('--invariants',type=int,choices=(0,1,2),default=2);p.add_argument('--compare',action='store_true')
    run(p.parse_args())
