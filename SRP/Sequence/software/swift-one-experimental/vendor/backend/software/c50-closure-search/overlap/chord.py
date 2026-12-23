"""Intersect a unit-ray Gram entry with the two equivalent squared-chord forms."""
import argparse,ctypes,json,subprocess
from pathlib import Path
from time import monotonic
import numpy as np
from search import HERE,contact,digest,verify
from reciprocal import words

def native():
    arm=(HERE.parent/'contact/arms.cpp').read_text();needle='    A g=dp(u,v);'
    if arm.count(needle)!=1:raise ValueError('Unit-ray pivot changed')
    # Maintain the old native source unchanged, then specialize its one
    # unit-ray scalar before compiling the experimental chart. All users of
    # rays() establish ||u|| = ||v|| = 1 from the bars incident to the apex.
    addition="""
    if (!clip(g,(A(1)-A(.5)*n2(neg(u,v))).range) ||
        !clip(g,(A(.5)*n2(sum(u,v))-A(1)).range))return {{},{},0,-1};"""
    arm=arm.replace(needle,needle+addition)
    ov=(HERE/'overlap.cpp').read_text().replace('#include "../contact/arms.cpp"',arm)
    code=(HERE/'reciprocal.cpp').read_text().replace('#include "overlap.cpp"',ov)
    key=digest(code.encode()+b''.join(f.read_bytes() for f in contact.FILES))
    so=HERE/('chord-'+key[:14]+'.dylib')
    if not so.exists():
        subprocess.run(['clang++','-O3','-std=c++17','-ffp-contract=off','-fno-fast-math','-fPIC','-shared','-x','c++','-','-iquote',str(HERE),'-o',str(so)],input=code.encode(),check=True)
    lib=ctypes.CDLL(str(so));ptr=ctypes.c_void_p;i=ctypes.c_int
    lib.start_images.argtypes=[i];lib.append_images.argtypes=[ptr,i,i,i]
    lib.propagate.argtypes=[ptr,i,ptr];lib.prep_reciprocal.argtypes=[ptr,i,i];lib.reciprocal_rows.argtypes=[ptr,i,i,ptr];return lib,key

def run(a):
    start=monotonic();raw=a.faces.read_bytes();parent=a.parent.read_bytes();p=json.loads(parent)
    if a.out.exists():raise FileExistsError(a.out)
    if 'rounds' in p:
        near,far=p['apex_models'];fp=a.parent.with_suffix('.npz');n=p['rounds'][-1]['live_rectangles'];w=p['rounds'][-1]['remaining_words']
        if p['sample'] or p['faces_sha256']!=digest(raw):raise ValueError('Incomplete input')
    else:
        near,far=p['model'],p['opposite'];fp=a.parent.parent/p['frontier'];n=p['history'][-1]['rectangles'];w=p['history'][-1]['words']
        if p['keys']['input']!=digest(raw):raise ValueError('Unexpected input')
    far0,perm=verify(json.loads(raw)['faces'],near)
    if far!=far0 or any(perm[perm[k]]!=k for k in perm):raise ValueError('Non-involutive or incompatible roles')
    m=near['roles']
    if any(perm[m[k]]!=m[j] for k,j in [('p','d'),('o','contact2'),('r','z'),('e','other')]):raise ValueError('Missing invariant')
    file=fp.read_bytes()
    if digest(file)!=p['frontier_sha256']:raise ValueError('Invalid frontier hash')
    with np.load(fp) as bank:rows=np.ascontiguousarray(bank['rows'],np.uint32)
    if len(rows)!=n or words(rows)!=w:raise ValueError('Incorrect frontier counts')
    lib,key=native();d=p['depth']
    lib.start_images(d);lib.append_images(rows.ctypes.data,0,len(rows),2)
    initial=monotonic()-start;hist=[]
    def rounds(phase):
        while True:
            prev=rows[:,4].copy();diag=np.zeros(5,np.int64);t=monotonic()
            if phase=='directed':lib.propagate(rows.ctypes.data,len(rows),diag.ctypes.data);free=diag[0]
            else:lib.reciprocal_rows(rows.ctypes.data,len(rows),2,diag.ctypes.data);free=diag[1]
            if np.any(rows[:,4]&~prev):raise ArithmeticError('Enlarged source domain')
            after=words(rows);before=sum(int(s).bit_count() for s in prev)
            item=dict(phase=phase,source_words=before,remaining_words=after,live_rectangles=int(np.count_nonzero(rows[:,4])),free_words=int(free),seconds=monotonic()-t)
            hist.append(item);print(item,flush=True)
            if after==before:break
    rounds('directed');lib.prep_reciprocal(rows.ctypes.data,len(rows),2);rounds('reciprocal')
    out=a.out.with_suffix('.npz');np.savez_compressed(out,rows=rows[rows[:,4]!=0])
    doc=dict(parent_sha256=digest(parent),parent_frontier_sha256=digest(file),native_sha256=key,faces_sha256=digest(raw),apex_models=[near,far],sample=0,depth=d,frontier_sha256=digest(out.read_bytes()),rounds=hist,prepared_seconds=initial,seconds=monotonic()-start,absence_complete=not bool(hist[-1]['remaining_words']))
    a.out.write_text(json.dumps(doc,indent=2))
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in ['faces','parent','out']:p.add_argument(name,type=Path)
    run(p.parse_args())
