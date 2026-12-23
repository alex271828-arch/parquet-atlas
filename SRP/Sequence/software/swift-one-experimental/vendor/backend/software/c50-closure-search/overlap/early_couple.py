"""Transport both placements inside the reduced frontier from a circle pass."""
import argparse, json
from pathlib import Path
from time import monotonic
import numpy as np
from search import contact,verify,digest
from reciprocal import words
from chord import native

def main(a):
    t=monotonic();doc=a.parent.read_bytes();p=json.loads(doc);raw=a.faces.read_bytes();fs=json.loads(raw)['faces']
    if p['face_sha256']!=digest(raw):raise ValueError('Different face list')
    m=contact.recognize(fs)[0];far,perm=verify(fs,m);roles=m['roles']
    if any(perm[perm[k]]!=k for k in perm) or any(perm[roles[k]]!=roles[j] for k,j in [('p','d'),('o','contact2'),('r','z'),('e','other')]):raise ValueError('Invalid involution or invariant distance')
    fp=a.parent.with_suffix('.npz');asset=fp.read_bytes()
    if digest(asset)!=p['frontier_sha256']:raise ValueError('Wrong frontier')
    with np.load(fp) as bank:r=np.ascontiguousarray(bank['rows'],np.uint32)
    if len(r)!=p['remaining_rows'] or words(r)!=p['remaining_words']:raise ValueError('Incomplete source')
    lib,key=native();d=p['source_depth'];lib.start_images(d);lib.append_images(r.ctypes.data,0,len(r),2);hist=[]
    for phase in ('directed','reciprocal'):
        if phase=='reciprocal':lib.prep_reciprocal(r.ctypes.data,len(r),2)
        while True:
            old=r[:,4].copy();s=np.zeros(5,np.int64)
            if phase=='directed':lib.propagate(r.ctypes.data,len(r),s.ctypes.data)
            else:lib.reciprocal_rows(r.ctypes.data,len(r),2,s.ctypes.data)
            if np.any(r[:,4]&~old):raise ArithmeticError('Invalid expansion')
            after=words(r);before=sum(int(x).bit_count() for x in old)
            hist.append([phase,before,after])
            if before==after or not after:break
        if not after:break
    r=r[r[:,4]!=0];out=a.out.with_suffix('.npz');np.savez_compressed(out,rows=r)
    result=dict(parent_sha256=digest(doc),source_sha256=digest(asset),face_sha256=digest(raw),kernel=key,source_depth=d,history=hist,remaining_words=words(r),remaining_rows=len(r),frontier_sha256=digest(out.read_bytes()),seconds=monotonic()-t)
    a.out.write_text(json.dumps(result,indent=2));print(result)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    for k in ('faces','parent','out'):p.add_argument(k,type=Path)
    main(p.parse_args())
