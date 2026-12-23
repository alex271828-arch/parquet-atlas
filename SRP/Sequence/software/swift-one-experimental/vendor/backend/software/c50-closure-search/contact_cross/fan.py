"""Measure the four-anchor circuit on the intersection of two frozen whole-body covers."""
import argparse,ctypes,json,subprocess
from fractions import Fraction
from pathlib import Path
from time import monotonic
import numpy as np
from compare import ROOT,FILES,check_model,recognize,digest,words

def recognized(m,faces):
    if not check_model(m,faces):return False
    v=m['roles'];l,r=v['left'],v['right']
    p=next(f for f in faces if len(f)==5 and {l,r}<=set(f) and (f.index(l)-f.index(r))%5 in (1,4))
    i=p.index(l);s=1 if p[(i+1)%5]==r else -1
    a,b=p[(i+2*s)%5],p[(i+3*s)%5]
    far=m['halfturn_tip'];q=m['right_pentagon']
    if q[:3]!=[far,v['contact2'],v['other']]:return False
    other=q[-1];tri={frozenset(f) for f in faces if len(f)==3}
    return any(all(frozenset((n,x,y)) in tri for x,y in ((a,b),(a,far),(far,other)))
               for n in set().union(*map(set,faces))-{a,b,far,other})

def native():
    src=ROOT/'cross.cpp';key=digest(b''.join(z.read_bytes() for z in [src,*FILES]))
    dll=ROOT/('fan-'+key[:14]+'.dylib')
    if not dll.exists():subprocess.run(['clang++','-O3','-std=c++17','-fPIC','-shared','-ffp-contract=off','-fno-fast-math',str(src),'-o',str(dll)],check=True)
    lib=ctypes.CDLL(str(dll))
    lib.cross_rows.argtypes=[ctypes.c_int,ctypes.c_int,np.ctypeslib.ndpointer(np.uint32,ndim=2,flags='C_CONTIGUOUS')]
    lib.cross_control.argtypes=[ctypes.c_void_p]
    return lib,key

def checked(manifest,fp):
    b=fp.read_bytes()
    if manifest['frontier_sha256']!=digest(b):raise ValueError('Wrong saved frontier')
    return np.load(fp)['rows']

def both(s1,s2):
    # Keys are the exact chart and dyadic indices, rather than a geometric tolerance.
    def key(row):return tuple(int(x) for x in row[:4])
    index={key(r):int(r[4]) for r in s1}
    rows=s2.copy()
    for r in rows:r[4]=int(r[4])&index.get(key(r),0)
    return rows[rows[:,4]!=0]

def main(a):
    raw=a.faces.read_bytes();fs=json.loads(raw)['faces'];bm=a.bar3/'run.json';bra=bm.read_bytes();b=json.loads(bra)
    ora=a.reciprocal.read_bytes();o=json.loads(ora);m=b['model']
    if b['faces_sha256']!=digest(raw) or o['faces_sha256']!=b['faces_sha256'] or not b['global_frontier'] or o['sample']:raise ValueError('Need full same-face ancestors')
    if (o['parent_sha256'],o['parent_frontier_sha256'],o['depth'])!=(b['parent_manifest_sha256'],b['parent_frontier_sha256'],b['depth']):raise ValueError('Different contact frontiers')
    if o['apex_models'][0]!=m or m not in recognize(fs) or not recognized(m,fs):raise ValueError('Unregistered circuit')
    base=checked(b,a.bar3/b['frontier']);old=checked(o,a.reciprocal.with_suffix('.npz'))
    common=both(base,old);common_words=words(common);lib,key=native()
    rows=common
    if a.sample and a.sample<len(rows):
        indices=np.sort(np.random.default_rng(2250).choice(len(rows),a.sample,replace=False));rows=rows[indices]
    before=len(rows);old_words=words(rows);clock=monotonic();rows=rows.copy()
    for j in range(0,len(rows),2048):lib.cross_rows(len(rows[j:j+2048]),b['depth'],rows[j:j+2048])
    elapsed=monotonic()-clock;rows=rows[rows[:,4]!=0];after=words(rows);a.out.mkdir(parents=True,exist_ok=True)
    p=a.out/'frontier.npz';np.savez_compressed(p,rows=rows)
    result=dict(scope='Four-anchor fan at the third bar, same 20 and panel sign; intersection of previous two whole-body covers.',
        native_sha256=key,faces_sha256=digest(raw),model=m,three_bar_manifest_sha256=digest(bra),reciprocal_sha256=digest(ora),
        depth=b['depth'],common_rectangles=len(common),common_words=common_words,sample_seed=2250 if a.sample else None,
        tested_rectangles=before,tested_words=old_words,remaining_rectangles=len(rows),remaining_words=after,seconds=elapsed,
        full_common_scan=not bool(a.sample),frontier_sha256=digest(p.read_bytes()),frontier=p.name)
    if not a.sample:result.update(open_area=str(Fraction(len(rows),4*4**b['depth'])),open_signed=str(Fraction(after,128*4**b['depth'])),complete=not len(rows))
    with (a.out/'run.json').open('x') as f:json.dump(result,f,indent=2)
    print({k:result[k] for k in ('common_rectangles','common_words','tested_rectangles','tested_words','remaining_rectangles','remaining_words','seconds')},flush=True)
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for k in ['faces','bar3','reciprocal','out']:p.add_argument(k,type=Path)
    p.add_argument('--sample',type=int,default=0)
    main(p.parse_args())
