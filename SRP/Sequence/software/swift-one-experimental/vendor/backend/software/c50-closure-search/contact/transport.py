"""Transfer independently covered diagonal-fold cells to the contact torus. Whole-body scope."""
import argparse,ctypes,json,subprocess
from fractions import Fraction
from pathlib import Path
from time import monotonic
import numpy as np
from search import native,FILES,HERE,OUT,digest,recognize
from extra import registered

def prefix(rows,N):
    level=N.bit_length()-1;arr=np.zeros((16,N+1,N+1,N+1),np.int32)
    for d in np.unique(rows[:,0]):
        r=rows[(rows[:,0]==d)&(rows[:,6]!=0)];k=np.asarray(r[:,1:4],dtype=np.int64)
        if d>level:
            # Include neighboring bins at shared closed dyadic endpoints.
            shift=int(d-level);lo=np.maximum(0,(k-1)>>shift);hi=np.minimum(N-1,(k+1)>>shift)
        else:
            shift=int(level-d);lo=np.maximum(0,(k<<shift)-1);hi=np.minimum(N-1,(k+1)<<shift)
        ch=r[:,4]*2+r[:,5]
        for mask in range(8):
            coord=[(hi[:,j]+1) if mask>>j&1 else lo[:,j] for j in range(3)]
            np.add.at(arr,(ch,*coord),-1 if mask.bit_count()%2 else 1)
    occ=arr[:,:N,:N,:N].cumsum(1).cumsum(2).cumsum(3)>0;arr[:]=0
    arr[:,1:,1:,1:]=occ.cumsum(1).cumsum(2).cumsum(3)
    return arr

def lineage(foreign,target):
    # Resolve only solver lineage along the original diagonal chart. The
    # coordinate model must be an ancestor, not just a same-face-list file.
    directory=next((p for p in [foreign,*foreign.parents] if p.name=='runs'),None)
    if directory is None:raise ValueError('Unknown source chart directory')
    cache={}
    for f in directory.glob('**/run.json'):
        raw=f.read_bytes();cache[digest(raw)]=json.loads(raw)
    chain=[];key=digest((foreign/'run.json').read_bytes())
    while key!=target:
        if key in chain or key not in cache:raise ValueError('Coordinate proof has no original metric ancestor')
        chain.append(key);r=cache[key]
        if 'source_metric_sha256' in r:key=r['source_metric_sha256']
        elif 'source_parent_sha256' in r:key=r['source_parent_sha256']
        elif 'parent_sha256' in r:key=r['parent_sha256']
        else:raise ValueError('Source is not a diagonal-chart transport or refinement')
    return chain+[target]

def main(a):
    start=monotonic();raw=a.input.read_bytes();fs=json.loads(raw)['faces'];model=next(m for m in recognize(fs) if registered(m,fs))
    prevraw=(a.parent/'run.json').read_bytes();parent=json.loads(prevraw)
    foreignraw=(a.foreign/'run.json').read_bytes();foreign=json.loads(foreignraw)
    if not (foreign['face_sha256']==parent['faces_sha256']==digest(raw)):raise ValueError('Mismatched faces')
    if not parent['mode']&1 or foreign.get('global_disk_search_complete') is not False:raise ValueError('Expected whole-body frontier')
    if parent['model']!=model:raise ValueError('Different contact chart')
    # The diagonal map is discovered from the face list; foreign chart signer,
    # denominator, center and compact convention are bound to the source model.
    M=model['roles']; expected=[M[k] for k in ['hub','r','right','left','a']]
    source=a.diagonal
    D=json.loads((source/'run.json').read_bytes())
    if D['face_sha256']!=digest(raw) or D['ring']!=expected or D['apex']!=M['middle']:
        raise ValueError('Foreign chart does not use the registered fan')
    ancestry=lineage(a.foreign,digest((source/'run.json').read_bytes()))
    def frontier(dct,path):
        path=path/dct['frontier'] if 'frontier' in dct else path/dct['frontier_file']
        assert digest(path.read_bytes())==dct['frontier_sha256']
        with np.load(path) as z:return z['rows']
    rows=frontier(foreign,a.foreign);mode_src=HERE/'transport.cpp';key=digest(b''.join(x.read_bytes() for x in [mode_src,*FILES]));dll=HERE/('transport-'+key[:16]+'.dylib')
    if not dll.exists():subprocess.run(['clang++','-O3','-std=c++17','-fPIC','-shared','-ffp-contract=off','-fno-fast-math',str(mode_src),'-o',str(dll)],check=True)
    lib=ctypes.CDLL(str(dll));lib.prepare_transport.argtypes=[ctypes.c_int,ctypes.c_void_p]
    lib.transport_rows.argtypes=[ctypes.c_int,ctypes.c_int,np.ctypeslib.ndpointer(np.uint32,ndim=2,flags='C_CONTIGUOUS')]
    sz=1<<a.power;P=prefix(rows,sz);lib.prepare_transport(sz,P.ctypes.data);del P
    r=frontier(parent,a.parent);dep=parent['history'][-1]['depth'];before=len(r);words=sum(int(z).bit_count() for z in r[:,4]);clock=monotonic()
    lib.transport_rows(len(r),dep,r);r=r[r[:,4]!=0];after=sum(int(z).bit_count() for z in r[:,4])
    a.out.mkdir(parents=True,exist_ok=True);p=a.out/'frontier.npz';np.savez_compressed(p,rows=r)
    res=dict(scope='Intersection of two whole-body outer covers, singular and uncertain signed branches retained.',faces_sha256=digest(raw),native_sha256=key,source_contact_sha256=digest(prevraw),
             source_diagonal_sha256=digest(foreignraw),source_primary_model_sha256=digest((source/'run.json').read_bytes()),chart_lineage=ancestry,power=a.power,
             depth=dep,rectangles_before=before,rectangles_after=len(r),words_before=words,words_after=after,open_area=str(Fraction(len(r),4*4**dep)),open_signed=str(Fraction(after,128*4**dep)),
             frontier=p.name,frontier_sha256=digest(p.read_bytes()),filter_seconds=monotonic()-clock,total_seconds=monotonic()-start)
    with (a.out/'run.json').open('x') as f:json.dump(res,f,indent=2)
    print(res)
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for k in ['input','parent','foreign','diagonal','out']:p.add_argument(k,type=Path)
    p.add_argument('--power',type=int,default=6);main(p.parse_args())
