"""Intersect verified contact boxes of different depths by exact signed dyadic ancestry."""
import argparse,json,os
from fractions import Fraction
from pathlib import Path
from time import monotonic
import numpy as np
from compare import digest,words,recognize

def validate(condition,why):
    if not condition:raise ValueError(why)
def read(path):
    data=path.read_bytes()
    return json.loads(data),digest(data)
def rows(path,sha,n,w,d):
    validate(digest(path.read_bytes())==sha,'Unsigned or changed frontier')
    with np.load(path) as bank:r=bank['rows']
    validate(r.dtype==np.uint32 and r.shape==(n,5) and words(r)==w and np.all(r[:,4]) and
             np.all(r[:,:2]<2) and np.all(r[:,2:4]<(1<<d)),'Wrong chart, size or masks')
    return r

def key(row,s):
    u,v,x,y=map(int,row[:4]);return u,v,x>>s,y>>s

def main(a):
    begin=monotonic();faces=a.faces.read_bytes();sf=digest(faces);fs=json.loads(faces)['faces']
    fine,fid=read(a.fine);coarse,cid=read(a.coarse);bars,bid=read(a.bars);rec,rid=read(a.reciprocal)
    grid,gid=read(a.grid);tr,tid=read(a.transport);mixed,mid=read(a.mixed)
    validate(all(z['faces_sha256']==sf for z in (fine,coarse,bars,rec,grid,tr)) and mixed['face_sha256']==sf,'Different face lists')
    validate(fine['full_common_scan'] and bars['global_frontier'] and not rec['sample'] and not coarse['sample'] and mixed['complete_source_scan'] and mixed['tested']==mixed['source_rectangles'],'An input is only a sample')
    m=grid['model'];verify=coarse['apex_models']
    validate(m in recognize(fs) and fine['model']==bars['model']==rec['apex_models'][0]==verify[0]==m and rec['apex_models']==verify,'Different labeled chart')
    validate((fine['three_bar_manifest_sha256'],fine['reciprocal_sha256'])==(bid,rid) and bars['parent_manifest_sha256']==rec['parent_sha256']==gid and
             bars['parent_frontier_sha256']==rec['parent_frontier_sha256']==grid['frontier_sha256'],'Different fine parent')
    validate(coarse['parent_sha256']==mixed['parent_sha256']==tid and coarse['mixed_sha256']==mid and
             coarse['parent_frontier_sha256']==mixed['retained_sha256'],'Different coarse parent')
    hi,lo=fine['depth'],coarse['depth']
    validate(hi==rec['depth']==bars['depth']==grid['history'][-1]['depth'] and lo==tr['depth']==mixed['depth'] and lo<=hi,'Inconsistent dyadic levels')
    # Authenticate the historical depth-lo contact manifest after its directory
    # was advanced to hi. Overlap checks the same construction for transported input.
    hist=a.grid.parent/f'depth-{lo}.npz'
    anc=dict(grid,history=grid['history'][:lo+1],frontier=hist.name,frontier_sha256=digest(hist.read_bytes()))
    anc['elapsed']=sum(s['seconds'] for s in anc['history']);anc['complete']=not anc['history'][-1]['rectangles']
    validate(tr['source_contact_sha256']==digest(json.dumps(anc,indent=2).encode()),'Different historical base chart')
    r=rows(a.fine.parent/fine['frontier'],fine['frontier_sha256'],fine['remaining_rectangles'],fine['remaining_words'],hi)
    total=coarse['rounds'][-1]
    co=rows(a.coarse.with_suffix('.npz'),coarse['frontier_sha256'],total['live_rectangles'],total['remaining_words'],lo)
    index={key(row,0):int(row[4]) for row in co}
    validate(len(index)==len(co) and len({key(row,0) for row in r})==len(r),'Duplicate chart cell')
    for row in r:row[4]=int(row[4])&index.get(key(row,hi-lo),0)
    kept=r[r[:,4]!=0];w=words(kept);a.out.parent.mkdir(exist_ok=True,parents=True)
    validate(not a.out.exists() and not a.out.with_suffix('.npz').exists(),'Refusing to replace an existing receipt')
    fp=a.out.with_suffix('.npz');np.savez_compressed(fp,rows=kept)
    h=dict(depth=hi,live_rectangles=len(kept),remaining_words=w)
    signed=str(Fraction(w,128*4**hi));area=str(Fraction(len(kept),4*4**hi))
    paths={n:getattr(a,n) for n in ('fine','coarse','bars','reciprocal','grid','transport','mixed')}
    z=dict(kind='signed_dyadic_intersection',scope='Two complete whole-body outer covers in the same oriented contact chart, sampled at different levels. Contains every admissible body; surviving cells are unresolved.',
           faces_sha256=sf,frontier=fp.name,frontier_sha256=digest(fp.read_bytes()),source_map={k:{'path':os.path.relpath(p,a.out.parent),'sha256':digest(p.read_bytes())} for k,p in paths.items()},
           combine_sha256=digest(Path(__file__).read_bytes()),sample=0,model=m,apex_models=verify,
           overlap_kernel_sha256=coarse['native_sha256'],fine_parent_sha256=fid,coarse_parent_sha256=cid,
           depth=hi,coarse_depth=lo,rounds=[h],history=[dict(depth=hi,rectangles=len(kept),words=w)],latest_open_signed=signed,latest_open_unsigned=area,
           fine_count=[len(r),fine['remaining_words']],coarse_count=[len(co),total['remaining_words']],stable=False,
           seconds=monotonic()-begin,global_body_absence=not len(kept),global_disk_census_complete=False)
    with a.out.open('x') as f:json.dump(z,f,indent=2)
    print(h, signed, area)
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for k in ('faces','fine','coarse','bars','reciprocal','grid','transport','mixed','out'):p.add_argument(k,type=Path)
    main(p.parse_args())
