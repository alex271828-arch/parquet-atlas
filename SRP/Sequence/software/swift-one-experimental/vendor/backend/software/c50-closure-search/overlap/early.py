"""Route a complete saved angular frontier into enlarged boxes for a free-circle finish."""
import argparse,ctypes,json,sys,subprocess
from collections import deque
from datetime import datetime
from time import monotonic
from pathlib import Path
import numpy as np
from search import contact,HERE,digest
from reciprocal import words
def native():
    src=HERE/'early.cpp';kernel=HERE.parent/'mixed/endcircle/circle.cpp';cr=HERE.parent/'contact_cross/cross.cpp'
    key=digest(b''.join(f.read_bytes() for f in (src,kernel,cr,*contact.FILES)))
    lib=HERE/('early-'+key[:15]+'.dylib')
    if not lib.exists():subprocess.run(['clang++','-O3','-std=c++17','-fPIC','-shared','-ffp-contract=off','-fno-fast-math',str(src),'-o',str(lib)],check=True)
    c=ctypes.CDLL(str(lib));c.try_circle.argtypes=[ctypes.c_double]*4+[ctypes.c_int]*2+[ctypes.c_uint]*2+[ctypes.c_int]*2+[ctypes.c_void_p];return c,key

def run(a):
    orig=a.parent.read_bytes();p=json.loads(orig);raw=a.faces.read_bytes();fs=json.loads(raw)['faces']
    if 'rounds' in p:
        assert p['faces_sha256']==digest(raw) and not p['sample'] and p['depth']==a.depth
        fp=a.parent.with_suffix('.npz');n=p['rounds'][-1]['live_rectangles'];w=p['rounds'][-1]['remaining_words'];near=p['apex_models'][0]
        assert digest(fp.read_bytes())==p['frontier_sha256']
    else:
        assert p['keys']['input']==digest(raw)
        ent=next(h for h in p['history'] if h['depth']==a.depth);fp=a.parent.parent/f'depth-{a.depth}.npz';n=ent['rectangles'];w=ent['words'];near=p['model']
    # All support, angular frames, bar 22 and incident fan must be checked.
    import importlib.util
    prev=sys.modules.get('search');sys.modules['search']=contact
    try:
        sys.path.insert(0,str(HERE.parent/'contact_cross'))
        from fan import recognized
        if not recognized(near,fs):raise ValueError('Invalid panel/fan')
    finally:sys.modules['search']=prev
    with np.load(fp) as bank:r=np.ascontiguousarray(bank['rows'],np.uint32)
    assert len(r)==n and words(r)==w
    if a.out.exists():raise FileExistsError(a.out)
    lib,key=native();st=monotonic();num=0;c=0;closed=[];left=[];tick=0;sel0=np.arange(len(r));scale=2**(a.depth-1)
    # Unlike the ordinary dyadic refinement, divide groups only at existing
    # rows. Every successful padded rectangle proves a larger region empty.
    todo=[];state={}
    for ct in range(2):
        for cv in range(2):
            for sign in (False,True):
                ids=sel0[(r[:,0]==ct)&(r[:,1]==cv)&((r[:,2]>=scale)==sign)]
                if len(ids):todo.append((ids,0))
    todo=deque(todo)
    if a.only_singular:
        src=HERE/'route.cpp';routekey=digest(b''.join(f.read_bytes() for f in [src,*contact.FILES]));so=HERE/('route-'+routekey[:14]+'.dylib')
        if not so.exists():subprocess.run(['clang++','-O3','-std=c++17','-fPIC','-shared','-ffp-contract=off','-fno-fast-math',str(src),'-o',str(so)],check=True)
        route=ctypes.CDLL(str(so));route.route_rows.argtypes=[ctypes.c_void_p,ctypes.c_int,ctypes.c_int,ctypes.c_double]
        rr=r.copy();route.route_rows(rr.ctypes.data,len(rr),a.depth,a.gap)
        active=rr[:,4]!=0
        todo=deque((i[active[i]],d) for i,d in todo if any(active[i]));left.extend(sel0[~active].tolist())
    while todo and monotonic()-st<a.seconds:
        idx,dep=todo.popleft() if a.breadth else todo.pop();row=r[idx];lo=row[:,2:4].min(0);hi=row[:,2:4].max(0)+1;box=[lo[0],hi[0],lo[1],hi[1]]
        mask=int(np.bitwise_or.reduce(row[:,4]));ct,cv=map(int,row[0,:2]);width=np.maximum(1,hi-lo)
        count=np.zeros(1,np.int32);run=False
        if max(width)/scale<a.start_width or len(idx)==1:
            physical=np.array(box)/scale-1;num+=1
            run=bool(lib.try_circle(*physical,ct,cv,mask,a.mode,a.ring_depth,a.group_nodes,count.ctypes.data))
            c+=int(count[0])
        if run:
            closed.append(dict(box=[int(t) for t in box],chart=[ct,cv],mask=mask,source_rows=len(row),source_words=words(row),nodes=int(count[0])))
        elif len(idx)<=a.min_rows:left.extend(idx.tolist())
        else:
            # Split along the longest occupied-coordinate span at its largest
            # gap (or balanced median when gaps are small).
            axis=int(np.argmax(width));v=row[:,axis+2];uq,count=np.unique(v,return_counts=True)
            gaps=np.diff(uq);mid=int(np.argmax(gaps))
            if gaps[mid]*4<width[axis]:
                mid=min(len(uq)-2,int(np.searchsorted(np.cumsum(count),len(row)//2)))
            k=uq[mid];leftidx=idx[v<=k];rightidx=idx[v>k]
            if not len(leftidx) or not len(rightidx):raise ArithmeticError('Unsplittable')
            todo.extend([(rightidx,dep+1),(leftidx,dep+1)])
    for idx,dep in todo:left.extend(idx.tolist())
    leftidx=np.array(left,np.int64);rem=r[leftidx];out=a.out.with_suffix('.npz');np.savez_compressed(out,rows=rem)
    excl=sum(i['source_words'] for i in closed)
    assert excl+words(rem)==w and sum(i['source_rows'] for i in closed)+len(rem)==n
    doc=dict(parent_sha256=digest(orig),source_sha256=digest(fp.read_bytes()),face_sha256=digest(raw),native_sha256=key,source_depth=a.depth,mode=a.mode,source_words=w,source_rows=n,closed=closed,remaining_rows=len(rem),remaining_words=words(rem),frontier_sha256=digest(out.read_bytes()),boxes_tried=num,arc_nodes=c,seconds=monotonic()-st)
    a.out.write_text(json.dumps(doc,indent=2));print(a.depth,len(rem),words(rem),num,c,round(doc['seconds'],3),flush=True)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    for k in ('faces','parent','out'):p.add_argument(k,type=Path)
    p.add_argument('--depth',type=int,required=True);p.add_argument('--mode',type=int,choices=[1,12,28,44],default=44)
    p.add_argument('--start-width',type=float,default=.002);p.add_argument('--ring-depth',type=int,default=14);p.add_argument('--group-nodes',type=int,default=5000);p.add_argument('--seconds',type=float,default=55);p.add_argument('--min-rows',type=int,default=1);p.add_argument('--breadth',action='store_true');p.add_argument('--only-singular',action='store_true');p.add_argument('--gap',type=float,default=0.);run(p.parse_args())
