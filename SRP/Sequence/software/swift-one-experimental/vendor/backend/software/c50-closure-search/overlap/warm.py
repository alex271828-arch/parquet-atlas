"""Refine a chord-conditioned frontier with the same local whole-body rules."""
import argparse,ctypes,json,sys
from pathlib import Path
from time import monotonic
import numpy as np
from search import contact,HERE,digest,verify
from chord import native
from reciprocal import words
sys.modules['search']=contact
sys.path.insert(0,str(HERE.parent))
import iterate as driver

def run(a):
    t=monotonic();raw=a.faces.read_bytes();fs=json.loads(raw)['faces'];p=json.loads(a.parent.read_bytes());m,far=p['apex_models']
    if p['faces_sha256']!=digest(raw) or p['sample'] or m not in contact.recognize(fs):raise ValueError('Unsupported input or partial source')
    opp,perm=verify(fs,m);assert opp==far and all(perm[perm[k]]==k for k in perm)
    assert all(perm[m['roles'][k]]==m['roles'][j] for k,j in [('p','d'),('o','contact2'),('r','z'),('e','other')])
    src=a.parent.with_suffix('.npz');source=src.read_bytes()
    if digest(source)!=p['frontier_sha256']:raise ValueError('Changed source')
    with np.load(src) as bank:rows=np.ascontiguousarray(bank['rows'],np.uint32)
    assert words(rows)==p['rounds'][-1]['remaining_words'] and len(rows)==p['rounds'][-1]['live_rectangles']
    cycle,cycle_key=native();assert cycle_key==p['native_sha256'];assert driver.registered(m,fs)
    local,local_key=driver.clip_kernel(HERE.parent/'contact/extra.cpp',driver.FILES,'extra');local.extra_rows.argtypes=[ctypes.c_int]*3+[ctypes.c_void_p]
    cross=driver.load_module('otherpanel',HERE.parent/'contact_cross/compare.py');assert cross.check_model(m,fs);panel,panel_key=cross.native()
    mx=driver.load_module('othermixed',HERE.parent/'mixed/mix.py');heights,height_key=driver.clip_kernel(HERE.parent/'mixed/transport.cpp',mx.FILES,'back');heights.mixed_back.argtypes=[ctypes.c_int]*4+[ctypes.c_void_p]
    hist=[];a.out.mkdir(exist_ok=False,parents=True);offset=np.array([[0,0],[0,1],[1,0],[1,1]],np.uint32)
    for d in range(p['depth']+1,a.depth+1):
        if monotonic()-t>=a.seconds or not len(rows):break
        tick=monotonic();r=np.repeat(rows,4,axis=0);r[:,2:4]=2*r[:,2:4]+np.tile(offset,(len(rows),1))
        local.extra_rows(len(r),d,3,r.ctypes.data);r=r[r[:,4]!=0];panel.cross_rows(len(r),d,r);r=r[r[:,4]!=0]
        for j in [0,1]:heights.mixed_back(len(r),d,j,2,r.ctypes.data);r=r[r[:,4]!=0]
        cycle.start_images(d);cycle.append_images(r.ctypes.data,0,len(r),2);counts=[]
        for phase in (0,1):
            if phase:cycle.prep_reciprocal(r.ctypes.data,len(r),2)
            while True:
                before=words(r);stat=np.zeros(5,np.int64)
                if phase:cycle.reciprocal_rows(r.ctypes.data,len(r),2,stat.ctypes.data)
                else:cycle.propagate(r.ctypes.data,len(r),stat.ctypes.data)
                after=words(r);counts.append([phase,before,after])
                if before==after:break
        rows=r[r[:,4]!=0];fp=a.out/f'depth-{d}.npz';np.savez_compressed(fp,rows=rows)
        h=dict(depth=d,words=words(rows),rectangles=len(rows),seconds=monotonic()-tick,rounds=counts,frontier_sha256=digest(fp.read_bytes()));hist.append(h)
        doc=dict(keys=dict(input=digest(raw),local=local_key,panel=panel_key,height=height_key,cycle=cycle_key),frontier=fp.name,frontier_sha256=h['frontier_sha256'],model=m,opposite=far,relabeling=perm,parent_sha256=digest(a.parent.read_bytes()),parent_asset_sha256=digest(source),depth=d,history=hist,seconds=monotonic()-t)
        (a.out/'run.json').write_text(json.dumps(doc,indent=2));print(d,h['words'],len(rows),h['seconds'],'total',doc['seconds'],flush=True)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    for k in ('faces','parent','out'):p.add_argument(k,type=Path)
    p.add_argument('--depth',type=int,default=20);p.add_argument('--seconds',type=float,default=55);run(p.parse_args())
