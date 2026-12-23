"""Full-domain two-fold disk closure or whole-body extension, with optional prior chart."""
import argparse,ctypes,json,subprocess,sys,zlib
from fractions import Fraction
from pathlib import Path
from time import monotonic
import numpy as np
from search import HERE,OUT,recognize,digest,FILES

def grid(lib,faces,model,directory):
    sys.path.insert(0,str(OUT/'c50-pyramid-global/join'))
    from index import load_index
    ps,meta,plan=load_index(directory,1024)
    if faces!=plan['whole_body_faces']:raise ValueError('Foreign face list mismatch')
    s=plan['schedule'];ts=plan['disk_to_input_labels'];fs=plan['disk_faces'];base={ts[z] for z in fs[s['face']]};R=model['roles']
    if base!={R['hub'],R['a'],R['e']} or [{ts[z] for z in k} for k in s['seed_folds']]!=[{R['e'],R['hub']},{R['e'],R['a']}]:raise ValueError('Foreign base or axes differ')
    # The first two generated operations hinge the corresponding triangle and pentagon.
    ops=s['witness']['steps'][:2]
    if any(step['op']!='fold' for step in ops):raise ValueError('Unsupported prior chart')
    expected=[{R['e'],R['hub'],R['p']},set(model['pinned_pentagon'])]
    if [{ts[z] for z in fs[step['to_face']]} for step in ops]!=expected:raise ValueError('Foreign tip convention differs')
    lib.init_grid.argtypes=[ctypes.c_int,ctypes.c_void_p];lib.init_grid(1024,np.ascontiguousarray(ps).ctypes.data)
    return meta

def registered(m,faces):
    ids=m['roles'];a,b=ids['left'],ids['right']
    panel=[f for f in faces if len(f)==5 and a in f and b in f and (f.index(a)-f.index(b))%5 in (1,4)]
    if len(panel)!=1:return False
    f=panel[0];i=f.index(a);inc=1 if f[(i+1)%5]==b else -1
    units={frozenset((j,k)) for row in faces if len(row)==3 for j,k in zip(row,row[1:]+row[:1])}
    if frozenset((ids['b'],f[(i-inc)%5])) not in units or frozenset((ids['tip'],f[(i+2*inc)%5])) not in units:return False
    if frozenset((ids['middle'],ids['left'],ids['right'])) not in {frozenset(row) for row in faces if len(row)==3}:return False
    # Explicitly require both local fan cyclic orders used by the optional proper test.
    for v,cyc in [(ids['hub'],['middle','a','e','p','r']),(ids['middle'],['hub','a','left','right','r'])]:
        labels=[ids[k] for k in cyc]
        if any(frozenset((v,labels[j],labels[(j+1)%5])) not in {frozenset(row) for row in faces if len(row)==3} for j in range(5)):return False
    return True
def main(a):
    raw=a.input.read_bytes();fs=json.loads(raw)['faces'];models=[m for m in recognize(fs) if registered(m,fs)]
    if not models:raise ValueError('Required loops not recognized')
    src=HERE/'extra.cpp';key=digest(b''.join(f.read_bytes() for f in [src,*FILES]));dll=HERE/('extra-'+key[:16]+'.dylib')
    if not dll.exists():subprocess.run(['clang++','-O3','-std=c++17','-fPIC','-shared','-ffp-contract=off','-fno-fast-math',str(src),'-o',str(dll)],check=True)
    lib=ctypes.CDLL(str(dll));lib.extra_rows.argtypes=[ctypes.c_int,ctypes.c_int,ctypes.c_int,np.ctypeslib.ndpointer(np.uint32,ndim=2,flags='C_CONTIGUOUS')]
    meta=grid(lib,fs,models[0],a.grid) if a.grid else None
    if meta and not a.body:raise ValueError('Whole-body frontier cannot remove disk roots.')
    mode=int(a.body)+2*int(a.proper)
    a.out.mkdir(parents=True,exist_ok=True);rec=a.out/'run.json';pc=np.array([i.bit_count() for i in range(256)],dtype=np.uint8)
    start=monotonic();history=[];d=0;row=np.array([[x,y,0,0,0xffffffff] for x in range(2) for y in range(2)],np.uint32)
    if rec.exists():
        previous=json.loads(rec.read_bytes())
        if (digest(raw),key,meta,mode)!=(previous['faces_sha256'],previous['kernel_sha256'],previous['foreign'],previous['mode']):raise ValueError('Wrong resume')
        p=a.out/previous['frontier'];assert digest(p.read_bytes())==previous['frontier_sha256'];row=np.load(p)['rows'];history=previous['history'];d=history[-1]['depth']+1
    while d<=a.depth:
        if d:
            row=np.repeat(row,4,axis=0);row[:,2:4]=2*row[:,2:4]+np.tile([[0,0],[0,1],[1,0],[1,1]],(len(row)//4,1)).astype(np.uint32)
        tick=monotonic()
        if d>=2:lib.extra_rows(len(row),d,mode,row)
        row=row[row[:,4]!=0];sign=int(pc[np.ascontiguousarray(row[:,4]).view(np.uint8)].sum())
        p=a.out/f'depth-{d}.npz';np.savez_compressed(p,rows=row);hist=dict(depth=d,rectangles=len(row),words=sign,open_area=str(Fraction(len(row),4*4**d)),open_signed=str(Fraction(sign,128*4**d)),seconds=monotonic()-tick);history.append(hist)
        out=dict(scope='Two necessary/sufficient disk metric equations on regular half-turn sheets; unresolved singular pivots retained. Optional body and embedding predicates identified by mode and foreign.',mode=mode,faces_sha256=digest(raw),kernel_sha256=key,model=models[0],foreign=meta,history=history,frontier=p.name,frontier_sha256=digest(p.read_bytes()),elapsed=sum(h['seconds'] for h in history),complete=len(row)==0)
        tmp=a.out/'.tmp';tmp.write_text(json.dumps(out,indent=2));tmp.replace(rec)
        print(d,len(row),float(Fraction(hist['open_area'])),float(Fraction(hist['open_signed'])),round(hist['seconds'],3),flush=True)
        if len(row)==0 or monotonic()-start>a.seconds:break
        d+=1
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('input',type=Path);p.add_argument('out',type=Path);p.add_argument('--depth',type=int,default=9);p.add_argument('--seconds',type=float,default=45);p.add_argument('--grid',type=Path);p.add_argument('--body',action='store_true');p.add_argument('--proper',action='store_true');main(p.parse_args())
