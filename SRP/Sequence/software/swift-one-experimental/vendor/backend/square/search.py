"""Full-domain necessary two-contact square closure, with finite budgets retaining an exact frontier."""
import ctypes,os,json,subprocess,sys
from fractions import Fraction
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
from itertools import product
from pathlib import Path
from time import monotonic
import numpy as np
if __package__:
    from .model import recognize
else:
    from model import recognize
HERE=Path(__file__).resolve().parent
SRC=HERE.parent/'software'
BINS=SRC/'c50-closure-search/contact'
PC=np.array([i.bit_count() for i in range(256)],np.uint8)
def words(rows):return int(PC[np.ascontiguousarray(rows[:,4]).view(np.uint8)].sum())
def digest(b):return sha256(b).hexdigest()
def kernel(out):
    f=HERE/'square.cpp'
    files=[f,HERE/"proper.hpp",BINS/'arms.cpp',*[SRC/'c50-pyramid-global'/n for n in ('algebra/linear.cpp','algebra/slice.cpp','algebra/grid.hpp','cover/contract.cpp','cover/native.cpp')]]
    key=digest(b''.join(v.read_bytes() for v in files))
    p=out/('square-'+key[:12]+'.dylib')
    if not p.exists():
        tmp=p.with_suffix('.%s.tmp'%os.getpid())
        subprocess.run(['c++','-O3','-fno-fast-math','-ffp-contract=off','-std=c++17','-fPIC','-shared','-I'+str(BINS),str(f),'-o',str(tmp)],check=True)
        tmp.replace(p)
    lib=ctypes.CDLL(str(p));fn=lib.square_run;fn.argtypes=[ctypes.c_void_p,ctypes.c_int,ctypes.c_int];fn.restype=None;return fn,key,lib
def prepare(lib,fs,m):
    order=('o','j','u','v','k','lx','la','lb','ly','rx','ra','rb','ry','h','l','s','r','ll','rr','cap','end','pole','a17','a10')
    ids={m[k]:i for i,k in enumerate(order) if k in m and (k!='end' or 'pole' in m)}
    stage=[0]*13+[1]*4+[2]*3+[3]*4
    ptr=ctypes.c_void_p
    lib.register_cross.argtypes=[ctypes.c_int,ptr,ctypes.c_int,ptr,ctypes.c_int]
    lib.register_chord.argtypes=[ctypes.c_int]*4
    lib.start_model(int('pole' in m))
    edges={tuple(sorted((a,b))) for f in fs for a,b in zip(f,f[1:]+f[:1]) if a in ids and b in ids}
    count=0;bars=0
    for f in fs:
        for i,a in enumerate(f):
            for j in range(i):
                b=f[j];gap=min(i-j,len(f)-(i-j))
                if a not in ids or b not in ids or gap!=1 and len(f) not in (4,5):continue
                if len(f)==5 and gap==2:typ=3
                else:typ=gap
                x,y=ids[a],ids[b];lib.register_chord(max(stage[x],stage[y]),x,y,typ);bars+=1
        if not set(f)<=ids.keys():continue
        poly=np.array([ids[v] for v in f],np.int32);groups=[[] for _ in range(4)];sf=max(stage[i] for i in poly)
        for a,b in sorted(edges):
            if a not in f and b not in f:groups[max(sf,stage[ids[a]],stage[ids[b]])].append((ids[a],ids[b]))
        for i,g in enumerate(groups):
            if g:
                data=np.array(g,np.int32);lib.register_cross(i,poly.ctypes.data,len(f),data.ctypes.data,len(g));count+=len(g)
    return dict(registered_chords=bars,registered_crossings=count)
def describe(model):
    m=model
    return dict(rule='Two alternating contacts on one regular pentagon feed a square and a common four-neighbor.',
                base=[m[k] for k in ('o','j','u','v','k')], fold_axes=[[m['j'],m['u']],[m['k'],m['v']]],
                moving_tips=[m['lx'],m['rx']], shared_pivot=m['h'],
                first=dict(kind='right angle',origin=m['h'],tips=[m['l'],m['r']],equation='(L-H) dot (R-H) = 0'),
                second=dict(kind='four unit neighbors',target=m['end'],anchors=[m['rr'],m['rb'],m['cap'],m['ra']],
                            equation='(1-g) S^2 - 2(1+2g) T^2 = 0'),
                square=[m[k] for k in ('h','l','s','r')],signed_vertices=[m[k] for k in ('h','l','r','ll','rr','cap')])

def circle_screens(rows,d,lib):
    # Group the remaining angle cells; uncertain and unvisited arc pieces keep all their words.
    buckets={}
    for i,row in enumerate(rows):
        shift=max(0,d-6)
        key=(*map(int,row[:2]),int(row[2])>>shift,int(row[3])>>shift)
        buckets.setdefault(key,[]).append(i)
    receipts=[];survive=rows.copy();width=2.**(1-d)
    for key,indices in buckets.items():
        data=rows[indices];lo=data[:,2:4].min(axis=0);hi=data[:,2:4].max(axis=0)+1
        box=[-1+int(lo[0])*width,-1+int(hi[0])*width,-1+int(lo[1])*width,-1+int(hi[1])*width]
        offered=int(np.bitwise_or.reduce(data[:,4]));pieces=[];remaining=0;nodes=0
        for az in (0,1):
            todo=[(0,0,offered)];leaves=[]
            while todo:
                level,i,w=todo.pop()
                if nodes>=512:
                    leaves.extend([[level,i,w],*todo]);break
                k=int(lib.square_circle(*box,*key[:2],level,i,az,w));nodes+=1
                if k&~w:raise ArithmeticError('Circle introduced a sign')
                if k and level<11:todo.extend([(level+1,2*i,k),(level+1,2*i+1,k)])
                else:leaves.append([level,i,k])
            coverage=sorted((Fraction(i,1<<lev),Fraction(i+1,1<<lev)) for lev,i,w in leaves)
            if coverage[0][0]!=0 or coverage[-1][1]!=1 or any(b!=c for (_,b),(c,_) in zip(coverage,coverage[1:])):
                raise ArithmeticError('Incomplete azimuth partition')
            for _,_,w in leaves:remaining|=w
            pieces.append(leaves)
        applied=data[:,4]&np.uint64(remaining)
        if (applied!=data[:,4]).any():
            survive[indices,4]=applied
            receipts.append(dict(key=key,box=box,source_mask=offered,source_cells=len(indices),offered_words=words(data),remaining_mask=remaining,
                                 cuts=words(data)-sum(int(x).bit_count() for x in applied),azimuth=pieces))
    return survive[survive[:,4]!=0],receipts

def commit(out, cfg, history, rows, elapsed):
    depth=history[-1]['depth']
    asset=out/f'd{depth}.npz'
    tmp=out/'.partial.npz'
    np.savez_compressed(tmp,rows=rows)
    tmp.replace(asset)
    domain=4*4**depth
    status=dict(config=cfg,depth=depth,seconds=elapsed,history=history,file=asset.name,
                sha256=digest(asset.read_bytes()),complete_absence=not len(rows),
                scope='All complete contact tori and all 64 signed sheets in this necessary properly embedded whole-body fragment.',
                open_area=len(rows)/domain,open_signed_area=words(rows)/(64*domain))
    tmp=out/'run.tmp'
    tmp.write_text(json.dumps(status,indent=1))
    tmp.replace(out/'run.json')
    return status


def resume(out,cfg):
    state=json.loads((out/'run.json').read_bytes())
    if state['config']!=cfg:
        raise ValueError('Frontier belongs to a different input, model or code')
    depth=state['depth']
    history=state['history']
    if not isinstance(depth,int) or not 0<=depth<=28 or len(history)!=depth+1 or state['file']!=f'd{depth}.npz':
        raise ValueError('Invalid square checkpoint depth')
    previous=256
    for level,entry in enumerate(history):
        offered=previous*4 if level else 256
        if entry['depth']!=level or entry['offered']!=offered or not 0<=entry['remaining_words']<=entry['ordinary']<=offered:
            raise ValueError('Invalid signed counts in square history')
        evidence=entry['circle_receipt']
        if evidence:
            path=out/f'azimuth-{level}.json'
            if evidence['file']!=path.name or digest(path.read_bytes())!=evidence['sha256']:
                raise ValueError('Incorrect circle receipt')
        elif entry['ordinary']!=entry['remaining_words']:
            raise ValueError('Missing circle receipt')
        previous=entry['remaining_words']
    root=history[0]
    if root['remaining_cells']!=4 or root['remaining_words']!=256:
        raise ValueError('Incomplete initial square cover')
    path=out/state['file']
    if digest(path.read_bytes())!=state['sha256']:
        raise ValueError('Wrong square frontier hash')
    with np.load(path,allow_pickle=False) as bank:
        rows=bank['rows']
    if rows.dtype!=np.uint64 or rows.ndim!=2 or rows.shape[1]!=5:
        raise ValueError('Invalid square frontier layout')
    if np.any(rows[:,:2]>1) or np.any(rows[:,2:4]>=1<<depth) or np.any(rows[:,4]==0):
        raise ValueError('Invalid square frontier chart, index or mask')
    if len(rows)!=history[-1]['remaining_cells'] or words(rows)!=previous or state['complete_absence']!=(len(rows)==0):
        raise ValueError('Square frontier count or completion flag disagrees with its rows')
    return state,rows


def run(input,out,depth,workers=4,seconds=90,limit=500000,automatic_circle=False):
    if not 0<=depth<=28 or workers<1 or seconds<0 or limit<1:
        raise ValueError('Invalid square search limits')
    before=monotonic()
    raw=input.read_bytes()
    faces=json.loads(raw)['faces']
    models=list(recognize(faces))
    if not models:
        raise ValueError('No complete paired contacts, square, and terminal unit bars')
    out.mkdir(parents=True,exist_ok=True)
    import fcntl
    with (out/'.square.lock').open('a') as lock:
        try:
            fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        except BlockingIOError:
            raise ValueError('Another writer owns this square search')
        return search_locked(raw,faces,models[0],out,depth,workers,seconds,limit,automatic_circle,before)


def search_locked(raw,faces,model,out,depth,workers,seconds,limit,automatic_circle,begin):
    fn,key,lib=kernel(out)
    info=prepare(lib,faces,model)
    lib.square_circle.argtypes=[ctypes.c_double]*4+[ctypes.c_int]*5+[ctypes.c_uint64]
    lib.square_circle.restype=ctypes.c_uint64
    cfg=dict(face_sha256=digest(raw),model=model,native=key,automatic_circle=automatic_circle,
             router_sha256=digest(HERE.joinpath('search.py').read_bytes()+HERE.joinpath('model.py').read_bytes()),**info)
    if (out/'run.json').exists():
        state,rows=resume(out,cfg)
        old=state['seconds']
    else:
        rows=np.array([[a,b,0,0,(1<<64)-1] for a,b in product(range(2),repeat=2)],np.uint64)
        initial=dict(depth=0,remaining_words=256,remaining_cells=4,offered=256,ordinary=256,
                     circle_receipt=None,seconds=0.)
        state=commit(out,cfg,[initial],rows,monotonic()-begin)
        old=0.
    history=state['history']
    d=state['depth']
    off=np.asarray(list(product(range(2),repeat=2)),np.uint64)
    with ThreadPoolExecutor(max_workers=workers) as pool:
        while len(rows) and d<depth and (not seconds or monotonic()-begin<seconds) and len(rows)<limit:
            start=monotonic()
            d+=1
            parent=words(rows)
            rows=np.repeat(rows,4,axis=0)
            rows[:,2:4]=2*rows[:,2:4]+np.tile(off,(len(rows)//4,1))
            mask=rows[:,4].copy()
            def work(chunk):
                fn(chunk.ctypes.data,len(chunk),d)
            list(pool.map(work,[rows[i:i+128] for i in range(0,len(rows),128)]))
            if (rows[:,4]&~mask).any() or int(PC[np.ascontiguousarray(mask).view(np.uint8)].sum())!=4*parent:
                raise ArithmeticError('Invalid four-way partition')
            rows=rows[rows[:,4]!=0]
            ordinary=words(rows)
            proof=[]
            if automatic_circle and 0<len(rows)<=4096 and d>=9:
                rows,proof=circle_screens(rows,d,lib)
            kept=words(rows)
            if kept+sum(r['cuts'] for r in proof)!=ordinary:
                raise ArithmeticError('Circle mask accounting differs')
            evidence=None
            if proof:
                path=out/f'azimuth-{d}.json'
                tmp=path.with_suffix('.writing')
                tmp.write_text(json.dumps(proof))
                tmp.replace(path)
                evidence=dict(file=path.name,sha256=digest(path.read_bytes()))
            entry=dict(depth=d,remaining_words=kept,remaining_cells=len(rows),
                       offered=4*parent,ordinary=ordinary,circle_receipt=evidence,seconds=monotonic()-start)
            history.append(entry)
            state=commit(out,cfg,history,rows,old+monotonic()-begin)
            print(entry,flush=True)
    return state

def solve(input_path:Path,out:Path,workers:int):
    status=run(input_path,out,28,workers,180.,750000,automatic_circle=True)
    complete=status['complete_absence']
    return dict(status='empty' if complete else 'open',global_search_complete=complete,realizations=[],
                pending_words=status['history'][-1]['remaining_words'],accepted_count=0 if complete else None,
                reason='Both complete contact circles and every signed branch were excluded.' if complete else 'Remaining signed regions are preserved.',
                evidence=['square/run.json'])
if __name__=='__main__':
    import argparse
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('input',type=Path);p.add_argument('out',type=Path);p.add_argument('--depth',type=int,default=10);p.add_argument('--seconds',type=int,default=90);p.add_argument('--workers',type=int,default=4);p.add_argument('--circle',action='store_true')
    a=p.parse_args();run(a.input,a.out,a.depth,a.workers,a.seconds,automatic_circle=a.circle)
