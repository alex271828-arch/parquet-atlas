"""Execute a full-domain pilot and store the actual executable equations of each shared-panel chart."""
import ctypes,hashlib,json,os,subprocess,sys
from itertools import product
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
from time import monotonic
import numpy as np
from flint import ctx
from .panels import prepare
HERE=Path(__file__).resolve().parents[1]
ARM=HERE/'software/c50-closure-search/contact/arms.cpp'
def sha(data):return hashlib.sha256(data).hexdigest()
def build(faces,seeds,out):
    out.mkdir(exist_ok=True,parents=True)
    lines=[f'#include "{ARM.relative_to(HERE)}"','using namespace arm;']
    plans=[]
    with ctx.workprec(192):
        for i,s in enumerate(seeds):
            body,p=prepare(faces,s);plans.append(p)
            lines += [f'namespace chart{i} {{',body,'}',
                      f'extern "C" void filter{i}(unsigned *rows,int n,int d){{',
                      f'for(int j=0;j<n;j++,rows+=5)rows[4]=chart{i}::keep(tc(rows[2],d),tc(rows[3],d),rows[0],rows[1]);','}']
    prog=out/'charts.cpp';data=('\n'.join(lines)+'\n').encode()
    if not prog.is_file() or prog.read_bytes()!=data:prog.write_bytes(data)
    from contact_engine import dependencies
    key=sha(data+b''.join(p.read_bytes() for p in sorted(dependencies(ARM))))
    name=out/('shared-'+key[:16]+('.dylib' if sys.platform=='darwin' else '.so'))
    if not name.exists():
        tmp=name.with_suffix(f'.{os.getpid()}.tmp')
        subprocess.run(['c++','-O3','-std=c++17','-shared','-fPIC','-fno-fast-math','-ffp-contract=off','-I'+str(HERE),str(prog),'-o',str(tmp)],check=True)
        tmp.replace(name)
    lib=ctypes.CDLL(str(name))
    fns=[]
    for i in range(len(plans)):
        fn=getattr(lib,'filter'+str(i));fn.argtypes=[ctypes.c_void_p,ctypes.c_int,ctypes.c_int];fn.restype=None;fns.append(fn)
    return key,plans,fns

def run(fn,out,ident,target,workers,seconds=60,max_rows=120000):
    out.mkdir(exist_ok=True,parents=True);file=out/'run.json'
    if file.exists():
        prev=json.loads(file.read_bytes())
        if prev['identity']!=ident:raise ValueError('Input or equations changed')
        bank=out/prev['frontier']
        if sha(bank.read_bytes())!=prev['sha256']:raise ValueError('Invalid chart frontier')
        with np.load(bank) as z:rows=z['rows']
        level,history=prev['depth'],prev['history']
        if (rows.dtype!=np.uint32 or rows.ndim!=2 or rows.shape[1]!=5 or len(rows)!=prev['remaining']
            or np.any(rows[:,:2]>1) or np.any(rows[:,2:4]>=1<<level) or np.any(rows[:,4]!=1)
            or prev['complete']!=(len(rows)==0) or len(rows)!=history[-1]['remaining'] or history[-1]['depth']!=level):
            raise ValueError('Invalid saved chart partition')
        if not len(rows) or level>=target:return prev
    else:
        level=0;rows=np.array([[a,b,0,0,1] for a,b in product(range(2),repeat=2)],np.uint32)
        history=[dict(depth=0,offered=4,remaining=4,seconds=0.)];asset=out/'d0.npz';np.savez_compressed(asset,rows=rows)
        prev=dict(identity=ident,depth=0,remaining=4,history=history,frontier=asset.name,
                  sha256=sha(asset.read_bytes()),open_area=1.,complete=False)
        tmp=file.with_suffix('.tmp');tmp.write_text(json.dumps(prev,indent=2));tmp.replace(file)
    start=monotonic();offset=np.array(list(product(range(2),repeat=2)),np.uint32)
    with ThreadPoolExecutor(workers) as pool:
        while len(rows) and level<target and len(rows)<=max_rows and (not seconds or monotonic()-start<seconds):
            old=len(rows);level+=1;t=monotonic();rows=np.repeat(rows,4,axis=0)
            rows[:,2:4]=rows[:,2:4]*2+np.tile(offset,(old,1))
            def check(b):fn(b.ctypes.data,len(b),level)
            chunks=[rows[k:k+128] for k in range(0,len(rows),128)]
            for _ in pool.map(check,chunks):pass
            if np.any(rows[:,4]>1):raise ArithmeticError('Invalid mask')
            rows=rows[rows[:,4]!=0];history.append(dict(depth=level,offered=old*4,remaining=len(rows),
                                                         seconds=monotonic()-t))
            asset=out/f'd{level}.npz';np.savez_compressed(asset,rows=rows)
            prev=dict(identity=ident,depth=level,remaining=len(rows),history=history,frontier=asset.name,
                      sha256=sha(asset.read_bytes()),open_area=len(rows)/(4*4**level),complete=not len(rows))
            tmp=file.with_suffix('.tmp');tmp.write_text(json.dumps(prev,indent=2));tmp.replace(file)
    return prev
