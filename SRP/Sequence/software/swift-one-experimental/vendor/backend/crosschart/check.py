"""Filter a complete fresh shared-panel frontier with further face-derived closing equations."""
from pathlib import Path
from hashlib import sha256
import argparse,concurrent.futures,ctypes,json,sys,subprocess,time
import numpy as np
HERE=Path(__file__).resolve().parent;ROOT=HERE.parent
sys.path.insert(0,str(ROOT/'square'))
import search as square
from tail import square_tail
def digest(b):return sha256(b).hexdigest()
def prepare(faces,m,out):
    source,plan,reached=square_tail(faces,m);header=out/'tail.hpp';header.write_text(source)
    src=ROOT/'square/square.cpp'
    from contact_engine import dependencies
    # square.cpp includes arms.cpp by -I. The generic release tracks all contact transitive sources.
    sys.path.insert(0,str(ROOT/'software/c50-closure-search/contact'))
    from importlib.util import spec_from_file_location,module_from_spec
    mod=spec_from_file_location('_contact_search',ROOT/'software/c50-closure-search/contact/search.py')
    c=module_from_spec(mod);mod.loader.exec_module(c)
    key=digest(header.read_bytes()+src.read_bytes()+(src.parent/'proper.hpp').read_bytes()+b''.join(p.read_bytes() for p in c.FILES))
    dll=out/f'tail-{key[:14]}.dylib'
    if not dll.exists():subprocess.run(['c++','-std=c++17','-shared','-fPIC','-O3','-ffp-contract=off','-fno-fast-math','-I'+str(c.HERE),'-I'+str(out),'-DSRP_SQUARE_EXTENSION_HEADER="tail.hpp"',str(src),'-o',str(dll)],check=True)
    return ctypes.CDLL(str(dll)),key,plan,reached
def filter_file(faces_path,parent,out,threads,sample):
    begin=time.monotonic();raw=faces_path.read_bytes();faces=json.loads(raw)['faces']
    doc=json.loads(parent.read_bytes());m=next(square.recognize(faces))
    if doc['config']['model']!=m or doc['config']['face_sha256']!=digest(raw):raise ValueError('Wrong contact frontier')
    p=parent.parent/doc['file']
    if digest(p.read_bytes())!=doc['sha256']:raise ValueError('Wrong frontier hash')
    rows=np.load(p)['rows'].astype(np.uint64)
    if sample and sample<len(rows):rows=rows[np.random.default_rng(51).choice(len(rows),sample,replace=False)]
    out.mkdir(parents=True,exist_ok=True);lib,key,plan,reached=prepare(faces,m,out);square.prepare(lib,faces,m)
    native=lib.square_run;native.argtypes=[ctypes.c_void_p,ctypes.c_int,ctypes.c_int]
    start=time.monotonic();old=rows[:,4].copy()
    with concurrent.futures.ThreadPoolExecutor(threads) as pool:
        jobs=[pool.submit(native,b.ctypes.data,len(b),doc['depth']) for b in [rows[i:i+128] for i in range(0,len(rows),128)]]
        for job in jobs:job.result()
    if (rows[:,4]&~old).any():raise ArithmeticError('Incompatible words')
    rows=rows[rows[:,4]!=0];np.savez_compressed(out/'live.npz',rows=rows)
    result=dict(input_sha256=digest(raw),source_sha256=digest(parent.read_bytes()),source_artifact_sha256=doc['sha256'],model=m,generated_plan=plan,reachable=reached,
                native_sha256=key,depth=doc['depth'],sample=sample,initial=len(old),initial_words=sum(int(i).bit_count() for i in old),
                remaining=len(rows),remaining_words=square.words(rows),exhausted=not sample and not len(rows),filter_seconds=time.monotonic()-start,total_seconds=time.monotonic()-begin,
                frontier='live.npz',sha256=digest((out/'live.npz').read_bytes()))
    (out/'result.json').write_text(json.dumps(result,indent=2));print(json.dumps({k:v for k,v in result.items() if k not in ['model','generated_plan','reachable']}),flush=True)
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('faces',type=Path);p.add_argument('parent',type=Path);p.add_argument('out',type=Path);p.add_argument('--threads',type=int,default=3);p.add_argument('--sample',type=int,default=0)
    a=p.parse_args();sys.path.insert(0,str(ROOT));filter_file(a.faces.resolve(),a.parent.resolve(),a.out.resolve(),a.threads,a.sample)
