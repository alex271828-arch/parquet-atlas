"""Cover every angle of an edge circle and test its registered four-bar fan."""
import argparse
import ctypes
from fractions import Fraction
import json
from pathlib import Path
import subprocess
import sys
from time import monotonic
import numpy as np

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent.parent/'contact'))
from search import FILES,digest,recognize
sys.path.insert(0,str(HERE.parent.parent/'contact_cross'))
from fan import recognized

def native():
    source=HERE/'finish.cpp'
    key=digest(b''.join(f.read_bytes() for f in [source,*FILES]))
    lib=HERE/('finish-'+key[:15]+'.dylib')
    if not lib.exists():
        subprocess.run(['clang++','-std=c++17','-O3','-shared','-fPIC','-fno-fast-math','-ffp-contract=off',str(source),'-o',str(lib)],check=True)
    fn=ctypes.CDLL(str(lib)).finish_circle
    fn.argtypes=[ctypes.c_double]*4+[ctypes.c_int]*5+[ctypes.c_uint]
    fn.restype=ctypes.c_uint
    return fn,key

def run(a):
    screen=a.frontier.read_bytes();manifest=json.loads(screen);raw=a.faces.read_bytes()
    faces=json.loads(raw)['faces'];model=manifest['model']
    if model not in recognize(faces) or not recognized(model,faces) or manifest['keys']['input']!=digest(raw):
        raise ValueError('The contact, its two arms and the four-neighbor fan must be recognized in the face list.')
    coords=a.frontier.parent/manifest['frontier']
    if digest(coords.read_bytes())!=manifest['frontier_sha256']:raise ValueError('Incorrect signed frontier')
    rows=np.ascontiguousarray(np.load(coords)['rows'],np.uint32)
    bound=manifest['history'][-1]
    if len(rows)!=bound['rectangles'] or sum(int(r).bit_count() for r in rows[:,4])!=bound['words']:
        raise ValueError('Incorrect signed coverage')
    fn,key=native();start=monotonic();pieces=[];d0=manifest['depth']
    if not 0<=d0<=30 or bound['depth']!=d0:raise ValueError('Unexpected grid depth')
    # Group the original rectangles by angle charts and first-angle sign.
    # Each group is replaced by its enclosing rectangle and union of words.
    for ct,cv in sorted(set(map(tuple,rows[:,:2]))):
        for low in [True,False]:
            group=rows[(rows[:,0]==ct)&(rows[:,1]==cv)&((rows[:,2]<2**(d0-1))==low)]
            if not len(group):continue
            lo=group[:,2:4].min(0);hi=group[:,2:4].max(0)+1;N=1<<d0
            rect=[-1+2*k/N for k in map(int,[lo[0],hi[0],lo[1],hi[1]])]
            mask=int(np.bitwise_or.reduce(group[:,4]))
            for c in [0,1]:
                stack=[(0,0,mask)];closed=[];remaining=[];count=0
                while stack:
                    d,i,words=stack.pop();k=fn(*rect,ct,cv,d,i,c,words);count+=1
                    if k&~words:raise ArithmeticError('Additional word produced')
                    if not k:closed.append([d,i])
                    elif d>=a.depth or monotonic()-start>=a.seconds:remaining.append([d,i,k])
                    else:stack.extend([(d+1,2*i,k),(d+1,2*i+1,k)])
                if sum((Fraction(1,1<<v[0]) for v in closed+remaining),Fraction(0))!=1:
                    raise ArithmeticError('Incorrect ring-circle coverage')
                pieces.append(dict(contact_chart=[int(ct),int(cv)],source_rectangle=rect,source_count=len(group),offered=mask,
                                   circle_chart=c,terminal=closed,open=remaining,nodes=count))
    if sum(r['source_count'] for r in pieces)!=2*len(rows):raise ArithmeticError('Source group missing')
    out=dict(scope='All surviving original angular rectangles and signs and every point on the missing-hub circle. Whole-body necessary bars.',face_sha256=digest(raw),
             source_sha256=digest(screen),source_frontier_sha256=manifest['frontier_sha256'],source_depth=d0,native_sha256=key,
             driver_sha256=digest(Path(__file__).read_bytes()),mode='minimal-gram',coverage=pieces,any_open=any(r['open'] for r in pieces),seconds=monotonic()-start)
    payload=json.dumps(out,indent=2)
    with a.out.open('x') as f:f.write(payload)
    print('open',out['any_open'],'nodes',sum(r['nodes'] for r in pieces),'seconds',round(out['seconds'],3))

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for x in ['faces','frontier','out']:p.add_argument(x,type=Path)
    p.add_argument('--depth',type=int,default=14);p.add_argument('--seconds',type=float,default=30)
    a=p.parse_args()
    if not 0<=a.depth<=30 or a.seconds<0:p.error('Unsupported limits')
    run(a)
