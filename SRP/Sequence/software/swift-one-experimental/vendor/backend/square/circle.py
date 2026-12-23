"""Attempt whole angular neighborhoods with the true auxiliary circle for the common hub."""
from fractions import Fraction
from time import monotonic
from pathlib import Path
import ctypes,json,sys
import numpy as np
from search import prepare,kernel,recognize,digest,words

def sweep(raw,source,fp,out,max_depth=14,max_nodes=1800,group=6,all_groups=True):
    before=monotonic();doc=json.loads(source.read_bytes());fs=json.loads(raw)['faces'];models=list(recognize(fs));r=np.load(fp)['rows']
    if doc['config']['model'] not in models or doc['config']['face_sha256']!=digest(raw) or doc['sha256']!=digest(fp.read_bytes()):raise ValueError('Incompatible source')
    if len(r)!=doc['history'][-1]['remaining_cells'] or words(r)!=doc['history'][-1]['remaining_words']:raise ValueError('Incomplete source')
    native,key,lib=kernel(out.parent);prepare(lib,fs,doc['config']['model'])
    fn=lib.square_circle;fn.argtypes=[ctypes.c_double]*4+[ctypes.c_int]*5+[ctypes.c_uint64];fn.restype=ctypes.c_uint64
    d=doc['depth'];step=2.**(1-d);registered={};records=[];survive=[]
    for row in r:
        k=tuple(map(int,row[:2]))+(int(row[2])>>max(0,d-group),int(row[3])>>max(0,d-group))
        registered.setdefault(k,[]).append(row)
    for k,rs in registered.items():
        rows=np.asarray(rs);offered=int(np.bitwise_or.reduce(rows[:,4]));lo,hi=rows[:,2:4].min(axis=0),rows[:,2:4].max(axis=0)+1
        box=[-1+int(lo[0])*step,-1+int(hi[0])*step,-1+int(lo[1])*step,-1+int(hi[1])*step]
        cover=[];pending=[];nodes=0;remaining=0
        for az in range(2):
            todo=[(0,0,offered)];closed=[];left=[]
            while todo:
                dep,idx,mask=todo.pop()
                if nodes>=max_nodes:
                    left.extend(todo+[(dep,idx,mask)]);break
                ret=int(fn(*box,*k[:2],dep,idx,az,mask));nodes+=1
                if ret&~mask:raise ArithmeticError('Enlarged sign set')
                if not ret:closed.append([dep,idx])
                elif dep>=max_depth:left.append([dep,idx,ret])
                else:todo.extend([(dep+1,2*idx,ret),(dep+1,2*idx+1,ret)])
            assert sum(Fraction(1,1<<item[0]) for item in closed+left)==1
            cover.append(closed);pending.append(left)
            for x in left:remaining|=x[2]
        rest=rows.copy();rest[:,4]&=np.uint64(remaining);survive.extend(rest[rest[:,4]!=0])
        records.append(dict(group=k,box=box,nodes=nodes,offered=offered,pending_mask=remaining,source_cells=len(rows),source_words=words(rows),
                            closed=cover,open=pending))
        print(k,len(rows),nodes,hex(remaining),words(rest),flush=True)
    remaining=np.array(survive,np.uint64).reshape(-1,5);front=out.with_suffix('.npz');np.savez_compressed(front,rows=remaining)
    report=dict(face_sha256=digest(raw),source_sha256=digest(source.read_bytes()),source_frontier_sha256=digest(fp.read_bytes()),native_sha256=key,
                depth=d,records=records,cells_after=len(remaining),words_after=words(remaining),global_absence=not len(remaining),frontier_sha256=digest(front.read_bytes()),seconds=monotonic()-before)
    with out.open('x') as f:json.dump(report,f)
if __name__=='__main__':
    import argparse
    p=argparse.ArgumentParser(description=__doc__)
    for k in ['faces','source','out']:p.add_argument(k,type=Path)
    p.add_argument('--depth',type=int,default=15);p.add_argument('--nodes',type=int,default=2500);p.add_argument('--group',type=int,default=6)
    a=p.parse_args();s=json.loads(a.source.read_bytes());sweep(a.faces.read_bytes(),a.source,a.source.parent/s['file'],a.out,a.depth,a.nodes,a.group)
