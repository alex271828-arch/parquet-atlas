"""Retain the relative sign of two hinges attached directly to one oriented base face."""
import ctypes
import importlib.util
import json
from pathlib import Path
import numpy as np

HERE=Path(__file__).resolve().parent

def compatible(plan,model):
    schedule=plan['schedule'];labels=plan['disk_to_input_labels'];disk=plan['disk_faces'];roles=model['roles']
    def panel(i):return {labels[j] for j in disk[i]}
    base=schedule['face'];moves=schedule['witness']['steps'][:2]
    if (panel(base)!={roles['hub'],roles['a'],roles['e']} or len(moves)!=2 or
        any(m['op']!='fold' or m['from_face']!=base for m in moves)):
        return False
    return ([{labels[i] for i in m['edge']} for m in moves]==[{roles['hub'],roles['e']},{roles['a'],roles['e']}]
            and [panel(m['to_face']) for m in moves]==[{roles['hub'],roles['e'],roles['p']},set(model['pinned_pentagon'])]
            and roles['b'] not in {roles['a'],roles['e']})

def relative_prefix(directory,n,union):
    doc=json.loads((directory/'cover/run.json').read_bytes())
    diff=np.zeros((2,4,n+1,n+1),np.int32)
    for part in doc['parts']:
        if not part['pending']:continue
        c=part['source_chart'];x,y=part['source_quadrant'];f=directory/'cover'/f'c{c}-q{x}{y}'/part['frontier']
        rows=np.loadtxt(f,usecols=(1,2,3),dtype=np.int64,ndmin=2)
        den=1<<rows[:,0]
        if x!=1 or not np.all(rows[:,1]>=den//2) or not np.all((rows[:,2]<den//2)==(y==0)):
            raise ValueError('Frontier lies outside its declared signed hinge quadrant')
        def bounds(j):
            a=2*j-den;b=a+2;lo=np.where((a<0)&(b>0),0,np.minimum(abs(a),abs(b)));hi=np.maximum(abs(a),abs(b))
            return np.maximum(0,(n*lo-1)//den),np.minimum(n-1,n*hi//den)
        xl,xh=bounds(rows[:,1]);yl,yh=bounds(rows[:,2])
        for i,j,s in [(xl,yl,1),(xh+1,yl,-1),(xl,yh+1,-1),(xh+1,yh+1,1)]:
            np.add.at(diff[y,c],(i,j),s)
    masks=diff[:,:,:n,:n].cumsum(2).cumsum(3)>0
    if not np.array_equal(np.any(masks,axis=0),np.diff(np.diff(union,axis=1),axis=2)>0):
        raise ValueError('Relative signs do not cover the original foreign grid')
    prefix=np.zeros_like(diff);prefix[:,:,1:,1:]=masks.cumsum(2).cumsum(3)
    return prefix

def build(out,grid_directory,faces,model,compiler):
    if grid_directory is None:return None,None
    directory=Path(grid_directory);path=HERE/'software/c50-pyramid-global/join/index.py'
    spec=importlib.util.spec_from_file_location('signed_hinge_index',path)
    index=importlib.util.module_from_spec(spec);spec.loader.exec_module(index)
    union,meta,plan=index.load_index(directory,1024)
    if faces!=plan['whole_body_faces']:raise ValueError('Different auxiliary face list')
    if not compatible(plan,model):return None,None
    prefix=relative_prefix(directory,1024,union)
    lib,key=compiler(out,Path(__file__).with_suffix('.cpp'))
    ptr=ctypes.c_void_p
    lib.install_signed_grid.argtypes=[ctypes.c_int,ptr,ptr];lib.install_signed_grid.restype=None
    lib.install_signed_grid(1024,union.ctypes.data,prefix.ctypes.data)
    check=lib.signed_grid_rows;check.argtypes=[ctypes.c_int,ctypes.c_int,ptr];check.restype=None
    return check,key
