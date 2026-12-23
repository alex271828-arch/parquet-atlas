"""Multistart on the two-contact curve model. Candidate roots need interval validation."""
import ctypes
import subprocess
from tempfile import TemporaryDirectory
from pathlib import Path
from time import monotonic
import numpy as np
from scipy.optimize import root
import json
import two_contacts as tc
from two_contacts import model

class Gate:
    lines=[]
    def __init__(self,code):
        self.name='g'+str(len(self.lines))
        self.lines.append(f'  T {self.name} = {code};')
    @staticmethod
    def ref(x):return x.name if isinstance(x,Gate) else f'T({float(x):.17g})'
    def __add__(self,b):return Gate(self.name+'+'+self.ref(b))
    __radd__=__add__
    def __sub__(self,b):return Gate(self.name+'-'+self.ref(b))
    def __rsub__(self,b):return Gate(self.ref(b)+'-'+self.name)
    def __neg__(self):return Gate('-'+self.name)
    def __mul__(self,b):return Gate(self.name+'*'+self.ref(b))
    __rmul__=__mul__
    def __truediv__(self,b):return Gate(self.name+'/'+self.ref(b))
    def __rtruediv__(self,b):return Gate(self.ref(b)+'/'+self.name)

def native(directory,formula=model,dim=8):
    Gate.lines=[]
    vals=formula([Gate('x['+str(i)+']') for i in range(dim)])
    result='\n'.join(Gate.lines+[f'  r[{i}] = {q.name};' for i,q in enumerate(vals)])
    code='#include <complex>\n'+'template<typename T> void eval(const T*x,T*r){\n'+result+'\n}\n'
    code+='''
extern "C" void residual(const double*x,double*r){eval(x,r);}
extern "C" void jac(const double*x,double*J){
 std::complex<double> q[DIM],r[DIM];
 for(int j=0;j<DIM;++j){
  for(int k=0;k<DIM;++k)q[k]={x[k],k==j?1.e-20:0.};
  eval(q,r);
  for(int i=0;i<DIM;++i)J[DIM*i+j]=r[i].imag()/1.e-20;
 }
}
'''
    p=directory/'circuit.cpp';p.write_text(code.replace('DIM',str(dim)))
    lib=directory/'formula.so'
    subprocess.run(['clang++','-std=c++17','-O2','-shared','-fPIC',str(p),'-o',str(lib)],check=True)
    cdll=ctypes.CDLL(str(lib))
    def bind(name,shape):
        fn=getattr(cdll,name);fn.argtypes=[np.ctypeslib.ndpointer(dtype=np.float64),np.ctypeslib.ndpointer(dtype=np.float64)]
        fn.restype=None
        def evaluate(x):
            r=np.empty(shape);fn(np.ascontiguousarray(x),r);return r
        return evaluate
    return bind('residual',(dim,)),bind('jac',(dim,dim))

def search(n,formula=model,stem='numerical',out=None):
    h=Path(out) if out is not None else Path(__file__).resolve().parent
    rng=np.random.default_rng(71832);known=[]; attempts=0;start=monotonic()
    with TemporaryDirectory() as td:
        f,J=native(Path(td),formula)
        for i in range(n):
            if i%3==0:
                center=[-1.9873794263845244,-.20630524801054823,2.3603743357045937,1.4251588087449305,.4314810379523723,.8032765685741025,.5,.5]
                x=center+rng.normal(0,.3,8)
            else:x=np.r_[rng.normal(0,2,6),np.exp(rng.uniform(-2,.5,2))]
            q=root(f,x,jac=J,method='hybr',options=dict(xtol=1e-11,maxfev=350))
            if not q.success or max(abs(q.fun))>1e-8:continue
            if not np.all(q.x[-2:]>1.e-4) or np.max(np.abs(q.x))>80:continue
            if abs(np.linalg.det(J(q.x)))<1e-7:continue
            attempts+=1
            if any(max(abs(q.x-x))<1e-5 for x in known):continue
            known.append(q.x)
            (h/(stem+'.json')).write_text(json.dumps(dict(starts=i+1,roots=[x.tolist() for x in known]),indent=2)+'\n')
            print('new',i+1,q.x[-2:],np.linalg.det(J(q.x)),flush=True)
    return dict(starts=n,converged_candidate_returns=attempts,seconds=monotonic()-start,roots=[x.tolist() for x in known])
if __name__=='__main__':
    tc.use_default()
    import argparse
    p=argparse.ArgumentParser();p.add_argument('--starts',type=int,default=350)
    res=search(p.parse_args().starts);(Path(__file__).resolve().parent/'numerical.json').write_text(json.dumps(res,indent=2)+'\n')
    print(res['seconds'],'s;',len(res['roots']),'distinct tuples')
