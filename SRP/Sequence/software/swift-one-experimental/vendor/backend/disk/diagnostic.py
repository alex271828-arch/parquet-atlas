from pathlib import Path
import hashlib,json,numpy as np,ctypes,subprocess,sys
from compile import *
import importlib.util
spec=importlib.util.spec_from_file_location('disktransfer',HERE/'link.py');ll=importlib.util.module_from_spec(spec);spec.loader.exec_module(ll)
def main():
 p=json.load(open('run-first/plan.json'));c=(HERE/'kernel.cpp').read_text()
 c=c.replace('if(r.state<0)return 0;if(!r.state)return mask;', '''if(DBG)printf("pivot %d=%d stage %d state %d det [%g,%g] rad[%g,%g] m=%llu\\n",a.h,a.t,i,r.state,dp(u,v).range.l,dp(u,v).range.h,r.h2.range.l,r.h2.range.h,(long long unsigned)mask);
    if(r.state<0)return 0;if(!r.state)return mask;''')
 c='#include <cstdio>\nstatic bool DBG=true;\n'+c
 out=HERE/'joined';key=hashlib.sha256(c.encode()).hexdigest();dll=out/('diag-'+key[:12]+'.dylib')
 if not dll.exists():subprocess.run(['c++','-O2','-std=c++17','-shared','-fPIC','-fno-fast-math','-ffp-contract=off','-I'+str(V1/'software/c50-closure-search/contact'),'-I'+str(HERE),'-x','c++','-','-o',str(dll)],input=c.encode(),check=True)
 l=ctypes.CDLL(str(dll));i,pointer,d=ctypes.c_int,ctypes.c_void_p,ctypes.c_double
 defs=dict(start_program=[i,i],add_move=[i,pointer,pointer],row=[i]*5+[d]*4,bar=[i]*3+[d]*2,extra=[i]*5,circle=[i]*4+[pointer],panel=[i,pointer,i,pointer,i],screen=[i,i,i,i,pointer])
 for name,args in defs.items():fn=getattr(l,name);fn.argtypes=args;fn.restype=i if name=='start_program' else None
 ids,count=register(l,p);row=np.load('joined/physical.npz')['rows'][:1].copy();l.screen(ids,1,21,200,row.ctypes.data)
main()
