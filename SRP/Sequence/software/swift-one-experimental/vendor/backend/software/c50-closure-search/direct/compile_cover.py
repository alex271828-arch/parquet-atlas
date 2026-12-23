"""Generate and test the face-derived paired terminal arms using outward intervals."""
import argparse,ctypes,hashlib,json,math,subprocess,sys
from pathlib import Path
from time import monotonic
from itertools import combinations
from flint import arb,ctx
import numpy as np
from pair import compile_model,sub,shape
HERE=Path(__file__).resolve().parent

def lit(x):
    if isinstance(x,(float,int)) and x==int(x):return 'I('+str(int(x))+')'
    x=arb(x);l=float(x.lower());r=float(x.upper());return f'I({math.nextafter(l,-math.inf).hex()},{math.nextafter(r,math.inf).hex()})'

def source(m):
    fs=m.fs;ph=(1+arb(5).sqrt())/2;shapes={n:shape(n,True) for n in set(map(len,fs))}
    def num(a,b):return lit(ph*ph if m.dists.get(tuple(sorted((a,b))))==2 else 1 if tuple(sorted((a,b))) in m.dists else -1)
    def fill(f,abc,known):
        aa,bb,cc=abc;a,b,c=[shapes[len(f)][f.index(i)] for i in abc]
        u=sub(b,a);v=sub(c,a);den=u[0]*v[1]-u[1]*v[0];out=[]
        for j,p in zip(f,shapes[len(f)]):
            if j in known:continue
            w=sub(p,a);l=(w[0]*v[1]-w[1]*v[0])/den;r=(u[0]*w[1]-u[1]*w[0])/den
            out.append(f'X[{j}]=plus(X[{aa}],plus(scale({lit(l)},minus(X[{bb}],X[{aa}])),scale({lit(r)},minus(X[{cc}],X[{aa}]))));');known.add(j)
        return out
    def sp(v,K):
        a,b,c=K;return 'spheres('+','.join([f'X[{z}]' for z in K]+[num(v,z) for z in K]+[num(a,b),num(a,c),num(b,c)])+')'
    signvars=sorted({p[1] for ops in (m.common,*m.tails) for p in ops if p[0]=='sphere'})
    def code(ops,known):
        out=[]
        for op in ops:
            if op[0]=='base':
                f=fs[op[1]];known.update(f)
                for v,(x,y) in zip(f,shapes[len(f)]):out.append(f'X[{v}]={{{lit(x)},{lit(y)},0}};')
            elif op[0]=='fold':
                edge,i,j=op[1:];a,b=edge;K=m.h.index(edge);f,g=fs[i],fs[j]
                neighbor=next(v for v in (f[f.index(a)-1],f[(f.index(a)+1)%len(f)]) if v!=b)
                target=next(v for v in (g[g.index(a)-1],g[(g.index(a)+1)%len(g)]) if v!=b)
                c,s=shapes[len(f)][-1];e,h=shapes[len(g)][-1]
                out.append(f'{{V axis=minus(X[{b}],X[{a}]);V old=scale(I(1)/{lit(s)},minus(minus(X[{neighbor}],X[{a}]),scale({lit(c)},axis)));')
                out.append(f'V normal=plus(scale(-cs[{K}].c,old),scale(cs[{K}].s,cross(axis,old)));X[{target}]=plus(X[{a}],plus(scale({lit(e)},axis),scale({lit(h)},normal)));}}')
                known.add(target);out+=fill(g,[a,b,target],known)
            elif op[0]=='sphere':
                v,anchors=op[1:];out.append(f'X[{v}]=point({sp(v,anchors)},word&(1<<{signvars.index(v)})?-1:1);');known.add(v)
            elif op[0]=='panel':out+=fill(fs[op[1]],op[2][:3],known)
            elif op[0]=='contact':
                v=op[1];faces=[f for f in fs if v in f];links={};angles={}
                for f in faces:
                    j=f.index(v);a,b=f[j-1],f[(j+1)%len(f)];links[a]=b;angles[(a,b)]=shapes[len(f)][-1][0]
                todo=list(set(links)-known)
                if todo:
                    p,=todo;b=links[p];c=links[b];a=links[c];k=angles[(b,c)]+angles[(c,a)]
                    out.append(f'{{V axis=plus(minus(X[{a}],X[{v}]),minus(X[{b}],X[{v}]));I den=cut(norm(axis),I({lit(k*k)}.l,4));if(empty(den))throw -1;X[{p}]=plus(X[{v}],minus(scale({lit(2*k)}/den,axis),minus(X[{c}],X[{v}])));}}');known.add(p)
                for f in faces:out+=fill(f,[k for k in f if k in known][:3],known)
        return out
    K=set();shared=code(m.common,K);L=code(m.tails[0],K.copy());R=code(m.tails[1],K.copy())
    u,v,*A=m.r;w,*K1=m.s
    # If one branch has a singular construction, test the other branch independently.
    # A singular shared construction makes both unresolved.
    body=['#include "ops.hpp"','static int test(const CS*cs,int word,int method){',f'V X[{max(max(f) for f in fs)+1}];','try{',*shared,'}catch(int e){return e==-1?4:0;}',
          'try{',*L,f'int k=edge_test({sp(u,A[:3])},{sp(v,A[3:])},{num(u,v)},method);if(k)return k;','}catch(int e){if(e==-1)return 4;}',
          'try{',*R,'return hub_test('+','.join([f'X[{k}]' for k in K1]+[num(w,k) for k in K1])+');','}catch(int e){return e==-1?4:0;}}',
          'extern "C" void test_rows(int n,int d,int method,int32_t*x,int64_t*masks,uint64_t*counts){',
          'for(int j=0;j<n;j++){int* p=x+4*j;CS cs[]={compact(tc(p[2],d),p[0]),compact(tc(p[3],d),p[1])};',
          f'for(int w=0;w<{2**len(signvars)};w++)if(masks[j]&(int64_t(1)<<w)){{int k=test(cs,w,method);++counts[k];if(k)masks[j]^=int64_t(1)<<w;}}','}}']
    return '\n'.join(body),signvars

def main(a):
    raw=a.input.read_bytes();fs=json.loads(raw)['faces'];m=compile_model(fs);dir=a.out.parent;dir.mkdir(exist_ok=True)
    with ctx.workprec(165):src,signs=source(m)
    h=hashlib.sha256((src+(HERE/'ops.hpp').read_text()+(HERE/'../../c50-pyramid-global/cover/native.cpp').read_text()).encode()).hexdigest();build=HERE/'build';build.mkdir(exist_ok=True);code=build/(h+'.cpp');lib=build/(h+'.dylib')
    start=monotonic();code.write_text(src)
    if not lib.exists():subprocess.run(['clang++','-std=c++17','-O3','-ffp-contract=off','-fno-fast-math','-fPIC','-shared','-I',str(HERE),str(code),'-o',str(lib)],check=True)
    cc=ctypes.CDLL(str(lib));cc.test_rows.argtypes=[ctypes.c_int]*3+[ctypes.c_void_p]*3
    rows=np.array([[i,j,0,0] for i in (0,1) for j in (0,1)],np.int32);words=1<<len(signs);masks=np.full(4,(1<<words)-1,np.int64);stats=[];begin=monotonic()
    for d in range(a.depth+1):
        counts=np.zeros(5,np.uint64);cc.test_rows(len(rows),d,a.method,rows.ctypes.data,masks.ctypes.data,counts.ctypes.data)
        keep=masks!=0;rows=rows[keep];masks=masks[keep]
        active=sum(int(z).bit_count() for z in masks)
        stats.append(dict(d=d,area_signed=active/(4**(d+1)*words),area_projected=len(rows)/4**(d+1),open=active,rows=len(rows),counts=list(map(int,counts)),seconds=monotonic()-begin));print(stats[-1],flush=True)
        if not len(rows) or d==a.depth:break
        rows=np.repeat(rows,4,axis=0);rows[:,2:]=2*rows[:,2:]+np.tile([[0,0],[0,1],[1,0],[1,1]],(len(masks),1))
        masks=np.repeat(masks,4)
    np.savez_compressed(a.out.with_suffix('.npz'),rows=rows,masks=masks)
    a.out.write_text(json.dumps(dict(scope='All compact two-hinge charts and all shared and arm height choices; positive-area open words are not solutions.',face_sha256=hashlib.sha256(raw).hexdigest(),code_sha256=h,folds=m.h,sign_vertices=signs,stages=stats,method=a.method,cold_seconds=monotonic()-start,complete=not len(rows)),indent=2))
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('input',type=Path);p.add_argument('out',type=Path);p.add_argument('--depth',type=int,default=6);p.add_argument('--method',type=int,choices=[1,2,3],default=3);main(p.parse_args())
