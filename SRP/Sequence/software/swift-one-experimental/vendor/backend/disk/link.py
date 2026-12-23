"""Match full outer covers of two input-verified two-angle descriptions of one body."""
import hashlib, argparse,sys,time,ctypes,json,subprocess,os
from pathlib import Path
from itertools import product
import numpy as np
from flint import arb,ctx
from compile import register,api,geom,endpoints,V1,HERE,array,ptr
import importlib.util
spec=importlib.util.spec_from_file_location('disk_cover',HERE/'search.py');cover=importlib.util.module_from_spec(spec);spec.loader.exec_module(cover);screen,words,digest=cover.screen,cover.words,cover.digest
SQ=HERE.parent/'square'
sys.path.insert(0,str(SQ))
from model import recognize

def build(out):
    root=V1/'software';dir=root/'c50-closure-search/contact'
    src=[HERE/z for z in ['link.cpp','square_source.cpp','projection.hpp','kernel.cpp','third_fold.hpp']]+[SQ/'square.cpp',SQ/'proper.hpp',dir/'arms.cpp']+[root/'c50-pyramid-global'/f for f in ('algebra/linear.cpp','algebra/slice.cpp','algebra/grid.hpp','cover/contract.cpp','cover/native.cpp')]
    code=digest(b''.join(f.read_bytes() for f in src));dest=out/('link-'+code[:12]+'.dylib')
    if not dest.exists():
        tmp=out/f'.{os.getpid()}.dylib'
        subprocess.run(['c++','-O3','-std=c++17','-fPIC','-shared','-fno-fast-math','-ffp-contract=off','-I'+str(dir),'-I'+str(SQ),str(src[0]),'-o',str(tmp)],check=True);tmp.replace(dest)
    l=ctypes.CDLL(str(dest));i,p,d=ctypes.c_int,ctypes.c_void_p,ctypes.c_double
    defs=dict(start_program=[i,i],set_height_depth=[i,i],set_azimuth_depth=[i,i],set_continuation_limits=[i,i,i],clear_continuation_passes=[i],add_continuation_pass=[i,i,i],mark_surface_fold=[i],add_move=[i,p,p],row=[i]*5+[d]*4,bar=[i]*3+[d]*2,extra=[i]*5,coplanar=[i]*5,circle=[i]*4+[p],panel=[i,p,i,p,i],screen=[i,i,i,i,p],target_grid=[p,i,i],target_angle=[i]*7+[p],target_sign=[i]*5,square_map=[i,p],square_lookup=[i,i,p])
    for name,args in defs.items():
        fn=getattr(l,name);fn.argtypes=args;fn.restype=i if name=='start_program' else None
    return l,code

def roles(q):return [q[k] for k in 'o j u v k lx la lb ly rx ra rb ry h l s r ll rr cap'.split()]
def square_signs(q):
    return [tuple(q[k] for k in row.split()) for row in ('o ly ry h','ly lb h l','ry rb h r','l lb s ll','r rb s rr','s ll rr cap')]

def descriptors(plan):
    labels,fs,stars=api.normalize(plan['whole_body_faces'])
    V=[labels.index(v) for v in plan['disk_to_input_labels']]
    P=[[V[v] for v in f] for f in plan['disk_faces']];sch=plan['schedule'];tt=sch['witness']['steps']
    arrive={};signs=[];axes=[]
    measured=set(tuple(sorted((a,b))) for f in fs for a,b in __import__('itertools').combinations(f,2))
    for i,s in enumerate([dict(op='base',face=sch['face']),*tt],1):
        k=s['op']
        if k=='base' or k=='panel':new=P[s['face']]
        elif k=='fold':
            f,g=P[s['from_face']],P[s['to_face']];a,b=[V[v] for v in s['edge']];j=f.index(a)
            if f[(j+1)%len(f)]!=b:a,b=b,a
            axes.append([a,b,f,g]);new=g
        elif k=='contact':
            v=V[s['vertex']];new=set().union(*(fs[fi] for _,_,fi in stars[v]))
        else:
            t=V[s['vertex']];abc=[V[v] for v in s['anchors']]
            abc=next(Q for Q in __import__('itertools').permutations(abc) if tuple(sorted(Q[:2])) in measured and tuple(sorted((Q[0],Q[2]))) in measured)
            signs.append((*abc,t));new=[t]
        for v in new:arrive.setdefault(v,i)
    return axes,signs,arrive

def physical_angles(axes,arrive):
    out=[]
    for a,b,f,g in axes:
        A=next((p for p in f if p not in (a,b)),None)
        possible=[]
        for p in set(f)-{a,b}:
            for q in set(g)-{a,b}:
                if any(v not in arrive for v in (a,b,p,q)):continue
                k=max(arrive[i] for i in (a,b,p,q));j=(f.index(p)-f.index(a))%len(f);l=(g.index(q)-g.index(b))%len(g)
                xp,hp=geom.polygon(len(f))[j];xx,hq=geom.polygon(len(g))[l];xq=1-xx
                if not (hp>0 and hq>0):continue
                possible.append((k,-float(hp*hq),p,q,[xp,xq,hp,hq]))
        if not possible:raise ValueError('Source cannot measure the target axis')
        k,_,p,q,coeff=min(possible);out.append((0,[a,b,p,q],k,coeff))
    return out

def square_angles(q,arrive):
    beta=(1-arb(5).sqrt())/4;sig=(1-beta*beta).sqrt();tau=arb(3).sqrt()/2
    return [(1,[q[x] for x in row.split()],max(arrive[q[x]] for x in row.split()),[beta,0,sig,tau]) for row in ('j u o lx','k v o rx')]
def set_map(lib,targ,d,angles,signs,arrive):
    lib.target_grid(targ.ctypes.data,len(targ),d)
    for j,(kind,ids,when,coef) in enumerate(angles):
        vals=np.array([x for v in coef for x in endpoints(v)],np.float64)
        lib.target_angle(j,kind,*ids,when,vals.ctypes.data)
    for a,b,c,t in signs[:6]:
        when=max(arrive.get(v,10000) for v in [a,b,c,t]);lib.target_sign(a,b,c,t,when)

def main(a):
    face=a.faces.read_bytes();raw=json.loads(face)['faces'];sha=digest(face)
    orig=a.physical.read_bytes();pm=json.loads(orig);pr=a.physical.parent; sqraw=a.square.read_bytes();sc=json.loads(sqraw)
    if pm['faces_sha256']!=sha or sc['config']['face_sha256']!=sha:raise ValueError('Mismatched input')
    planraw=(pr/'plan.json').read_bytes();plan=json.loads(planraw);q=sc['config']['model']
    if pm['plan_sha256']!=digest(planraw) or plan['whole_body_faces']!=raw or q not in list(recognize(raw)):raise ValueError('Wrong chart')
    phys=pr/pm['frontier'];sq=a.square.parent/sc['file']
    for f,hash_ in [(phys,pm['frontier_sha256']),(sq,sc['sha256'])]:
        if digest(f.read_bytes())!=hash_:raise ValueError('Frontier hash mismatch')
    P=np.ascontiguousarray(np.load(phys)['rows'],np.uint64);S=np.ascontiguousarray(np.load(sq)['rows'],np.uint64)
    dp=pm['history'][-1]['depth'];ds=sc['depth'];init=(words(P),words(S))
    a.out.mkdir(exist_ok=True,parents=True)
    lib,k=build(a.out)
    with ctx.workprec(160):
        program,bits=register(lib,plan);ax,sg,ap=descriptors(plan)
        ordered=roles(q);ss={v:k for v,k in zip(ordered,[0]*13+[1]+[2]*3+[3]*2+[4])}
        aa=square_angles(q,ap);bb=physical_angles(ax,ss)
        lib.square_map(len(set().union(*raw)),array(ordered).ctypes.data)
    hist=[];start=time.monotonic()
    for iteration in range(a.rounds):
        prev=(words(P),words(S));t=time.monotonic()
        set_map(lib,P,dp,bb,sg,ss)
        if len(S):lib.square_lookup(len(S),ds,S.ctypes.data)
        S=S[S[:,4]!=0];st=time.monotonic()
        set_map(lib,S,ds,aa,square_signs(q),ap)
        if len(P) and len(S):screen(lib,program,P,dp,a.workers)
        elif not len(S):P=P[:0]
        P=P[P[:,4]!=0];after=(words(P),words(S));now=time.monotonic()
        assert after[0]<=prev[0] and after[1]<=prev[1]
        hist.append(dict(before=prev,after=after,physical_cells=len(P),square_cells=len(S),square_seconds=st-t,physical_seconds=now-st))
        print(hist[-1],flush=True)
        if prev==after or not len(P) or not len(S):break
    fp=a.out/'physical.npz';fs=a.out/'square.npz';np.savez_compressed(fp,rows=P);np.savez_compressed(fs,rows=S)
    rec=dict(scope='Same whole body must map into each complete signed domain. Both fold directions and uncertain pivots retained.',faces_sha256=sha,
             physical_source_sha256=digest(orig),physical_frontier_sha256=digest(phys.read_bytes()),square_source_sha256=digest(sqraw),square_frontier_sha256=digest(sq.read_bytes()),
             code_sha256=k,depths=[dp,ds],initial_words=init,rounds=hist,seconds=time.monotonic()-start,complete_absence=not len(P) or not len(S),
             files={fp.name:digest(fp.read_bytes()),fs.name:digest(fs.read_bytes())})
    (a.out/'run.json').write_text(json.dumps(rec,indent=2))
if __name__=='__main__':
    p=argparse.ArgumentParser()
    for s in ('faces','physical','square','out'):p.add_argument(s,type=Path)
    p.add_argument('--rounds',type=int,default=8);p.add_argument('--workers',type=int,default=2);main(p.parse_args())
