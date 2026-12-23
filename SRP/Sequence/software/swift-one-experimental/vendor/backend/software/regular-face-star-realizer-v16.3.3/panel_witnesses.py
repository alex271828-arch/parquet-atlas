"""Propose strict vertex-interior witnesses from a recognized strip and its face list.

The samples are only hints. A row (p,a,b,c,d) addresses native vertex slots;
only the strip kernel's outward test of all barycentric signs can exclude a box.
"""
from collections import Counter
import ctypes
from importlib.util import module_from_spec, spec_from_file_location
from itertools import product
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

import numpy as np
from scipy.optimize import brentq
from scipy.spatial import ConvexHull, QhullError


def _strip_roots(faces, model, sections, angles):
    # Reuse the recognized strip's floating-point formula. The two inherited
    # modules named discover expose different APIs, so bind the circuit builder
    # by its file path, without changing sys.modules or its caller's search path.
    import strips
    src=Path(strips.__file__).resolve().parents[1]/'contact-seed-patch/discover.py'
    spec=spec_from_file_location('strip_witness_gates',src)
    module=module_from_spec(spec);spec.loader.exec_module(module)
    Gate=module.Gate
    strips.configure(faces)
    u,t=Gate('u'),Gate('t');w=[Gate(f'w[{i}]') for i in range(3)]
    gap,orientation,pose=strips.run_strip(model['strip'],u,t,w,return_sine=True)
    labels=sorted(pose);slots=[model['labels'][v] for v in labels]
    entries=[gap,orientation,*[x for v in labels for x in pose[v]]]
    code=['#include <cmath>','using T=double;',
          'extern "C" void position(double u,double t,const double*w,double*r){',
          *Gate.lines,*[f'r[{j}]={Gate.ref(x)};' for j,x in enumerate(entries)],'}',
          'extern "C" void sweep(double u,const double*ts,const double*w,double*g,int n){',
          f'double buf[{len(entries)}];',
          'for(int i=0;i<n;++i){position(u,ts[i],w,buf);g[i]=buf[0];}}']
    ptr=np.ctypeslib.ndpointer(dtype=np.float64,flags='C_CONTIGUOUS')
    ts=np.tan(np.linspace(-np.pi+.000001,np.pi-.000001,angles)/2)
    gaps=np.empty(angles);buf=np.empty(len(entries))
    with TemporaryDirectory() as tmp:
        cpp=Path(tmp)/'proposer.cpp';so=Path(tmp)/'proposer.so'
        cpp.write_text('\n'.join(code));subprocess.run(['c++','-std=c++17','-O2','-ffp-contract=off','-fno-fast-math','-shared','-fPIC',str(cpp),'-o',str(so)],check=True)
        lib=ctypes.CDLL(str(so))
        lib.position.argtypes=[ctypes.c_double,ctypes.c_double,ptr,ptr];lib.position.restype=None
        lib.sweep.argtypes=[ctypes.c_double,ptr,ptr,ptr,ctypes.c_int];lib.sweep.restype=None
        for k in range(sections):
            u=float(np.tan((k+.5)*np.pi/(2*sections)))
            for signs in product((-1.,1.),repeat=3):
                w=np.asarray(signs);lib.sweep(u,ts,w,gaps,angles)
                mask=np.isfinite(gaps[1:])&np.isfinite(gaps[:-1])&(np.signbit(gaps[1:])!=np.signbit(gaps[:-1]))
                def residual(t):
                    lib.position(u,t,w,buf)
                    return buf[0]
                for i in np.flatnonzero(mask):
                    try:t=brentq(residual,ts[i],ts[i+1],xtol=1e-12)
                    except (RuntimeError,ValueError):continue
                    if abs(residual(t))>1e-7 or not (np.all(np.isfinite(buf)) and buf[1]>0):continue
                    yield dict(zip(slots,buf[2:].reshape(-1,3).copy()))


def _prefixes(model):
    """Try each attachable panel separately, and the regular construction prefix."""
    core=set(model['core']);steps=model['steps']
    result={}
    for f in model['faces']:
        if len(f)<4 or len(core.intersection(f))<2:continue
        known=set(core);prefix=[]
        for s in steps:
            if s['vertex'] in f and set(s['args'])<=known:
                prefix.append(s);known.add(s['vertex'])
        if prefix:result[tuple(s['vertex'] for s in prefix[:4])]=prefix[:4]
    if steps:result[tuple(s['vertex'] for s in steps[:4])]=steps[:4]
    return list(result.values())


def propose_bank(faces,model,*,sections=96,angles=512,max_rows=512):
    """Return reproducible candidate rows; called after the strip compiler is loaded."""
    from exposure import proposals
    from build_bank import spheres
    phi=(1+5**.5)/2;slots={int(v):i for v,i in model['labels'].items()}
    model=dict(model,labels=slots)
    radii={}
    for a,b,k in model['lengths']:
        if 'chord_constants' in model:r=sum(model['chord_constants'][k][0])/2
        else:r=1. if k==1 else phi*phi
        radii[tuple(sorted((a,b)))]=r
    ears=[dict(vertex=v,op='twin',args=c) for v,c in ((18,(10,5,25)),(28,(23,15,34)),(19,(25,18,31)),(22,(15,14,28)))]
    hits=Counter();margin={}
    def exposed(points):
        try:return len(ConvexHull(np.array(list(points.values()))).vertices)==len(points)
        except QhullError:return False
    def record(points):
        rows,_=proposals(points,per_target=1)
        for row in rows:
            ids=tuple(row['vertices']);hits[ids]+=1; margin[ids]=max(margin.get(ids,0),row['margin'])
    def extend(states,steps):
        for s in steps:
            fresh=[];v=s['vertex'];ia,ib,ic=s['args']
            for p in states:
                a,b,c=(p[j] for j in (ia,ib,ic))
                if s['op'] in ('pentagon','panel'):
                    factor=phi if s['op']=='pentagon' else sum(model['panel_factors'][s['parameter']])/2
                    poses=[a+factor*(c-b)]
                else:poses=spheres(a,b,c,1.,1.,radii[tuple(sorted((v,ic)))])
                for pos in poses:
                    q={**p,v:pos}
                    if exposed(q):fresh.append(q)
                    else:record(q)
            states=fresh
            if not states:break
        return states
    prefixes=_prefixes(model)
    for i,p in enumerate(_strip_roots(faces,model,sections,angles)):
        if not exposed(p):
            if i%8==0:record(p)
            continue
        full=extend([p],ears)
        for prefix in prefixes:extend(full,prefix)
    rows=sorted(hits,key=lambda r:(-hits[r],-margin[r],r))[:max_rows]
    return ''.join(' '.join(map(str,r))+'\n' for r in rows)
