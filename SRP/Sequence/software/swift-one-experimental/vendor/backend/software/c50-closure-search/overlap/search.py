"""Intersect the two opposite contact charts of the same full labeled body."""
import argparse,ctypes,json,math,subprocess,sys
from collections import Counter
from fractions import Fraction
from itertools import product
from pathlib import Path
from time import monotonic
import networkx as nx
import numpy as np
from flint import arb,ctx
HERE=Path(__file__).resolve().parent;sys.path.insert(0,str(HERE.parent/'contact'))
# The sibling search module has the same name if this script is imported, so
# load it with an explicit distinct module name before importing its companions.
import importlib.util
p=importlib.util.spec_from_file_location('contact_search',HERE.parent/'contact/search.py');contact=importlib.util.module_from_spec(p);p.loader.exec_module(contact)
from lift import sub,dot,add,cross,mul
digest=contact.digest

def canonical(f):return min(tuple(g[i:]+g[:i]) for g in (f,f[::-1]) for i in range(len(f)))

def verify(faces,source):
    models=contact.recognize(faces)
    far=[m for m in models if m['contact']==source['mirror_contact'] and m['mirror_contact']==source['contact']]
    graph=nx.Graph()
    for f in faces:graph.add_edges_from(zip(f,f[1:]+f[:1]))
    required=sorted(map(canonical,faces))
    for opp in far:
        constraints={v:opp['roles'][k] for k,v in source['roles'].items()}
        for mp in nx.algorithms.isomorphism.GraphMatcher(graph,graph).isomorphisms_iter():
            if all(mp[v]==w for v,w in constraints.items()) and sorted(canonical([mp[v] for v in f]) for f in faces)==required:
                # Native role formulas read e=H, f=right-panel tip, x=Q,
                # p=D. Validate all native substitutions from the face lists.
                m=source['roles'];r=opp['roles'];pent=list(source['right_pentagon'])
                needed=dict(o=m['contact2'],e=m['other'],f=pent[0],a=pent[3],x=m['q'],p=m['d'],d=m['p'],z=m['r'],q=m['x'],hub=m['peak'],r=source['opposite_pentagon'][4],other=m['e'],contact2=m['o'])
                if any(r[k]!=v for k,v in needed.items()):raise ValueError('Roles do not realize the opposite coordinate transform')
                return opp,mp
    raise ValueError('No verified face-list relabeling maps all matched roles')

def build():
    src=HERE/'overlap.cpp';key=digest(b''.join(f.read_bytes() for f in [src,*contact.FILES]))
    so=HERE/('overlap-'+key[:14]+'.dylib')
    if not so.exists():subprocess.run(['clang++','-O3','-std=c++17','-ffp-contract=off','-fno-fast-math','-fPIC','-shared',str(src),'-o',str(so)],check=True)
    lib=ctypes.CDLL(str(so));ptr=ctypes.c_void_p
    lib.start_images.argtypes=[ctypes.c_int]
    lib.append_images.argtypes=[ptr,ctypes.c_int,ctypes.c_int,ctypes.c_int]
    lib.propagate.argtypes=[ptr,ctypes.c_int,ptr]
    lib.control_row.argtypes=[ptr,ctypes.c_int,ctypes.c_int,ctypes.c_int,ctypes.c_int,ctypes.c_uint32]
    return lib,key

def parameters(P,mod,d):
    z=mod['roles'];o=P[z['o']];e,f,x,b=[sub(P[z[k]],o) for k in ['e','f','x','p']]
    beta=(1-arb(5).sqrt())/4;tau=arb(3).sqrt()/2;sigma=(1-beta**2).sqrt()
    tangent=mul(1/sigma,sub(f,mul(beta,e)))
    co=dot(x,tangent)/tau;si=dot(x,cross(e,tangent))/tau
    mid=mul(arb(1)/2,add(e,x));off=sub(b,mid)
    cv=-dot(off,mid)*4/3;sv=-dot(off,cross(sub(x,e),mid))*4/3
    chart=[];ix=[];positions=[]
    for c,s in ((co,si),(cv,sv)):
        if c.contains(0):raise ValueError('seam')
        h=int(c<0);v=s/(1+(-c if h else c));i=math.floor((float(v)+1)*2**(d-1))
        if not (-1+i/2**(d-1)<v<-1+(i+1)/2**(d-1)):raise ValueError('parameter box spans chosen cell')
        chart.append(h);ix.append(i);positions.append(float(v))
    # The signs of the five oriented volume lifts in the compact frontier.
    bits=[]
    for p,a,b,c in [('hub','e','a','p'),('q','x','p','d'),('r','p','q','hub'),('middle','hub','a','r'),('other','q','contact2','d')]:
        if not all(z[k] in P for k in (p,a,b,c)):bits.append([0,1]);continue
        ref=P[z[a]];s=dot(sub(P[z[p]],ref),cross(sub(P[z[b]],ref),sub(P[z[c]],ref)))
        bits.append([0,1] if s.contains(0) else [int(s>0)])
    mask=sum(1<<sum(i<<j for j,i in enumerate(w)) for w in product(*bits))
    return chart,ix,mask,positions

def controls(a,lib,near,far):
    raw=a.controls.read_bytes();data=json.loads(raw);rows=[]
    with ctx.workprec(170):
        for i,rec in enumerate(data['candidates'] if 'candidates'in data else data['rows']):
            pos=rec.get('certificate') or rec.get('result')
            if not pos:continue
            for refl in [1,-1]:
                P={int(v):tuple(arb(q)*(refl if j==2 else 1) for j,q in enumerate(x)) for v,x in pos['points'].items()}
                for d in range(a.depth,0,-1):
                    try:
                        c,j,mask,t=parameters(P,near,d);h,k,target,u=parameters(P,far,d)
                        break
                    except ValueError as e:reason=str(e)
                else:rows.append({'source':i,'reflection':refl,'open':reason});continue
                row=np.array([*c,*j,mask],np.uint32)
                result=lib.control_row(row.ctypes.data,d,h[0]*2+h[1],*k,target)
                if not result:raise ArithmeticError(('Lost asymmetric control',i,refl,t,u,hex(mask),hex(target)))
                rows.append(dict(source=i,reflection=refl,source_coords=t,target_coords=u,depth=d,constrained=result==1))
    return rows

def main(a):
    begin=monotonic();raw=a.faces.read_bytes();faces=json.loads(raw)['faces']
    status=(a.frontier/'run.json').read_bytes();p=json.loads(status);model=p.get('model') or p.get('applied_model')
    if model is None and a.require_model is not None:
        canonical_source=json.loads((a.require_model/'run.json').read_bytes());model=canonical_source.get('model') or canonical_source.get('applied_model')
        # The contact chart is unchanged across depth sweeps. Check a chart
        # ancestor with the same compact bit conventions, frame and original input.
        if canonical_source['faces_sha256']!=digest(raw):raise ValueError('Different geometry of original model')
        if p['source_contact_sha256']!=digest((a.require_model/'run.json').read_bytes()):
            historic=a.require_model/f"depth-{p['depth']}.npz"
            if p.get('depth') not in [z['depth'] for z in canonical_source['history']] or not historic.exists():
                raise ValueError('No matching original chart history')
            ancestor=dict(canonical_source,history=canonical_source['history'][:p['depth']+1],frontier=historic.name,frontier_sha256=digest(historic.read_bytes()))
            ancestor['elapsed']=sum(s['seconds'] for s in ancestor['history']);ancestor['complete']=not ancestor['history'][-1]['rectangles']
            if digest(json.dumps(ancestor,indent=2).encode())!=p['source_contact_sha256']:raise ValueError('Cannot bind original contact snapshot')
    if model is None:raise ValueError('Missing authenticated source chart')
    far,mp=verify(faces,model)
    if digest(raw)!=p['faces_sha256'] or model not in contact.recognize(faces):raise ValueError('Different face input or chart')
    if a.mixed:
        mixraw=a.mixed.read_bytes();mix=json.loads(mixraw)
        if mix['parent_sha256']!=digest(status) or not mix['complete_source_scan'] or mix['tested']!=mix['source_rectangles'] or mix['face_sha256']!=digest(raw) or mix['depth']!=p['depth']:raise ValueError('Wrong source comparison')
        d=mix['depth'];fp=a.asset;b=fp.read_bytes();expected=mix['retained_sha256'];n=mix['remaining_rectangles'];expectedw=mix['after_both']
    else:
        d=p['history'][-1]['depth'];fp=a.frontier/p['frontier'];b=fp.read_bytes();expected=p['frontier_sha256'];n=p['history'][-1]['rectangles'];expectedw=p['history'][-1]['words']
    if digest(b)!=expected:raise ValueError('Incorrect source frontier')
    with np.load(fp) as bank:rows=np.ascontiguousarray(bank['rows'],np.uint32)
    if len(rows)!=n or np.any(rows[:,2:4]>=1<<d) or sum(int(w).bit_count() for w in rows[:,4])!=expectedw:raise ValueError('Invalid source cells')
    if a.out.exists():raise FileExistsError(a.out)
    lib,key=build();tests=controls(a,lib,model,far) if a.controls else []
    # In sample mode, every target cell is still indexed. Untested source
    # rows are not processed or reclaimed as exclusions at any later pass.
    lib.start_images(d);clock=monotonic()
    if a.sample:
        ii=np.sort(np.random.default_rng(a.seed).choice(len(rows),size=min(a.sample,len(rows)),replace=False))
        for i in ii:lib.append_images(rows.ctypes.data,int(i),1,a.lock)
    else:
        for i in range(0,len(rows),1024):lib.append_images(rows.ctypes.data,i,min(1024,len(rows)-i),a.lock)
    prepare=monotonic()-clock;iters=[];fullwords=sum(int(v).bit_count() for v in rows[:,4])
    stable=False
    for k in range(a.limit if not a.sample else 1):
        cur=rows.copy();stats=np.zeros(5,np.int64);tick=monotonic();lib.propagate(cur.ctypes.data,len(rows),stats.ctypes.data)
        if a.sample:cur0=rows[ii];cur=cur[ii]
        else:cur0=rows
        wb=sum(int(x).bit_count() for x in cur0[:,4]);wa=sum(int(x).bit_count() for x in cur[:,4])
        if np.any((cur[:,4]&cur0[:,4])!=cur[:,4]):raise ArithmeticError('New mask outside old')
        iters.append(dict(round=k+1,source_words=wb,remaining_words=wa,words_excluded=wb-wa,live_rectangles=int(np.count_nonzero(cur[:,4])),free_words=int(stats[0]),tree_nodes=int(stats[2]),images=int(stats[3]),geometric_before_lookup=int(stats[4]) if not a.sample else None,seconds=monotonic()-tick))
        if not a.sample:
            if stats[1]!=wb-wa:raise ArithmeticError('Mask bookkeeping')
            rows=cur
            if wb==wa:stable=True;break
        print(iters[-1],flush=True)
    final=a.out.with_suffix('.npz')
    if not a.sample:np.savez_compressed(final,rows=rows[rows[:,4]!=0])
    report=dict(scope='Whole bodies only. The independently relabeled contact of the same body must belong to the complete saved target contact frontier. Not an assertion of spatial symmetry or equal parameter pairs.',faces_sha256=digest(raw),native_sha256=key,parent_sha256=digest(status),parent_frontier_sha256=digest(b),apex_models=[model,far],face_involution=mp,mixed_sha256=digest(a.mixed.read_bytes()) if a.mixed else None,sample=a.sample,depth=d,locked_sign_level=a.lock,prepared_seconds=prepare,controls_sha256=digest(a.controls.read_bytes()) if a.controls else None,controls=tests,rounds=iters,stable=stable,latest_open_signed=str(Fraction(iters[-1]['remaining_words'],128*4**d)) if not a.sample else None,latest_open_unsigned=str(Fraction(iters[-1]['live_rectangles'],4*4**d)) if not a.sample else None,source_full_signed_words=fullwords,frontier_sha256=digest(final.read_bytes()) if not a.sample else None,seconds=monotonic()-begin,global_body_absence=not a.sample and not iters[-1]['remaining_words'],global_disk_census_complete=False)
    a.out.write_text(json.dumps(report,indent=2));print('time',report['seconds'],'preparation',prepare,'stable',stable)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    for k in ['faces','frontier','out']:p.add_argument(k,type=Path)
    p.add_argument('--controls',type=Path);p.add_argument('--mixed',type=Path);p.add_argument('--asset',type=Path);p.add_argument('--require-model',type=Path);p.add_argument('--depth',type=int,default=15);p.add_argument('--lock',type=int,choices=[0,1,2],default=2);p.add_argument('--limit',type=int,default=8);p.add_argument('--sample',type=int,default=0);p.add_argument('--seed',type=int,default=149)
    a=p.parse_args()
    if not (a.limit>0 and 1<=a.depth<=28 and a.sample>=0):p.error('Invalid controls')
    main(a)
