"""Compile face-incidence operations and their earliest necessary constraints."""
import ctypes,hashlib,subprocess,os,sys
from itertools import combinations,permutations
from functools import lru_cache
from pathlib import Path
import numpy as np
from flint import arb,ctx
from plans import api,HERE,V1
import geometric as geom
from reflection_support import Reflections,eager_contacts
from shared_constraints import for_native
from geometric_rules import proper_contact_hypotheses

def array(v):return np.array(v,dtype=np.int32)
def ptr(v):return v.ctypes.data
def endpoints(x):return list(geom.outward_endpoints(arb(x)))
@lru_cache(None)
def length(n,k):
    if k==1:return arb(1)
    return (arb.pi()*k/n).sin()/(arb.pi()/n).sin()
def cosangle(n):return -(arb.pi()*2/n).cos()
def edge(a,b):return (a,b) if a<b else (b,a)

def library(out):
    native=V1/'software/c50-closure-search/contact'
    root=V1/'software'; source=HERE/'kernel.cpp'
    # Alternative dependency includes follow the established interval kernel's exact source files.
    paths=[native/'arms.cpp',source,HERE/'third_fold.hpp',root/'c50-pyramid-global/algebra/linear.cpp',root/'c50-pyramid-global/algebra/slice.cpp',root/'c50-pyramid-global/algebra/grid.hpp',root/'c50-pyramid-global/cover/contract.cpp',root/'c50-pyramid-global/cover/native.cpp']
    key=hashlib.sha256(b''.join(p.read_bytes() for p in paths)).hexdigest()
    sys.path.insert(0,str(HERE.parent))
    from shared_cache import kernel
    dest=kernel(source,native,out,key)
    lib=ctypes.CDLL(str(dest));i,p,d=ctypes.c_int,ctypes.c_void_p,ctypes.c_double
    for name,args in dict(fixed_row=[i,i]+[d]*6,start_program=[i,i],set_height_depth=[i,i],set_azimuth_depth=[i,i],set_continuation_limits=[i,i,i],clear_continuation_passes=[i],add_continuation_pass=[i,i,i],mark_surface_fold=[i],add_move=[i,p,p],row=[i]*5+[d]*4,bar=[i]*3+[d]*2,extra=[i]*5,coplanar=[i]*5,circle=[i]*4+[p],panel=[i,p,i,p,i],screen=[i,i,i,i,p]).items():
        f=getattr(lib,name);f.argtypes=args;f.restype=i if name=='start_program' else None
    return lib,key

class Unsupported(Exception):pass

def register(lib,proposal, tracked=6,extra_crossings=True,whole=True,extend=True,record_equations=False,reflection=False):
    labs,faces,stars=api.normalize(proposal['whole_body_faces'])
    shared=for_native(lib,faces,whole)
    reflect=Reflections(faces,labs) if reflection else None
    verts=[labs.index(k) for k in proposal['disk_to_input_labels']];patch=[[verts[i] for i in f] for f in proposal['disk_faces']]
    schedule=proposal['schedule'];steps=schedule['witness']['steps']
    ns=sum(s['op']=='three_spheres' for s in steps);tracked=min(ns,tracked,6)
    chords={};edges=set();chord_source={};equations=[]
    for f in faces:
        for i,j in combinations(range(len(f)),2):
            k=min(j-i,len(f)-j+i);chords.setdefault(edge(f[i],f[j]),length(len(f),k))
            if record_equations:chord_source.setdefault(edge(f[i],f[j]),(len(f),k))
            if k==1:edges.add(edge(f[i],f[j]))
    id=lib.start_program(len(labs),tracked);known=set();checks=[];h=fold=0;fold_sites=[]
    sites=range(len(labs))
    def L(a,b):return chords[edge(a,b)]
    def select_pivot(anchors):
        return next((z for z in permutations(anchors) if edge(z[0],z[1]) in chords and edge(z[0],z[2]) in chords),None)
    def ray(i,o,a,b):
        l1,l2,R=L(o,a),L(o,b),L(i,o)
        return l1,l2,(l1*l1+R*R-L(i,a)*L(i,a))/(2*l1*R),(l2*l2+R*R-L(i,b)*L(i,b))/(2*l2*R)
    def reg(kind,ii=(),rr=()):
        ints=array([kind,*ii]+[-1]*(8-len(ii)))
        ks=[arb(0)]*8
        for j,val in rr:ks[j]=val
        bounds=np.array([num for k in ks for num in endpoints(k)],dtype=np.float64)
        lib.add_move(id,ptr(ints),ptr(bounds))
    def addrow(v,i,j,k,a,b):lib.row(id,v,i,j,k,*endpoints(a),*endpoints(b))
    def affine(f,abc):
        for v in f:
            if v not in known:
                a,b=geom.affine(f,abc,v);addrow(v,*abc,a,b);known.add(v)
    # Disk moves index the subcomplex. Extension moves already use the indices
    # of the normalized whole sphere; keep the two index spaces separate.
    disk_moves=([dict(op='fixed')] if 'fixed_points' in proposal else [dict(op='base',face=schedule['face'])])+steps
    moves=[(s,patch,verts,proposal['face_ids'],False) for s in disk_moves]
    if whole and extend:
        moves.extend((s,faces,range(len(labs)),range(len(faces)),True) for s in proposal.get('extension',()))
    reorder_count=0
    if reflection and not 'fixed_points' in proposal:
        moves,reorder_count=eager_contacts(moves,faces,stars)
    constructed_disk=set()
    executed=[]
    stopped=None
    for step,panels,vertices,face_ids,in_extension in moves:
        old=set(known);op=step['op'];used=set()
        if op=='fixed':
            reg(5)
            for v,xyz in proposal['fixed_points'].items():
                v=int(v);lib.fixed_row(id,v,*[b for pair in xyz for b in pair]);known.add(v)
            used.update(edge(a,b) for a,b in combinations(known,2))
        elif op=='base':
            f=panels[step['face']];reg(0)
            for v,(x,y) in zip(f,geom.polygon(len(f))):addrow(v,-1,-1,-1,x,y)
            known.update(f);used.update(edge(a,b) for a,b in combinations(f,2))
        elif op=='fold':
            src,face=panels[step['from_face']],panels[step['to_face']]
            a,b=map(vertices.__getitem__,step['edge'])
            if src[(src.index(a)+1)%len(src)]!=b:a,b=b,a
            q=face.index(b);cy=face[q:]+face[:q]
            if cy[1]!=a:raise ValueError('Invalid hinge orientation')
            hit=reflect.fold(face,a,b,known) if reflect else None
            if hit:
                o,u,w=hit['anchors'];t=hit['target']
                reg(6,[o,u,w,t,hit['old']],[(1,hit['lower'])])
                known.add(t);affine(face,[a,b,t]);reflect.record(hit,'fold')
            else:
                reg(1,[a,b,-1,-1,fold,*src[:3]],[(0,1/(arb.pi()*2/len(src)).sin())]);fold+=1
                for v,(x,y) in zip(cy,geom.polygon(len(cy))):
                    if v not in known:addrow(v,-1,-1,-1,x,y)
            known.update(face);used.update(edge(u,v) for u,v in combinations(face,2) if not reflection or {u,v}<=((known-old)|{a,b}))
        elif op=='panel':
            f=panels[step['face']];abc=[vertices[k] for k in step['anchors']]
            if not set(abc)<=known or not set(abc)<=set(f):raise ValueError('Unknown panel reference')
            reg(2);affine(f,abc);used.update(edge(a,b) for a,b in combinations(f,2) if (a not in old or b not in old) and (not reflection or {a,b}<=(set(abc)|(known-old))))
        elif op=='contact':
            t=vertices[step['vertex']];star=stars[t];given={face_ids[i] for i in step['faces']}
            try:proper_contact_hypotheses(faces,stars,t,sorted(given),known)
            except ValueError as error:raise Unsupported(str(error)) from error
            if not api.alternating([len(faces[fi]) for _,_,fi in star]):raise ValueError('Not alternating')
            j=next(j for j in range(4) if {star[j][2],star[(j+1)%4][2]}==given)
            a,b,c,d=[star[(j+i)%4][0] for i in range(4)]
            if not {a,b,c,t}<=known:raise ValueError('Unknown contact reference')
            A,B=[cosangle(len(faces[star[(j+i)%4][2]])) for i in range(2)]
            R=((1-A*A)*(1-B*B)).sqrt()
            reg(3,[a,b,c,t,int(d in known),d],[(0,2*(A+B)),(1,2+2*(A*B-R)),(2,2+2*(A*B+R))])
            known.add(d)
            for u,w,fi in star:
                f=faces[fi];abc=[t,u,w]
                if not set(abc)<=known:raise ValueError('Missing contact ray')
                before_face=set(known)
                affine(f,abc);used.update(edge(a,b) for a,b in combinations(f,2) if not reflection or {a,b}<=(set(abc)|(known-before_face)))
        elif op=='three_spheres':
            t=vertices[step['vertex']];anchors=[vertices[i] for i in step['anchors']]
            if not set(anchors)<=known:raise ValueError('Unknown sphere reference')
            if reflection and t in known:
                reg(2)
                for z in anchors:lib.bar(id,t,z,*endpoints(L(t,z)**2))
            else:
                abc=select_pivot(anchors)
                if abc is None and in_extension:
                    # Try other prescribed radii to this vertex. If none is
                    # executable, preserve the existing necessary prefix.
                    available=sorted(v for v in known if edge(t,v) in chords)
                    abc=next((p for q in combinations(available,3) if (p:=select_pivot(q)) is not None),None)
                    if abc is None:
                        stopped=dict(vertex=labs[t],step=len(executed),reason='No measured ray pivot for the next sphere')
                        break
                if abc is None:raise Unsupported('No anchored two-ray representation')
                o,a,b=abc;l1,l2,B,C=ray(t,*abc);R=L(t,o)
                hit=reflect.find(t,abc,known) if reflect else None
                if hit:
                    reg(6,[*abc,t,hit['old']],[(1,hit['lower'])]);reflect.record(hit,'three_spheres')
                else:
                    reg(4,[o,a,b,t,h],[(3,l1),(4,l2),(5,B),(6,C),(7,R)]);h+=1
                    adjacent=[j for j,f in enumerate(faces) if o in f and t in f and
                              (f[(f.index(o)+1)%len(f)]==t or f[f.index(o)-1]==t)]
                    left=[j for j in adjacent if a in faces[j]]
                    right=[j for j in adjacent if b in faces[j]]
                    if len(left)==len(right)==1 and left!=right:
                        lib.mark_surface_fold(id)
                        fold_sites.append(dict(edge=[labs[o],labs[t]],tips=[labs[a],labs[b]],
                                               faces=[left[0],right[0]],lift=h-1))
                known.add(t)
                used.update(edge(t,z) for z in abc)
        else:raise ValueError(op)
        new=known-old
        if in_extension:
            executed.append(dict(operation=op,added=[labs[v] for v in sorted(new)]))
        else:
            constructed_disk.update(new)
        for a,b in combinations(sorted(known),2):
            key=edge(a,b)
            if key in chords and key not in used and bool({a,b}&new):
                lib.bar(id,a,b,*endpoints(L(a,b)**2))
                if record_equations:
                    n,k=chord_source[key]
                    equations.append(dict(pair=[labs[a],labs[b]],polygon=n,gap=k,
                                          prior_spheres=h,known_vertices=len(known)))
        if whole:
            if shared is not None:shared.attach(lib,id,known,endpoints)
            for f in faces:
                if not set(f)<=known:continue
                E=[(a,b) for a,b in sorted(edges) if {a,b}<=known and not {a,b}&set(f) and (set(f)|{a,b})&new]
                if extra_crossings and E:lib.panel(id,ptr(array(f)),len(f),ptr(array(E)),len(E))
            for t in set(sites)-known:
                anchors=sorted(a for a in known if edge(t,a) in chords)
                for Q in combinations(anchors,3):
                    if not new&set(Q):continue
                    abc=select_pivot(Q)
                    if abc is not None:
                        ls=np.array([n for x in ray(t,*abc) for n in endpoints(x)],dtype=np.float64)
                        lib.circle(id,*abc,ptr(ls))
                for Q in combinations(anchors,4):
                    if not new&set(Q) or not all(edge(t,a) in edges for a in Q):continue
                    ordered=next((z for z in permutations(Q) if edge(z[0],z[1]) in edges and edge(z[0],z[2]) in edges),None)
                    if ordered:lib.extra(id,*ordered)
    geometry=dict(disk_vertices=[labs[v] for v in sorted(constructed_disk)],
                  scheduled_extension_steps=len(proposal.get('extension',())),
                  executed_extension_steps=len(executed),extension_moves=executed,
                  stopped_extension=stopped,reached_vertices=[labs[v] for v in sorted(known)],
                  missing_vertices=[labs[v] for v in sorted(set(sites)-known)])
    if 'compiled_geometry' in proposal and proposal['compiled_geometry']!=geometry:
        raise ValueError('Saved disk geometry differs from the compiled moves')
    proposal['compiled_geometry']=geometry
    proposal['third_fold_sites']=fold_sites
    if record_equations:proposal['closing_distances']=equations
    if reflection:
        proposal['proper_reflection']=dict(fold_count=fold,sphere_count=h,tracked=min(tracked,h),reordered_contacts=reorder_count,reductions=reflect.rows)
        return id,min(tracked,h)
    return id,tracked
