#!/usr/bin/env python3
"""Non-exhaustive numerical regular-face search. Never emits exact certificates."""
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
os.environ['OMP_NUM_THREADS']='1'
os.environ['MKL_NUM_THREADS']='1'
import argparse,json,time,hashlib,math
from pathlib import Path
from fractions import Fraction
from itertools import combinations
from collections import Counter
import numpy as np
from scipy.linalg import null_space
from scipy.optimize import least_squares,linprog
from provenance import faces_hash
from symmetry import automorphisms
from admissibility import sphere_topology

METRIC_TOL=1e-9
DEDUP_TOL=1e-6
GEOMETRY_TOL=1e-7

class Budget(Exception):pass

def atomic(path,data):
    tmp=path.with_suffix('.tmp');tmp.write_text(json.dumps(data,separators=(',',':'),allow_nan=False));os.replace(tmp,path)

def numeric_version():
    import importlib.metadata
    root=Path(__file__).parent
    h=hashlib.sha256()
    for name in ['numerical_search.py','exact_model.py','symmetry.py','admissibility.py']:
        h.update((root/name).read_bytes())
    for package in ['numpy','scipy','sympy','networkx','python-flint']:h.update(importlib.metadata.version(package).encode())
    return h.hexdigest()

def squared_distances(P):return np.sum((P[:,None,:]-P[None,:,:])**2,axis=2)

class Model:
    def __init__(self,record):
        self.faces=record['candidate']['faces'];m=record['model'];self.n=m['vertex_count'];self.d=m['affine_dimension']
        alpha=m['field']['embedding'] or 0
        def evaluate(raw):
            x=0.
            for q in reversed(raw):x=x*alpha+float(Fraction(q))
            return x
        B=np.array([[evaluate(raw) for raw in row] for row in m['basis']])
        self.seed=max(self.faces,key=len);a,b,c=self.seed[:3]
        C=B-B[a]
        # An orthonormal basis avoids the large coefficients of an echelon basis.
        U,s,_=np.linalg.svd(C,full_matrices=False)
        if s[-1]<1e-11*s[0]:raise ValueError('numerically ill-conditioned affine model')
        U=U[:,:self.d]
        theta=2*np.pi/len(self.seed)
        self.target=np.array([[1.,0.,0.],[1+np.cos(theta),np.sin(theta),0.]])
        A=U[[b,c]]
        self.P0=U@np.linalg.lstsq(A,self.target,rcond=None)[0]
        self.Z=U@null_space(A)
        self.k=self.Z.shape[1]
        metric={}
        for f in self.faces:
            for i,j in combinations(range(len(f)),2):
                value=(np.sin(np.pi*(j-i)/len(f))/np.sin(np.pi/len(f)))**2
                pair=tuple(sorted((f[i],f[j])))
                if pair in metric and abs(metric[pair]-value)>1e-10:raise ValueError('inconsistent prescribed distance')
                metric[pair]=value
        self.pairs=np.array(list(metric),dtype=int);self.D=np.array(list(metric.values()))
        i,j=self.pairs.T
        self.L=self.Z[i]-self.Z[j];self.W=self.P0[i]-self.P0[j]
        self.adjacency=np.zeros((self.n,self.n))
        for f in self.faces:
            for a,b in zip(f,f[1:]+f[:1]):self.adjacency[a,b]=self.adjacency[b,a]=1
        _,self.spectral=np.linalg.eigh(np.diag(self.adjacency.sum(axis=1))-self.adjacency)
        self.scale=math.sqrt(np.mean(self.D)/(3*max(np.mean(np.sum(self.L**2,axis=1)),1e-9)))
        self.metric_neighbors=[[] for _ in range(self.n)]
        for a,b in self.pairs:self.metric_neighbors[a].append(b);self.metric_neighbors[b].append(a)

    def unpack(self,x):return self.P0+self.Z@x.reshape(self.k,3)
    def residual(self,x):
        delta=self.W+self.L@x.reshape(self.k,3)
        return (np.sum(delta*delta,axis=1)-self.D)/self.D
    def jac(self,x):
        delta=self.W+self.L@x.reshape(self.k,3)
        return (2*self.L[:,:,None]*delta[:,None,:]/self.D[:,None,None]).reshape(len(self.D),-1)
    def gauge(self,P):
        a,b,c=self.seed[:3];P=P-P[a];u=P[b]/np.linalg.norm(P[b]);v=P[c]-np.dot(P[c],u)*u
        v=v/np.linalg.norm(v);w=np.cross(u,v)
        return P@np.array([u,v,w]).T/np.linalg.norm(P[b])
    def pack(self,P):return np.linalg.lstsq(self.Z,self.gauge(P)-self.P0,rcond=None)[0].ravel()
    def start(self,rng,trial,pool):
        if pool and trial%3:
            x=pool[int(rng.integers(len(pool)))].copy()
            return x+rng.normal(size=x.shape)*self.scale*rng.choice([.03,.12,.35,.7])
        if trial%8 in (0,1,2):
            P=self.spectral[:,1:4].copy()
            if trial%8:P+=rng.normal(size=P.shape)*(.03 if trial%8==1 else .15)
            try:return self.pack(P)
            except (ValueError,np.linalg.LinAlgError):pass
        return rng.normal(size=self.k*3)*self.scale*rng.choice([.4,.7,1,1.5])


def screen(faces,P):
    """Floating-point geometric screening, NOT a rigorous embedding certificate."""
    D=squared_distances(P);np.fill_diagonal(D,np.inf);sep=float(np.sqrt(D.min()))
    if sep<1e-5:return None,'near_coincident_vertices'
    s=np.linalg.svd(P-P.mean(axis=0),compute_uv=False)
    if s[-1]<1e-6:return None,'near_planar'
    tri=np.array([(f[0],f[i],f[i+1]) for f in faces for i in range(1,len(f)-1)])
    A,B,C=P[tri[:,0]],P[tri[:,1]],P[tri[:,2]]
    normals=np.cross(B-A,C-A);normals/=np.linalg.norm(normals,axis=1)[:,None]
    b=np.sum(normals*A,axis=1);best=None
    n=len(P)
    for sign in (1,-1):
        N=normals*sign;rhs=b*sign
        fit=linprog([0,0,0,-1],A_ub=np.column_stack([N,np.ones(len(N))]),b_ub=rhs,bounds=[(-n,n)]*3+[(None,None)],method='highs')
        if fit.success:
            margin=float(np.min(rhs-N@fit.x[:3]))
            if best is None or margin>best[0]:best=(margin,fit.x[:3],sign)
    if best is None or best[0]<GEOMETRY_TOL:return None,'no_robust_numerical_kernel'
    margin,center,sign=best
    rays=P-center;rays/=np.linalg.norm(rays,axis=1)[:,None]
    triangles=tri if sign==1 else tri[:,[0,2,1]]
    A,B,C=rays[triangles[:,0]],rays[triangles[:,1]],rays[triangles[:,2]]
    det=np.sum(A*np.cross(B,C),axis=1)
    if det.min()<GEOMETRY_TOL:return None,'near_degenerate_radial_triangle'
    edge=np.array(sorted({tuple(sorted((a,b))) for f in triangles for a,b in zip(f,np.roll(f,-1))}))
    crosses=np.cross(rays[edge[:,0]],rays[edge[:,1]])
    rng=np.random.default_rng(945);degrees=[];clearances=[]
    for _ in range(40):
        ray=rng.normal(size=3);ray/=np.linalg.norm(ray)
        clearance=float(np.min(np.abs(crosses@ray)))
        if clearance<1e-5:continue
        signs=np.column_stack([np.cross(B,C)@ray,np.cross(C,A)@ray,np.cross(A,B)@ray])
        degree=int(np.sum(np.all(signs>0,axis=1)));degrees.append(degree);clearances.append(clearance)
        if degree!=1:return None,'radial_overlap'
        if len(degrees)==3:break
    if len(degrees)<3:return None,'radial_test_unresolved'
    planarity=0.
    for f in faces:
        Q=P[f]-P[f[0]];normal=np.cross(Q[1],Q[2]);normal/=np.linalg.norm(normal)
        planarity=max(planarity,float(np.max(np.abs(Q@normal))))
    if planarity>METRIC_TOL:return None,'face_planarity_residual'
    return dict(method='floating_point_screen_only',kernel_center=center.tolist(),kernel_margin=margin,
        orientation=sign,minimum_vertex_separation=sep,smallest_spatial_singular_value=float(s[-1]),
        face_planarity_residual=planarity,radial_degrees=degrees,minimum_ray_clearance=min(clearances)),None


def equivalent(D,other,permutations):
    return any(np.max(np.abs(D-other[np.ix_(p,p)]))<DEDUP_TOL for p in permutations)


def search(record,trials=64,seconds=5,seed=0,previous=None,output=None):
    start=time.monotonic();deadline=start+seconds;cid=record['candidate']['candidate_id'];M=Model(record)
    if not sphere_topology(M.faces):raise ValueError('not an oriented sphere')
    permutations=automorphisms(M.faces);version=numeric_version();fh=faces_hash(M.faces)
    previous=previous if previous and previous.get('numerical_fingerprint')==version and previous.get('input_faces_sha256')==fh else None
    matches=list(previous.get('realizations',[])) if previous else []
    prior_trials=previous.get('trials_total',0) if previous else 0
    distances=[squared_distances(np.array(x['coordinates'])) for x in matches]
    pool=[M.pack(np.array(x['coordinates'])) for x in matches]
    rng=np.random.default_rng(np.random.SeedSequence([int(cid[:16],16),seed,prior_trials]))
    stats=Counter();best=previous.get('best_metric_residual') if previous else None;done=0;started=0
    def snapshot(reason):
        return dict(schema='srp-numerical-result-v1',candidate_id=cid,input_faces_sha256=fh,numerical_fingerprint=version,
            status='numerical_matches_found' if matches else 'no_numerical_match_yet',reason=reason,
            search_complete=False,count_is_exact=False,exactly_verified=False,numerical_realizations_found=len(matches),
            equivalence='approximate distance matrices modulo face-complex automorphisms and all Euclidean isometries including reflection',
            metric_tolerance=METRIC_TOL,deduplication_tolerance=DEDUP_TOL,geometry_margin_tolerance=GEOMETRY_TOL,
            trials_total=prior_trials+started,trials_completed_this_run=done,seed=seed,seconds_this_run=time.monotonic()-start,
            best_metric_residual=best,stats_this_run=dict(stats),realizations=matches)
    def save(reason='running'):
        r=snapshot(reason)
        if output:atomic(output,r)
        return r
    def consider(P,error):
        D=squared_distances(P)
        if any(equivalent(D,Q,permutations) for Q in distances):stats['duplicate_match']+=1;return
        geometry,reason=screen(M.faces,P)
        if reason:stats[reason]+=1;return
        rid=hashlib.sha256(np.round(D,6).tobytes()).hexdigest()
        matches.append(dict(realization_id=rid,coordinates=P.tolist(),max_relative_squared_chord_residual=error,
            numerical_geometry=geometry,exactly_verified=False,count_is_exact=False))
        distances.append(D);stats['accepted_new']+=1;save()
    try:
        save()
        for i in range(trials):
            if time.monotonic()>=deadline:raise Budget
            started+=1;x0=M.start(rng,prior_trials+i,pool)
            def residual(x):
                if time.monotonic()>=deadline:raise Budget
                return M.residual(x)
            fit=least_squares(residual,x0,jac=M.jac,method='lm' if len(M.D)>=len(x0) else 'trf',ftol=1e-12,xtol=1e-12,gtol=1e-12,max_nfev=250)
            done+=1;error=float(np.max(np.abs(M.residual(fit.x))));best=error if best is None else min(best,error)
            if error>METRIC_TOL:stats['metric_not_converged']+=1;continue
            stats['metric_converged']+=1;P=M.unpack(fit.x)
            if len(pool)<24 and np.min(squared_distances(P)+np.eye(M.n)*1e9)>1e-8:pool.append(fit.x.copy())
            consider(P,error)
            # Local reflections of degree-three vertices preserve their three
            # incident prescribed distances; recheck ALL distances afterwards.
            for v,neighbors in enumerate(M.metric_neighbors):
                if time.monotonic()>=deadline:raise Budget
                if len(neighbors)!=3:continue
                a,b,c=P[neighbors];N=np.cross(b-a,c-a);nn=N@N
                if nn<1e-12:continue
                Q=P.copy();Q[v]-=2*N*np.dot(P[v]-a,N)/nn
                err=float(np.max(np.abs((squared_distances(Q)[tuple(M.pairs.T)]-M.D)/M.D)))
                if err<METRIC_TOL:consider(Q,err)
            if i%8==7:save()
        return save('trial_budget_reached')
    except Budget:return save('time_budget_reached')

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('model',type=Path);p.add_argument('--output',type=Path,required=True);p.add_argument('--seconds',type=float,default=5);p.add_argument('--trials',type=int,default=64);p.add_argument('--seed',type=int,default=0);a=p.parse_args()
    a.output.parent.mkdir(parents=True,exist_ok=True)
    previous=json.loads(a.output.read_text()) if a.output.exists() else None
    r=search(json.loads(a.model.read_text()),a.trials,a.seconds,a.seed,previous,a.output)
    print(json.dumps({k:r[k] for k in ['candidate_id','status','numerical_realizations_found','trials_completed_this_run','seconds_this_run','stats_this_run']}),flush=True)
