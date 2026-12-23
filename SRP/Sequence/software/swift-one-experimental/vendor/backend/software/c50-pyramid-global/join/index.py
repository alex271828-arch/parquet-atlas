"""Conservative pixel index of a saved whole-body chart. A touched pixel is open."""
from hashlib import sha256
import json
from pathlib import Path
import numpy as np

def digest(raw):return sha256(raw).hexdigest()

def load_index(old, n):
    manifest=json.loads((old/'cover/run.json').read_bytes())
    plan=json.loads((old/'plan.json').read_bytes())
    if manifest['plan_sha256']!=digest((old/'plan.json').read_bytes()):raise ValueError('Source plan changed')
    if not manifest['reflection_equivalence'] or manifest['source_scope']!='Properly embedded whole bodies represented on the two fold circles':raise ValueError('Unsupported source scope')
    if sorted((p['source_chart'],*p['source_quadrant']) for p in manifest['parts'])!=[(c,1,y) for c in range(4) for y in (0,1)]:raise ValueError('Missing source shard')
    difference=np.zeros((4,n+1,n+1),np.int32);total=0
    for part in manifest['parts']:
        c=part['source_chart'];qx,qy=part['source_quadrant']
        path=old/'cover'/f'c{c}-q{qx}{qy}'/part['frontier']
        if digest(path.read_bytes())!=part['frontier_sha256']:raise ValueError('Corrupt source frontier')
        if part['key']!=manifest['parameter_model_key'] or part['known_root_boxes']!=0:raise ValueError('Unsupported source ledger')
        if not part['pending']:continue
        cols=np.loadtxt(path,dtype=np.int64,usecols=(0,1,2,3),ndmin=2)
        if len(cols)!=part['pending'] or np.any(cols[:,0]!=c):raise ValueError('Incomplete source shard')
        total+=len(cols);lev=cols[:,1]
        if not np.all((lev>=1)&(lev<=45)):raise ValueError('Unsupported source depth')
        den=1<<lev
        def endpoint(col):
            a=2*col-den;b=a+2
            lo=np.where(a*b<0,0,np.minimum(abs(a),abs(b))) if lev.max()<=30 else np.where((a<0)&(b>0),0,np.minimum(abs(a),abs(b)))
            hi=np.maximum(abs(a),abs(b))
            # Include pixels on both sides of each exact endpoint.
            return np.maximum(0,(n*lo-1)//den),np.minimum(n-1,n*hi//den)
        xl,xh=endpoint(cols[:,2]);yl,yh=endpoint(cols[:,3])
        for x,y,v in [(xl,yl,1),(xh+1,yl,-1),(xl,yh+1,-1),(xh+1,yh+1,1)]:
            np.add.at(difference[c],(x,y),v)
    if total!=manifest['pending']:raise ValueError('Frontier count mismatch')
    mask=difference[:,:n,:n].cumsum(1).cumsum(2)>0
    ps=np.zeros((4,n+1,n+1),np.int32);ps[:,1:,1:]=mask.cumsum(1).cumsum(2)
    return ps,{'n':n,'pixel_counts':mask.sum(axis=(1,2)).tolist(),'old_frontier_rectangles':total,'source_manifest_sha256':digest((old/'cover/run.json').read_bytes())},plan

def windows(lo,hi,n):
    # Clip a particular sign of the cosine to [0,1]. t=|sin(theta)/(1+|cos(theta)|)|.
    feasible=(lo<=hi)&(hi>=0)&(lo<=1)
    lower=np.maximum(0,np.minimum(1,lo));upper=np.maximum(0,np.minimum(1,hi))
    def sqrt_ratio(a,low):
        dir=-np.inf if low else np.inf
        num=np.maximum(0,np.nextafter(1-a,dir))
        den=np.nextafter(1+a,-dir)
        quo=np.maximum(0,np.nextafter(num/den,dir))
        return np.nextafter(np.sqrt(quo),dir)
    return feasible,np.clip(np.floor(np.nextafter(n*sqrt_ratio(upper,True),-np.inf)),0,n-1).astype(int),np.clip(np.floor(np.nextafter(n*sqrt_ratio(lower,False),np.inf)),0,n-1).astype(int)

def hits(ps,boxes):
    n=ps.shape[1]-1
    answer=np.zeros(boxes.shape[:-1],bool)
    for c in range(4):
        vx,x,X=windows(*(boxes[...,:2].transpose(2,0,1) if not(c&1) else -boxes[...,:2][...,::-1].transpose(2,0,1)),n)
        vy,y,Y=windows(*(boxes[...,2:].transpose(2,0,1) if not(c&2) else -boxes[...,2:][...,::-1].transpose(2,0,1)),n)
        m=ps[c]
        answer|=vx&vy&((m[X+1,Y+1]-m[x,Y+1]-m[X+1,y]+m[x,y])>0)
    return answer
