"""Look for two independently placeable one-parameter patches with a common moving metric."""
import argparse, json, sys
from collections import Counter, defaultdict
from itertools import combinations
from pathlib import Path
from time import monotonic
from hashlib import sha256

BASE=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(BASE/'c50-pyramid-folds'/'structure'))
from virtual import mask,labels,transfers,add_bars,enlarge

def scan(faces):
    V=sorted(set().union(*faces));full=mask(V);panels=list(map(mask,faces));steps=transfers(faces)
    adj=[0]*(max(V)+1)
    hinges=defaultdict(list)
    for f in faces:
        add_bars(adj,f)
        for a,b in zip(f,f[1:]+f[:1]):
            hinges[tuple(sorted((a,b)))].append(f)
    def cliques(nb):
        out=[]
        for a in V:
            for b in labels(nb[a]>>(a+1)):
                b+=a+1
                for c in labels((nb[a]&nb[b])>>(b+1)):
                    out.append(mask((a,b,c+b+1)))
        return out
    base_seeds=cliques(adj);rigids={enlarge(s,adj,panels,steps,full)[0] for s in base_seeds}
    fixed=set()
    for body in rigids:
        fixed.update(combinations(sorted(labels(body)),2))
    def one(param,extras):
        nb=adj[:]
        for a,b in extras:nb[a]|=1<<b;nb[b]|=1<<a
        # A component computed without ever using the one parameter is fixed.
        starts=cliques(nb);ks={enlarge(s,nb,panels,steps,full)[0] for s in starts}
        return [(param,k) for k in ks if not any(k&~r==0 for r in rigids)]
    results=[];counts=Counter()
    for e,f in hinges.items():
        if len(f)!=2:raise ValueError('Expected closed edge-manifold')
        extras=set(combinations(sorted(set(f[0]+f[1])),2))-fixed
        results+=one(('physical',*e),extras)
    for a,b in combinations(V,2):
        if (a,b) not in fixed:
            results+=one(('distance',a,b),[(a,b)])
    table=defaultdict(set)
    for p,k in results:table[k].add(p)
    stat=Counter();best=[];two=[];onechord=0
    for (s,pa),(t,pb) in combinations(table.items(),2):
        intersection=s&t
        if intersection.bit_count()<2:continue
        moving=set(combinations(sorted(labels(intersection)),2))-fixed
        if not moving:continue
        stat[len(moving)]+=1
        record=dict(a=list(labels(s)),b=list(labels(t)),common_moving_chords=sorted(moving),
                    parameters_a=sorted(pa),parameters_b=sorted(pb))
        if len(moving)>=2:two.append(record)
        if len(moving)>=1:best.append((len(moving),intersection.bit_count(),record))
    # With >=3 shared, noncollinear vertices, the relative motion is determined
    # up to reflection. With 2, 1, or 0 anchors it has 1, 3, or 6 freedoms.
    # Surplus bars are only candidates until proper dependence is tested.
    docking=[];dock_stat=Counter();strong=Counter()
    for (s,pa),(t,pb) in combinations(table.items(),2):
        a=s&~t;b=t&~s;m=s&t;n=m.bit_count()
        if not a or not b:continue
        chord=set(combinations(sorted(labels(m)),2))-fixed
        bars=[(i,j) for i in labels(a) for j in labels(b) if ((adj[i]>>j)&1)]
        f=6 if n==0 else 3 if n==1 else 1 if n==2 else 0
        residual=len(chord)+len(bars)-f
        dock_stat[(n,residual)]+=1
        if residual>=1:
            strong[residual]+=1
            docking.append(dict(a=sorted(labels(s)),b=sorted(labels(t)),anchors=sorted(labels(m)),shared_unknown=sorted(chord),bars=bars,
                   count=residual,parameters_a=sorted(pa),parameters_b=sorted(pb)))
    docking.sort(key=lambda q:(q['count'],len(q['a'])+len(q['b'])),reverse=True)
    best.sort(key=lambda r:r[:2],reverse=True)
    return dict(physical_hinges=len(hinges),nonedges=len(set(combinations(V,2))-fixed),
                rigid_components=len(rigids),biggest_rigid=max(r.bit_count() for r in rigids),
                patch_shapes=len(table),max_one_parameter_size=max((r.bit_count() for r in table),default=0),
                overlaps=dict(stat),docking_surplus=dict(strong),docking_candidates=docking,two_chord_overlaps=two,examples=[r[-1] for r in best[:3]],
                larger_patches=[dict(vertices=list(labels(k)),parameters=sorted(params)) for k,params in table.items() if k.bit_count()>=8])
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--faces',type=Path,required=True);p.add_argument('--out',type=Path,required=True);a=p.parse_args()
    t=monotonic();raw=a.faces.read_bytes();r=scan(json.loads(raw)['faces']);r.update(seconds=monotonic()-t,sha256=sha256(raw).hexdigest(),scope='Optimistic structural scan with three-sphere, regular-panel and proper alternating-star transfers. Singularities may make placements non-finite. Two chord matches require independence testing.')
    a.out.write_text(json.dumps(r,indent=2));print({k:v for k,v in r.items() if k not in ['two_chord_overlaps','examples','larger_patches','docking_candidates']})
