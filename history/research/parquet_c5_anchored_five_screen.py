"""First-layer and next-spoke interval obstruction for the fixed C5 five-links."""
from functools import cache
from itertools import product
from concurrent.futures import ProcessPoolExecutor
from flint import ctx
from parquet_c5_anchored import N,OUT,BUDGET,WORDS,LABELS,load,save
from parquet_c5_anchored_five import routes,route_val
from parquet_c5_anchored_five_layers import orbit
from parquet_belt_symmetry import belt_symmetries
from parquet_c5_five_rims import tip_hinges
from parquet_c6_quad_rims import obligations,gap_possible
from parquet_mixed_chains import tri_cos
from parquet_hp_outer import spokes
T=(3,)*3
def check(r):
    e={i:route_val(a)[0] for i,a in routes(r).items()}
    hs=[];ds=[];slots=[]
    for i,f in enumerate(r):
        l,h=e[(i-1)%5],e[i]
        F=(tri_cos(*f,5,False),) if len(f)==2 else (spokes(5,f,l,h) if len(f)==3 else tip_hinges(l,h))
        assert F is not None and len(F)==len(f)-1
        hs+=F
        for j,k in enumerate(f[1:-1]):
            ds.append(BUDGET.corner_words(k));slots.append((i,j))
        ds.append(BUDGET.edge_words(f[-1],r[(i+1)%5][0]));slots.append((i,-1))
    hs=tuple(hs);n=len(hs); g=belt_symmetries((5,)*5,r)
    local,edge,crown=obligations(hs,words=tuple(WORDS),allowed=LABELS,adjacent={w[:2] for w in WORDS},gap_possible=gap_possible)
    @cache
    def ends(i,w):
        if slots[i][1]<0:return w[-1],w[2],tuple(((t,),()) for t in w[-2:2:-1])
        return w[1],w[-1],tuple(((t,),()) for t in w[2:-1])
    @cache
    def rim(i,j,a,b):
        steps=(j-i)%n or n
        return ((a,)+(3,)*(steps-1)+(b,),tuple((i+k)%n for k in range(1,steps+1)))
    def ok(path):
        if not all(local(v)[2]!=() for v in path):return False
        if not all(edge(a,b) for a,b in zip(path,path[1:])):return False
        return all(crown(a,b,c) for a,b,c in zip(path,path[1:],path[2:]))
    surviving=set()
    for w in product(*ds):
        active=[i for i,t in enumerate(w) if slots[i][1]>=0 or t!=T]
        assert active
        p=[]
        for i,j in zip(active,active[1:]+active[:1]):
            _,a,mid=ends(i,w[i]);b,_,_=ends(j,w[j])
            v=rim(i,j,a,b)
            if local(v)[2]==():break
            p.extend((*mid,v))
        else:
            if not ok(p+p[:2]):continue
            ee=[None]*5;cc=[[] for _ in r]
            for (i,j),z in zip(slots,w):
                if j<0:ee[i]=z
                else:cc[i].append(z)
            surviving.add(min(orbit((tuple(ee),tuple(map(tuple,cc))),g)))
    return sorted(surviving)

def worker(job):
    i,r=job
    with ctx.workprec(192):
        data=check(tuple(map(tuple,r)))
    print(i,len(data),flush=True);return dict(id=i,layers=data)
if __name__=='__main__':
    rings=load(OUT/'parquet-c5-anchored-five-fixed.json.gz')['groups']['strict_fixed']
    with ProcessPoolExecutor(3) as pool:rows=list(pool.map(worker,enumerate(rings,1)))
    save(OUT/'parquet-c5-anchored-five-screen.json.gz',rows)
