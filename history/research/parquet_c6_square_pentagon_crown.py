"""Lift a ZZZ three-pentagon crown to its actual next rim, one square at a time."""
from fractions import Fraction
from functools import cache
from itertools import product
from flint import ctx
from parquet_c6_square_stations import get_station,states
from parquet_c6_pentagon_stations import WILD,menu
from parquet_c6_quad_rims import LABELS,WORDS,ADJACENT,gap_possible,TRI,read,OUT
from parquet_z_3344_paired_anchors import save
from parquet_z_4444_continuous_cover import obligations
from parquet_layer_links import dot
from parquet_octagon_33_rim import known_chain
from parquet_hp_outer import spokes
from parquet_trivalent_ring import trig_ball

Z=(3,3,6,6)
@cache
def arcs(f,x,k,y,g):
    # The exposed path begins at the far apex of a pentagon and ends at
    # the corresponding apex of the next. The two endpoint sectors have
    # angle 5. The known hinges in each fan refer to indices in H below.
    words=[f[2:],x[1:],k[2:],y[1:],g[2:]]
    paths=[(5,)]+[v for v in words if v]+[(5,)]
    # Adjacent facets, including the pentagons, share exactly one spoke.
    # A path of one vertex (triangular edge panel) joins its two neighbors
    # at that vertex rather than contributing a separate boundary edge.
    p=[((5,),())];labels=[5];hinges=[]
    for j,v in enumerate(paths[1:-1],1):
        hinges.append(j-1);labels.append(v[0])
        if len(v)>1:
            p.append((tuple(labels),tuple(hinges)))
            p.extend(((a,),()) for a in v[1:-1])
            labels=[v[-1]];hinges=[]
    hinges.append(len(paths)-2);labels.append(5)
    p.extend(((tuple(labels),tuple(hinges)),((5,),())))
    return tuple(p)

def check(st,i,n,details=False):
    # If an upper cap can have a different type or if other flank sectors
    # occur, this special three-pentagon argument abstains.
    tbl=states(i,n)['Z']
    if not tbl:return False
    if any(p is None or (p.left_neighbor,p.left_sector,p.right_sector,p.right_neighbor)!=(3,3,5,5)
           or (q.left_neighbor,q.left_sector,q.right_sector,q.right_neighbor)!=(5,5,3,3)
           for p,q,_,_ in tbl):return True
    lo,hi=(st.edges(Fraction(j,n)) for j in (i,i+1))
    xx=lo[-1].union(hi[-1]);yy=lo[0].union(hi[0]);h,j=spokes(6,st.r[0],xx,yy)
    hs=trig_ball(3)[1]
    # The common spoke from the top of Z between upper C5 and slant panel F.
    gap=trig_ball(6)[0]*trig_ball(3)[0]+hs*hs*h
    mid=(gap-trig_ball(3)[0]*trig_ball(5)[0])/(hs*trig_ball(5)[1])
    opts=[]
    for p,q,l,r in tbl:
        for side in (p.left_fold,q.right_fold):
            lm=menu((4,3,3),(j,side))
            if lm is WILD:return True
            rg=known_chain((4,3,3),(j,side));rg=dot(rg[0],rg[-1])
            for a,ah,b,bh,single in lm:
                if ah>-yy:continue
                if a!=3 or b!=3 or single:return True
                extra=(rg-trig_ball(3)[0]**2)/(hs*hs)
                opts.append((bh,extra))
    seen=[]
    # All six flanks see the same local geometry, so take every pair. If
    # there is no admissible square between any two, the crown is empty.
    X=[w for w in WORDS if w[0]==3]
    for (d,e),(d1,e1) in product(opts,repeat=2):
        H=(mid,d,e,e1,d1,mid)
        local,edge,crown=obligations(H,words=WORDS,allowed=LABELS,adjacent=ADJACENT,gap_possible=gap_possible)
        for f,x,k,y,g in product((TRI,Z),X,(TRI,Z),X,(TRI,Z)):
            path=arcs(f,x,k,y,g)
            if not all(local(v)[2]!=() for v in path):continue
            if not all(edge(u,v) for u,v in zip(path,path[1:])):continue
            if not all(crown(u,v,w) for u,v,w in zip(path,path[1:],path[2:])):continue
            if not details:return True
            seen.append((f,x,k,y,g))
    return seen if details else False

def part(job):
    from parquet_c10_dimer_cycle import verify_partition
    ii,start,limit=job;st=get_station()
    todo=[(ii,start)];ex=[];kept=[]
    with ctx.workprec(192):
        while todo:
            i,n=todo.pop()
            if not check(st,i,n):ex.append((i,n))
            elif n==limit:kept.append(i)
            else:todo.extend(((2*i,2*n),(2*i+1,2*n)))
    return ex,kept

def run(limit,workers):
    from multiprocessing import Pool
    d=read('parquet-c6-square-stations-1048576.json.gz')
    jobs=[(i,n,limit) for i,n in d['deferred']]
    with Pool(workers,maxtasksperchild=40) as p:res=p.map(part,jobs,chunksize=2)
    exc=[v for a,_ in res for v in a];kept=sorted(v for _,b in res for v in b)
    assert sum(Fraction(1,n) for _,n in exc)+Fraction(len(kept),limit)==sum(Fraction(1,n) for _,n in d['deferred'])
    save(OUT/f'parquet-c6-square-pentagon-crown-{limit}.json.gz',dict(parent=d['deferred'],excluded=exc,kept=kept,maximum=limit))
    print(len(kept),kept[:8],kept[-8:])
if __name__=='__main__':
    import sys
    run(*map(int,sys.argv[1:]))
