"""Pin the flexible dimer belt by extending a triangular station by one face."""
from flint import ctx
from parquet_c8_quad import LABELS,D,c,s,REAL,domain
from parquet_c8_quad_dimer import options
from parquet_c8_anchored import trace
from parquet_c8_quad import SEED,fold_id,_frames,first_disk,encode
from parquet_rim10_search_topology import Invalid
from parquet_hp_outer import ball
from parquet_hp_window import boundary_transfer
from parquet_z_trivalent_totals import OUT
from parquet_z_3344_paired_anchors import save

def pins():
    h=REAL(1)/2
    lo,hi=domain(D[::-1])
    lo,hi=((s(8)*v-h*h)/s(3)**2 for v in (lo,hi))
    assert lo==-1 and REAL.lt(hi,0)
    found={}
    for station in ('TTT','TZT'):
        rows=[]
        for k in LABELS:
            # The missing gap is the actual face angle of the next polygon.
            if station=='TTT':
                g=(1-4*((1-c(k))/2).sqrt())/3
                assert 1-2*(REAL(1)/4-3*g/4)**2==c(k)
            else:
                g=(1+4*c(k))/3
                assert (3*g-1)/4==c(k)
            if REAL.lt(lo,g) and REAL.lt(g,hi):
                y=(s(3)**2*g+h*h)/s(8)
                x=boundary_transfer(8,D[::-1],y)
                assert boundary_transfer(8,D,x)==y
                low,high=domain(D)
                t=(x-low)/(high-low)
                for exponent in range(8,18):
                    n=2**exponent
                    i=int(float(ball(t))*n)
                    assert REAL.le(i,t*n) and REAL.le(t*n,i+1)
                    if not options(i,n):
                        break
                else:
                    stations=options(i,n)
                    assert set(stations)=={'TTT'}
                    ring=(D,D[::-1])*4
                    frames=_frames(ring,tuple(map(fold_id,(y,x)*4)),SEED)
                    T=(3,3,3)
                    fs=encode(first_disk(dict(edge_words=((4,)*4,T)*4,corner_words=(T,)*8),frames,SEED))
                    stats,m,free=trace(fs,False,5000)
                    check,mm,fr=trace(fs,True,5000)
                    assert not stats['pending'] and not check['pending'] and not free and not fr
                    assert m.keys()==mm.keys()
                    rows.append(dict(label=k,spoke_cosine=float(ball(g)),basal_cosine=float(ball(x)),
                                     remaining_station='TTT',box=[i,n],forward=stats,reverse=check,models=m))
                    continue
                rows.append(dict(label=k,spoke_cosine=float(ball(g)),basal_cosine=float(ball(x)),excluded_box=[i,n]))
        found[station]=rows
    assert [z['label'] for z in found['TTT']]==[5,6,8] and found['TZT']==[]
    return found

if __name__=='__main__':
    with ctx.workprec(192):result=pins()
    save(OUT/'parquet-c8-dimer-one-sector.json',result)
    print(result)
