"""Check the only two still-possible four-sector flank equalities on the punctured domain."""
from flint import ctx, arb
from parquet_c6_square_triangle_stations import box, Station, read, OUT, save,T,R
from parquet_c6_mixed_dimer_endpoint import Jet,ONE,chain,hinges,trig
from parquet_c10_dimer_cycle import verify_partition
from parquet_layer_links import dot,cross
from parquet_hp_outer import ball
from parquet_mixed_chains import REAL


def flank_gap(x,near):
    h,j,_=hinges(x)
    rays=chain((3,3,3),(h,h))
    u,v=rays[0],rays[-1]
    g=dot(u,v)
    a,sa=trig(near);b,sb=trig(3)
    den=ONE-g*g
    p,q=(a-g*b)/den,(b-g*a)/den
    mid=tuple(p*y+q*z for y,z in zip(u,v))
    ht=((ONE-dot(mid,mid))/den).sqrt()
    extra=tuple(y+ht*z for y,z in zip(mid,cross(u,v)))
    hleft=(dot(rays[1],extra)-b*a)/(sb*sa)
    rr=chain((4,3,near),(j,hleft))
    return dot(rr[0],rr[-1])


def run():
    d=read('parquet-c6-square-TTT-stations-4194304.json.gz')
    n=d['maximum'];kk=d['kept']
    verify_partition(d['excluded']+[(i,n) for i in kk])
    st=Station(read('parquet-c6-quad-angular.json.gz')['rings'][101])
    for j,rows in enumerate(st.rows):
        st.rows[j]=[z for z in rows if z[0]==z[2]==T and z[1]==(T if j%2 else R)]
    removed=set()
    for j in kk:
        assert not box(st,j,n,omit_singles=removed)
    assert removed=={(3,3,3,6),(4,3,4,5)}
    pin=-REAL(5).sqrt()/3
    lo,hi=[st.lo+(st.hi-st.lo)*i/n for i in (min(kk),max(kk)+1)]
    assert REAL.lt(lo,pin) and REAL.lt(pin,hi)
    xx=Jet(pin,ball(lo).union(ball(hi)),arb(1))
    slopes={}
    for near,other,flank,extra in sorted(removed):
        gap=flank_gap(xx,near)-trig(extra)[0]
        assert gap.end==0 and gap.slope>0
        slopes[f'{near}{other}-{flank}-{extra}']=str(gap.slope)
    return dict(belt=102,panels='RTRTRT',corner_faces='TTTTTT',
                two_sector_tip_cells=kk,denominator=n,flank_equations=sorted(removed),
                unique_remaining_fold='Div(Neg(Sqrt(5)), 3)',gap_derivatives=slopes)


if __name__=='__main__':
    with ctx.workprec(224): result=run()
    save(OUT/'parquet-c6-square-TTT-pin.json',result)
    print(result,flush=True)
