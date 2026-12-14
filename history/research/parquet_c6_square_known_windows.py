"""The two known fold windows on mixed square-dimer station bracelets."""
from fractions import Fraction
from itertools import product
from flint import ctx,arb
from parquet_c6_square_stations import get_station,states,join,BRACELETS
from parquet_c6_quad_rims import read,OUT,gap_possible
from parquet_c6_mixed_dimer_endpoint import Jet,hinges,chain,trig,ONE,ZERO
from parquet_layer_links import dot,cross
from parquet_mixed_chains import REAL
from parquet_hp_outer import ball
from parquet_octagon_33_rim import known_chain
from parquet_c6_pentagon_stations import menu,WILD
from parquet_z_3344_paired_anchors import save

def left_hinge(w,hs,cap):
    rr=chain(w,hs)
    u,v=rr[0],rr[-1];g=dot(u,v)
    p,ps=trig(3);q,_=trig(cap)
    den=ONE-g*g
    a,b=(p-g*q)/den,(q-g*p)/den
    mid=tuple(a*i+b*j for i,j in zip(u,v))
    h=((ONE-dot(mid,mid))/den).sqrt()
    ray=tuple(z+h*c for z,c in zip(mid,cross(u,v)))
    ca,sa=trig(w[0])
    return (dot(rr[1],ray)-ca*p)/(sa*ps)

def pin(n,cells,radicand):
    st=get_station()
    xstar=-REAL(radicand).sqrt()/3
    xmin,xmax=[st.lo+(st.hi-st.lo)*z/n for z in (min(cells),max(cells)+1)]
    assert REAL.lt(xmin,xstar) and REAL.lt(xstar,xmax)
    x=Jet(xstar,ball(xmin).union(ball(xmax)),arb(1))
    h,j,_=hinges(x)
    ds={}
    # At square6 the two 60-degree upper sectors have collapsed at the exact
    # root, so their square-root transfer has no bounded derivative. A single
    # 120-degree completion at L determines the three projections of the
    # outgoing cap ray instead. Its unit-length equation is smooth.
    if radicand==6:
        cf,sf=trig(6);ca,sa=trig(3)
        y=(h*sa*sa+ca*ca)/(sf*trig(4)[1])
        L=(sf*y,-cf*y,(ONE-y*y).sqrt())
        H=(ca,sa*x,sa*(ONE-x*x).sqrt())
        u=tuple(l-v for l,v in zip(L,H));r=(cf,sf,ZERO)
        wx=ca;wy=(cf+dot(u,r)-cf*wx)/sf;wz=(ca-wx*u[0]-wy*u[1])/u[2]
        residual=wx*wx+wy*wy+wz*wz-ONE
        assert residual.end==0 and not residual.slope.contains(0)
        fh=menu((3,6),(h.value,))
        assert fh is not WILD
        tt=[];gg=[]
        for a,fl,b,fr,single in fh:
            if single or (a,b)!=(3,3):continue
            rr=known_chain((4,3,3),(j.value,fl));g=dot(rr[0],rr[-1]);gg.append(g)
            tt.append((g-ca.value*ca.value)/(sa.value*sa.value))
        assert len(tt)==1
        assert all(not gg[0].overlaps(trig(i)[0].value) for i in (3,4,5))
        ds['Z']=(str(residual.slope),tt[0])
    for letter,cap in [] if radicand==6 else [('T',3),('Z',4)]:
        w,hs=((3,6),[h]) if letter=='Z' else ((3,3,3),[h,h])
        f=left_hinge(w,hs,cap)
        rr=chain((4,3,3),(j,f));g=dot(rr[0],rr[-1])
        assert g.end==trig(6)[0].end and not g.slope.contains(0)
        c3,s3=trig(3);t=(g-c3*c3)/(s3*s3)
        # A convex realization with a split uses two 3s: below 150
        # degrees only 3+3 fits. Single-sector candidates other than 6
        # are strictly separated from the gap cosine throughout the box.
        assert all(not g.value.overlaps(trig(i)[0].value) for i in (3,4,5))
        ds[letter]=(str(g.slope),t.value)
    for i in cells:
        tbl=states(i,n)
        for w in BRACELETS:
            for a,b,c in product(*(tbl[k] for k in w)):
                if not (join(a[3],b[2]) and join(b[3],c[2]) and join(c[3],a[2])):continue
                for letter,station in zip(w,(a,b,c)):
                    p,q=station[:2]
                    assert p and q and letter in ds
                    kk=3 if radicand==6 or letter=='T' else 4
                    assert (p.left_neighbor,p.left_sector,p.right_sector,p.right_neighbor)==(3,3,kk,kk)
                    assert (q.left_neighbor,q.left_sector,q.right_sector,q.right_neighbor)==(kk,kk,3,3)
    for _,t in ds.values():
        for a,b in ((3,6),(6,3),(6,6)):
            assert not gap_possible((a,b),(t,))
        for _,v in ds.values():
            assert not gap_possible((3,3,3),(t,v))
    return dict(cells=cells,denominator=n,root=f'-sqrt({radicand})/3',
                single_sector_equation_derivatives={k:v[0] for k,v in ds.items()},
                split_hinge_intervals={k:str(v[1]) for k,v in ds.items()})
def run():
    d=read('parquet-c6-square-stations-1048576.json.gz')
    n=d['maximum'];cells=[i for i,ks in d['kept']]
    r=[pin(n,[i for i in cells if i<20000],6),pin(n,[i for i in cells if 20000<i<200000],5)]
    assert set(cells)-{i for a in r for i in a['cells']}=={216163}
    return r
if __name__=='__main__':
    with ctx.workprec(192):out=run()
    save(OUT/'parquet-c6-square-known-windows.json',out)
    print(out)
