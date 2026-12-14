"""Rule for the forced square or octagon cap at the unique common 120° fold."""
from flint import ctx
from parquet_c8_dimer_square import pin
from parquet_c8_dimer_square_pin import isolant
from parquet_c8_quad import REAL,c,s,angle,LABELS
from parquet_f_cap_witnesses import dot,sub,add
from parquet_hp_outer import ball
from parquet_z_3344_paired_anchors import save
from parquet_z_trivalent_totals import OUT

def verify():
    x,y=pin()
    xx,yy,_=isolant()
    assert x==xx and y==yy
    h=REAL(1)/2; zero=REAL(0)
    ref=lambda v:(-v[0],v[1],v[2])
    e=(REAL(1),zero,zero)
    H=h,s(3)*x,s(3)*(1-x*x).sqrt()
    L=s(8)*y,-c(8)*y,(1-y*y).sqrt()
    w=zero,-y,L[2]
    u=sub(L,H);p=sub(w,u)
    r=(c(8),s(8),zero)
    assert dot(w,w)==dot(u,u)==dot(p,p)==1 and dot(u,w)==h and dot(p,r)==c(6)
    # Both upper slants are Z, or both are T. A Z leaves at its upper
    # endpoint the base-parallel ray u. No admissible link can cover it.
    a,b=dot(u,ref(u)),dot(u,e)
    assert REAL.lt(a,c(5)) and REAL.lt(b,c(8))
    # Across each lower rectangle's top the successor ray at W is r
    # for Z and r+p for C6, by the planar turning law. At a triangle
    # station mixed neighbors would have to supply the identical ray.
    z6=add(r,p)
    assert dot(z6,z6)==1 and z6[0]!=ref(r)[0]
    assert dot(r,ref(r))==c(4)
    # At a trapezoid station test the ray of the upper rectangle e.
    assert REAL.lt(dot(e,z6),h) and REAL.gt(dot(e,z6),0)
    assert dot(e,r)==c(8)
    assert [n for n in LABELS if angle(n)<2-angle(6)-angle(4)-angle(3)]==[3]
    return dict(slant_trapezoid_gap_T=float(ball(a)),slant_trapezoid_gap_Z=float(ball(b)),
                mixed_horizontal_gap_T=float(ball(dot(z6,ref(r)))),
                horizontal_hexagon_gap_Z=float(ball(dot(e,z6))),
                forced_caps={'TTTT':'C4','ZZZZ':'C8'},mixed_bracelets=0)

if __name__=='__main__':
    with ctx.workprec(192):result=verify()
    save(OUT/'parquet-c8-quad-upper-cap.json',result)
    print(result)
