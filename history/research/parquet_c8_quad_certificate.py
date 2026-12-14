"""Replay the nonuniform, entirely quadrivalent octagonal fold certificates."""
from flint import arb,ctx
from parquet_c8_quad_dimer import F,ends,options
from parquet_c8_quad_tzt import circles,root,supports,cos,sin
from parquet_c8_quad_horizontal import split_pair_possible
from parquet_f_cap_witnesses import sub,scale,cross
from parquet_c8_quad_fixed_windows import certify as fixed_windows
from parquet_c8_dimer_square_pin import isolant
from parquet_z_3344_paired_anchors import load,save
from parquet_z_trivalent_totals import OUT

N=524288
CENTER=range(26916,26922)

def station_modes(i):
    x,y=[a.union(b) for a,b in zip(ends(F(i,N)),ends(F(i+1,N)))]
    h=arb(1)/2
    H=h,sin(3)*x,sin(3)*root(1-x*x)
    L=sin(8)*y,-cos(8)*y,root(1-y*y)
    e=arb(1),arb(0),arb(0)
    u=sub(L,H)
    reflect=lambda v:(-v[0],v[1],v[2])
    ur=reflect(u)
    prev=scale(H,-1)
    # Both admissible stations require w_x=0 and w.u=1/2. Check that
    # only one of their two circle intersections supports either station.
    vectors=circles(e,u,arb(0),h)
    assert vectors is not None
    possible=[]
    for w in vectors:
        ttt=supports(cross(u,w),(prev,reflect(prev),ur)) and supports(cross(w,ur),(prev,reflect(prev),u))
        tzt=supports(cross(u,w),(prev,e)) and supports(cross(w,e),(prev,u))
        if ttt or tzt:possible.append(w)
    assert len(possible)==1
    for name,p,q,l,r in options(i,N,True):
        assert p is not None and q is not None and l and r
        lab=lambda v:(v.left_neighbor,v.left_sector,v.right_sector,v.right_neighbor)
        if name=='TTT':assert lab(p)==lab(q)==(3,3,3,3)
        else:assert name=='TZT' and lab(p)==(3,3,4,4) and lab(q)==(4,4,3,3)
        assert all((a,k) in {(6,'one'),(3,'two')} for a,_,k in l+r)
    assert not split_pair_possible(x,y)
    # A single 6 forces a common 120-degree gap. A strict split into two
    # 60-degree sectors would require less than 120 degrees at that gap.

def resolved_boxes():
    with ctx.workprec(192):
        singles=fixed_windows()
        for i in CENTER:station_modes(i)
        _,_,pin=isolant()
    return dict(fixed=[r['box'] for r in singles],common_pin=[[i,N] for i in CENTER],
                pin=pin['fold'])

if __name__=='__main__':
    result=resolved_boxes()
    save(OUT/'parquet-c8-quad-dimer-windows.json',result)
    print(result)
