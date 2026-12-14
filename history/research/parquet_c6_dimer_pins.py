"""Close the two uniform dimer belts at a specified algebraic fold."""
from collections import Counter
from flint import ctx
from parquet_c6_mixed_rims import OutsideArchive
from parquet_c6_anchored import REAL, SEED, _frames, first_disk, encode, trace, IncompatiblePanels, Invalid
from parquet_c6_quad_rims import OUT, save, read
from parquet_hp_outer import ball
from parquet_hp_window import boundary_transfer
from parquet_layer_links import fold_id
from parquet_rim10_realization import exact_expression
from parquet_sixty_q27_exact_read import read_exact
from parquet_gj_angle_checks import c,s

PINS={'square6':(102,'Div(Neg(Sqrt(6)), 3)'),'square5':(102,'Div(Neg(Sqrt(5)), 3)'),
      'square-flank':(102,'Div(Sub(1,Sqrt(10)),3)'),
      'pentagon-flank':(128,'PolynomialRootNearest(List(5,20,-74,-60,45), Decimal("-0.8973620564"))'),
      'pentagon':(128,'PolynomialRootNearest(List(-1, 6, -7, -6, 9), Decimal("-0.968760"))')}


def run(tag):
    if tag in PINS:
        number,expression=PINS[tag]
        x=read_exact(expression)
    else:
        side,label=map(int,tag.split('-'))
        number={4:102,5:128}[side]
        # The opposite root has positive spoke cosine and lies outside
        # this link. Use the original (unsquared) gap after inversion.
        h=(1-4*((1-c(label))/2).sqrt())/3
        y=(s(3)**2*h+c(3)**2-c(6)*c(side))/(s(6)*s(side))
        from parquet_hp_window import quad_domain
        back=(side,3,3)
        lo,hi=quad_domain(6,back)
        if not (REAL.lt(lo,y) and REAL.lt(y,hi)):
            return dict(belt=number,apex=label,empty_domain=True,layers=[],free={},models={})
        x=boundary_transfer(6,back,y)
        assert 1-2*((1-3*h)/4)**2==c(label)
        expression=exact_expression(x)
    st=OutsideArchive(read('parquet-c6-quad-angular.json.gz')['rings'][number-1])
    y=boundary_transfer(6,st.r[0],x)
    assert REAL.lt(st.lo,x) and REAL.lt(x,st.hi) and boundary_transfer(6,st.r[1],y)==x
    if tag in ('pentagon-flank','square-flank'):
        from parquet_hp_window import quad_domain
        side=st.r[0][-1]
        if side==5:
            from parquet_c6_pentagon_upper import test
            data=read('parquet-c6-pentagon-upper-67108864.json.gz')
            assert all(not test(st,i,data['maximum'],omit_six_flank=True) for i in data['kept'])
        else:
            from parquet_c6_square_stations import states, horizontal
            from parquet_c6_pentagon_stations import menu,WILD
            from parquet_c6_quad_rims import spokes
            from fractions import Fraction
            i,n=216163,1048576
            la,ra=(st.edges(Fraction(j,n)) for j in (i,i+1))
            aa=[a.union(b) for a,b in zip(la,ra)]
            hh,pp=spokes(6,st.r[0],aa[-1],aa[0])
            zz=states(i,n)['Z']
            assert zz
            for one,two,l,r in zz:
                assert (one.left_neighbor,one.left_sector,one.right_sector)==(6,3,4)
                opts=menu((4,3,6),(pp,one.left_fold))
                assert opts is not WILD and opts and all(z[0]==3 and z[4] for z in opts)
        # Both spokes are affine with positive slopes in y and x, respectively.
        # y decreases with x. The two decreasing four-link transfers below
        # therefore vary in opposite directions wherever both are physical.
        h=(c(6)*c(side)+s(6)*s(side)*y-c(3)**2)/s(3)**2
        p=(c(6)*c(3)+s(6)*s(3)*x-c(side)*c(3))/(s(side)*s(3))
        for f,v in (((6,side,3),h),((side,3,6),p)):
            a,b=quad_domain(3,f)
            assert REAL.lt(a,v) and REAL.lt(v,b)
        assert boundary_transfer(3,(6,side,3),h)==boundary_transfer(3,(side,3,6),p)
    folds=(y,x)*3
    frames=_frames(st.r,tuple(map(fold_id,folds)),SEED)
    n=2**26
    normalized=n*(x-st.lo)/(st.hi-st.lo)
    i=int(float(ball(normalized)))
    assert REAL.le(i,normalized) and REAL.le(normalized,i+1)
    layers=st.choices(i,n,True)
    result={};proof=[];leaves={}
    for j,(e,b) in enumerate(layers):
        try:
            root=encode(first_disk(dict(edge_words=e,corner_words=b),frames,SEED))
        except (Invalid,IncompatiblePanels):
            proof.append(dict(edge_words=e,corner_words=b,incompatible=True));continue
        a,m,free=trace(root,False,40000)
        z,mm,ff=trace(root,True,40000)
        assert not a['pending'] and not z['pending'] and bool(free)==bool(ff) and m.keys()==mm.keys()
        if free:leaves[j]=free
        result.update(m)
        proof.append(dict(edge_words=e,corner_words=b,forward=a,reverse=z,terminals=sorted(m)))
    return dict(belt=number,fold=expression,cell=i,denominator=n,layers=proof,free=leaves,models=result)

if __name__=='__main__':
    import sys
    tag=sys.argv[1]
    with ctx.workprec(224):d=run(tag)
    save(OUT/f'parquet-c6-dimer-pin-{tag}.json.gz',d)
    print(tag,len(d['layers']),len(d['free']),Counter(m['status'] for m in d['models'].values()))
