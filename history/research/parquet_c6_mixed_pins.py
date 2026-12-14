"""Close the two D4,D4,Mk,Mk belts outside the already exhausted Z stars."""
from fractions import Fraction
from flint import arb, arb_series, ctx
from parquet_c6_mixed_rims import OutsideArchive
from parquet_c6_anchored import REAL, SEED, _frames, first_disk, encode, trace, IncompatiblePanels, Invalid
from parquet_c6_quad_rims import OUT, save, read, rim_types, tuple_tree
from parquet_hp_outer import ball
from parquet_hp_window import boundary_transfer
from parquet_layer_links import known_rays, fold_id, dot
from parquet_gj_angle_checks import c,s,angle
from parquet_z_4444_transfer_check import derivative_factors


def growth(number):
    data=read(f'parquet-c6-grown-outside-Z-{number}.json.gz')
    st=OutsideArchive(read('parquet-c6-quad-angular.json.gz')['rings'][number-1])
    # Reflection sends input edge 5 to edge 3. The two intervening inverse
    # pairs return the input, so the reflection also fixes the fold value.
    assert st.group==((0,1),(3,-1)) and st.r[0]==st.r[1][::-1] and st.r[2]==st.r[3][::-1]
    k=st.r[4][1]
    w=(6,3,k)
    assert 2-sum(map(angle,w))<=angle(4)
    pin=-REAL(5).sqrt()/3
    folds=[]
    v=pin
    for f in st.r:
        v=boundary_transfer(6,f,v)
        folds.append(v)
    assert v==pin
    def hinges(values,c,s):
        out=[]
        for j,(a,b,d) in enumerate(st.r):
            out.extend(((c(6)*c(d)+s(6)*s(d)*values[j]-c(a)*c(b))/(s(a)*s(b)),
                        (c(6)*c(a)+s(6)*s(a)*values[j-1]-c(d)*c(b))/(s(d)*s(b))))
        return out
    h=hinges(folds,c,s)
    rays=known_rays(w,(fold_id(h[7]),fold_id(h[8])))
    assert dot(rays[0],rays[-1])==c(3)
    def differentiate(j,n):
        aa,bb=st.edges(Fraction(j,n)),st.edges(Fraction(j+1,n))
        ev=[v.union(z) for v,z in zip(aa,bb)]
        slopes=[];t=arb(1)
        for i,f in enumerate(st.r):
            u,v=ev[i-1],ev[i]
            top,bot=derivative_factors((6,f),u,v)
            t=-t*top/bot*((1-v*v)/(1-u*u)).sqrt()
            slopes.append(t)
        hs=hinges([arb_series([a,b],2) for a,b in zip(ev,slopes)],
                  lambda p:ball(c(p)),lambda p:ball(s(p)))
        a,b=hs[7:9]
        one=arb_series([1],2)
        ca,cb,cd=map(lambda p:ball(c(p)),w)
        sa,sb,sd=map(lambda p:ball(s(p)),w)
        g=ca*(cd*cb+sd*b*sb)+sa*a*(cd*sb-sd*b*cb)+sa*sd*((one-a*a)*(one-b*b)).sqrt()
        assert g[0]<1
        return g[1]
    inds=data['undecided'];n=data['maximum']
    assert list(range(inds[0],inds[-1]+1))==inds
    loc=(pin-st.lo)/(st.hi-st.lo)*n
    assert REAL.lt(inds[0],loc) and REAL.lt(loc,inds[-1]+1)
    layers=set();derivatives=[]
    for i in inds:
        slope=differentiate(i,n)
        derivatives.append(slope)
        for e,b in st.choices(i,n,True):
            assert (w,(7,8)) in rim_types(e,b)
            layers.add((e,b))
    assert all(v>0 for v in derivatives) or all(v<0 for v in derivatives)
    frames=_frames(st.r,tuple(map(fold_id,folds)),SEED)
    result={};proof=[]
    for e,b in sorted(layers):
        try:
            root=encode(first_disk(dict(edge_words=e,corner_words=b),frames,SEED))
        except (Invalid,IncompatiblePanels):
            proof.append(dict(edge_words=e,corner_words=b,incompatible=True));continue
        a,m,free=trace(root,False,100000)
        z,mm,ff=trace(root,True,100000)
        assert not a['pending'] and not z['pending'] and not free and not ff and m.keys()==mm.keys()
        result.update(m)
        proof.append(dict(edge_words=e,corner_words=b,forward=a,reverse=z,terminals=sorted(m)))
    return dict(number=number,pin='-sqrt(5)/3',degree=2,boxes=inds,denominator=n,
                derivatives=list(map(str,derivatives)),layers=proof,models=result)

if __name__=='__main__':
    import sys
    number=int(sys.argv[1])
    with ctx.workprec(224):ans=growth(number)
    save(OUT/f'parquet-c6-mixed-pin-{number}.json.gz',ans)
    print(number,len(ans['layers']),len(ans['models']),flush=True)
