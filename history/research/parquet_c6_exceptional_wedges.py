"""Pin and grow every pure C4/C5 dimer belt having a nontriangular corner panel."""
from collections import Counter
from flint import ctx
from parquet_c6_anchored import SEED,trace,first_disk,encode
from parquet_c6_quad_rims import Station,TRI,read,OUT
from parquet_gj_angle_checks import c,s
from parquet_hp_outer import ball
from parquet_hp_window import transfer,quad_domain
from parquet_layer_links import fold_id,angle
from parquet_mixed_chains import REAL
from parquet_sixty_single_quad_completion import _frames,IncompatiblePanels
from parquet_rim10_search_topology import Invalid
from parquet_z_3344_paired_anchors import save

def solve(n):
    row=read('parquet-c6-quad-angular.json.gz')['rings'][n-1]
    st=Station(row);r=st.r;d=r[0];k=d[2]
    assert r==(d,d[::-1])*3 and d==(3,3,k) and k in (4,5)
    # At the corner-panel end on C_k, a 6 there would leave at most
    # 120 degrees for the missing arc. Its cosine increases with x and
    # tends to -1/2 only at the (excluded) upper endpoint.
    cf,sf=c(6),s(6); ca,sa=c(3),s(3); ck,sk=c(k),s(k)
    rise=lambda x:(cf*ca+sf*sa*x-ck*ca)/(sk*sa)
    assert ck*cf+sk*sf*rise(st.hi)==c(6) and REAL.gt(sf,0)
    left=2-angle(6)-angle(k)
    assert [a for a in (3,4,5,6) if angle(a)<left]==[3,4,5,6]
    assert [(a,b) for a in (3,4,5,6) for b in (3,4,5,6) if angle(a)+angle(b)<left]==[(3,3)]
    # The other end of each non-T corner panel must now carry 6.
    # Both controlling (triangle-side) spoke cosines of that station equal g.
    # A Z base has far labels 6: the (6,6)-gap cosine is (1+3g)/4.
    # For a T base with one or two 6's the gap is (5-9g^2)/8,
    # or 1-(1+3g)^2/8, respectively. In the last case coincidence is forced.
    def hinge(y):return (cf*ck+sf*sk*y-ca*ca)/(sa*sa)
    yl,yh=quad_domain(6,d[::-1])
    gl,gh=hinge(yl),hinge(yh)
    assert REAL.lt(gl,gh) and REAL.le(gh,0)
    pp=[(f'Z{a}',(4*c(a)-1)/3) for a in (3,4,5)]
    pp.extend((f'T{a}',-((5-8*c(a))/9).sqrt()) for a in (3,4,5))
    pp.append(('double6',-REAL(1)/3))
    groups={}
    for tag,g in pp:
        if REAL.lt(gl,g) and REAL.lt(g,gh):
            groups.setdefault(fold_id(g),(g,[]))[1].append(tag)
    assert len(groups)==3
    rows=[];models={}
    for g,tags in groups.values():
        y=(g*sa*sa+ca*ca-cf*ck)/(sf*sk)
        x=transfer(6,d[::-1],y)
        assert transfer(6,d,x)==y
        xs=(y,x)*3
        layers=[(e,b) for e,b in st.choices_at(tuple(map(ball,xs)),True) if any(w!=TRI for w in b)]
        found={};stats=Counter();deferred=[]
        for i,(e,b) in enumerate(layers):
            try:
                fr=_frames(r,tuple(map(fold_id,xs)),SEED)
                fs=encode(first_disk(dict(edge_words=e,corner_words=b),fr,SEED))
            except (Invalid,IncompatiblePanels):
                stats['incompatible']+=1;continue
            totals,hits,free=trace(fs,False,1000)
            stats.update(totals);found.update(hits)
            if free or totals['pending']:deferred.append(i)
        models.update(found)
        rows.append(dict(pin=tags,spoke=float(ball(g)),seed=float(ball(x)),layers=layers,stats=stats,closed=sorted(found),deferred=deferred))
        print(n,tags,len(layers),stats,'free layers',deferred,flush=True)
    return dict(belt=n,rows=rows,models=models)

if __name__=='__main__':
    import sys
    with ctx.workprec(192):
        i=int(sys.argv[1]);out=solve(i)
        save(OUT/f'parquet-c6-exceptional-wedges-{i}.json.gz',out)
