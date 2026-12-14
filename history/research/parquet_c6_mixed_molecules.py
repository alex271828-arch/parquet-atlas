"""Pin and exhaust the two (33k,k33,3k3)^2 hexagon belts, for k=4,5."""
from fractions import Fraction
from flint import ctx
from parquet_c6_anchored import SEED, trace, encode, first_disk, fold_id
from parquet_c6_quad_rims import Station, rim_types, read
from parquet_c10_dimer_cycle import verify_partition
from parquet_gj_angle_checks import c, s
from parquet_hp_outer import ball
from parquet_hp_window import boundary_transfer
from parquet_mixed_chains import REAL
from parquet_sixty_single_quad_completion import _frames
from parquet_z_3344_paired_anchors import save
from parquet_z_trivalent_totals import OUT

COVER = 'parquet-c6-quad-grown-1024-4-6-103-104-106-107-112-124-141-145.json.gz'


def spoke_pair(k, basal, monomer, trig):
    # Hinges at the (3,3,k) tip, read from the triangular side. Basal
    # is the seed fold below its k-gon panel. Monomer is the seed fold
    # on the triangular panel beyond the neighboring corner k-gon.
    cf,sf = trig(6)
    ca,sa = trig(3)
    ck,sk = trig(k)
    return ((cf*ck+sf*sk*basal-ca*ca)/(sa*sa),
            (cf*ca+sf*sa*monomer-ca*ck)/(sa*sk))


def gap(k, u, v):
    a,b = c(3),s(3)
    d,e = c(k),s(k)
    return (a*a*d+b*(a*e*v+b*d*u)
            +b*e*((1-u*u).sqrt()*(1-v*v).sqrt()-a*u*v))


def positive_partials(k, u, v):
    a,b = ball(c(3)),ball(s(3))
    d,e = ball(c(k)),ball(s(k))
    su,sv = (1-u*u).sqrt(),(1-v*v).sqrt()
    return (b*b*d+b*e*(-u*sv/su-a*v),
            b*a*e+b*e*(-v*su/sv-a*u))


def solve(row, cover):
    ring = tuple(map(tuple, row['ring']))
    k = ring[0][-1]
    a,b = (3,3,k),(3,k,3)
    assert ring == (a,a[::-1],b)*2
    ks,ts=(k,)*k,(3,)*3
    layer = ((ks,ts,ts)*2, (ts,ts,ks)*2)
    station = Station(row)
    boxes, n = cover['undecided'], cover['maximum']
    verify_partition(list(cover['excluded']) + [(i,n) for i in boxes])
    assert boxes == list(range(min(boxes),max(boxes)+1))
    for i in boxes:
        assert set(station.choices(i,n,True)) <= {layer}
    endpoint = [station.edges(Fraction(i,n)) for i in (min(boxes),max(boxes)+1)]
    folds = [x.union(y) for x,y in zip(*endpoint)]
    lo, hi = (station.lo+(station.hi-station.lo)*i/n for i in (min(boxes),max(boxes)+1))
    assert [(w,ids) for w,ids in rim_types(*layer) if len(w)==3][:2] == [
        ((3,3,k),(3,4)), ((k,3,3),(5,6))]
    # D is the decreasing transfer on (33k); M on (3k3) is a decreasing
    # involution. Folds in cyclic order are D(x), x, M(x), D(M(x)), M(x), x.
    # Two gap derivatives have opposite signs since D(x),M(x) decrease and
    # D(M(x)),x increase. Both spoke cosines increase in their own argument.
    exact_trig=lambda j: (c(j),s(j))
    interval_trig=lambda j: (ball(c(j)),ball(s(j)))
    partials=[]
    for i,j in ((0,2),(3,1)):
        u,v = spoke_pair(k,folds[i],folds[j],interval_trig)
        du,dv=positive_partials(k,u,v)
        assert du>0 and dv>0
        partials.append((str(du),str(dv)))
    x = 1-4*((1-c(k))/2).sqrt()/REAL(3).sqrt()
    assert REAL.lt(lo,x) and REAL.lt(x,hi)
    assert boundary_transfer(6,b,x)==x
    y = boundary_transfer(6,a,x)
    assert boundary_transfer(6,a[::-1],y)==x
    assert gap(k,*spoke_pair(k,y,x,exact_trig))==c(6)
    # At a (3,3,k) tip the remaining sectors span at most 120 degrees:
    # with two sectors only 3+3 is permitted, and with one the maximum
    # is 6. Both gaps therefore have cosine >= -1/2, forcing this pin.
    fr=_frames(ring,tuple(map(fold_id,(y,x,x)*2)),SEED)
    panels,wedges=layer
    disk=encode(first_disk(dict(edge_words=panels,corner_words=wedges),fr,SEED))
    traces=[]
    for rev in (False,True):
        stats,models,free=trace(disk,rev,1000)
        assert not free and not models and not stats['pending']
        assert not stats['rerooted'] and not stats['inverse']
        traces.append(stats)
    return dict(belt=row['number'],panel=k,layer=layer,boxes=boxes,denominator=n,
                strictly_positive_gap_partials=partials,pin=float(ball(x)),traces=traces,
                closed=0)


if __name__=='__main__':
    rows=read('parquet-c6-quad-angular.json.gz')['rings']
    covers={r['number']:r for r in read(COVER)}
    with ctx.workprec(192):
        result=[solve(rows[i-1],covers[i]) for i in (112,141)]
    save(OUT/'parquet-c6-mixed-molecules.json.gz',result)
    print([(r['belt'],r['closed'],r['traces']) for r in result])
