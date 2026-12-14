"""All-quadrivalent C8 angular cycles and fixed-fold certificates for their M corners."""
from collections import Counter
from functools import cache
from itertools import combinations_with_replacement
from flint import ctx
from parquet_c20_belts import closed_rings, representatives, oriented_stars
from parquet_c10_quad import M,D
from parquet_gj_angle_checks import c,s,angle
from parquet_hp_window import quad_domain, transfer
from parquet_mixed_chains import REAL
from parquet_layer_belts import layer_word_domains
from parquet_layer_links import fold_id,fold_cosine,outer_link
from parquet_face_domains import get_catalogue
from parquet_z_trivalent import RETIRED
from parquet_z_trivalent_layers import restricted_gap
from parquet_octagon_layers import linked_assignments
from parquet_sixty_single_quad_completion import _frames, IncompatiblePanels
from parquet_sixty_33443_rim_screen import first_disk
from parquet_rim10_search_topology import Invalid,encode
from parquet_sixty_43343_interval import IntervalSurface
from parquet_z_trivalent_totals import OUT
from parquet_z_3344_paired_anchors import save
from parquet_c20_collar import code

SEED=(8,)*8
LABELS=(3,4,5,6,8)
Q=(3,3,3)
CAT=get_catalogue(RETIRED|{(k,)*k for k in (10,12,16,20)})
WORDS={(n,)*n for n in LABELS}|{w[i:]+w[:i] for w in ((3,3,6,6),(3,6,3,6)) for i in range(4)}
@cache
def domain(f):return quad_domain(8,f)
def belt_rings():
    fans=[f for f in oriented_stars(8,LABELS) if len(f)==3]
    def match(f,g):
        l,h=domain(f[::-1]); p,r=domain(g)
        return f[-1]==g[0] and REAL.lt(l,r) and REAL.lt(p,h)
    assert all(6 not in f for f in fans)
    return representatives(closed_rings({f:tuple(g for g in fans if match(f,g)) for f in fans},8))
def edge_folds(r,k,initial):
    x=initial
    xs=[None]*8
    for j in range(8):
        i=(k+j)%8
        lo,hi=domain(r[i])
        if not (REAL.lt(lo,x) and REAL.lt(x,hi)): return
        x=transfer(8,r[i],x)
        xs[i]=x
    if x==initial:return tuple(xs)
def spokes(f,x,y):
    a,b,k=f
    return ((c(8)*c(k)+s(8)*s(k)*y-c(a)*c(b))/(s(a)*s(b)),
            (c(8)*c(a)+s(8)*s(a)*x-c(k)*c(b))/(s(k)*s(b)))

def m_pins():
    e=REAL(1)/2-(1-c(8)).sqrt()
    x=(e-c(8)/2)/(s(8)*s(3))
    assert transfer(8,M,x)==x
    y=transfer(8,D,x)
    assert transfer(8,D[::-1],y)==x
    g,d=spokes(M,x,x)[0],spokes(D,x,y)[0]
    u,v=-g,-d;su=(1-u*u).sqrt();sv=(1-v*v).sqrt()
    assert REAL.lt(s(3)*g,c(8))                               # Basal Z impossible
    assert REAL.lt(1-2*s(3)**2*g*g,c(4))                     # MM triangular: must be single 5 at or below fixed dihedral
    assert REAL.lt(s(3)/2*(1-v)+s(3)*su*sv,c(3))              # MD with 6 impossible
    assert -s(3)/2*u*(1+v)+s(3)*su*sv==c(8)                   # MD with 3 forces symmetric dihedral
    # The side of an MM triangle under consideration has equal spoke fold g
    # at both ends, and its apex gap cosine is 1-2*s3^2*g^2.
    h=-((1-c(5))/(2*s(3)**2)).sqrt()
    # spoke output of M depends affinely on the basal input, and vice versa.
    t=(h*s(3)*s(4)+c(3)*c(4)-c(8)*c(3))/(s(8)*s(3))
    other=transfer(8,M,t)
    assert spokes(M,t,other)[1]==h and 1-2*s(3)**2*h*h==c(5)
    return x,t,other
@cache
def allowed(w,ids):
    return outer_link(w,tuple(map(fold_cosine,ids))) and restricted_gap(w,ids,frozenset(LABELS))
def fits(w,cosines):return allowed(w,tuple(map(fold_id,cosines)))

def pinned_layers(r,xs):
    idfolds=tuple(map(fold_id,xs))
    sf=tuple(spokes(f,xs[i-1],xs[i]) for i,f in enumerate(r))
    try:fr=_frames(r,idfolds,SEED)
    except IncompatiblePanels:return {},Counter({'incompatible_frames':1})
    panels,corners=layer_word_domains(r,CAT)
    types={};stats=Counter()
    for e,b in linked_assignments(r,panels,corners,sf,fits):
        stats['assignments']+=1
        try: fs=encode(first_disk(dict(edge_words=e,corner_words=b),fr,SEED));skin=IntervalSurface(fs)
        except (Invalid,IncompatiblePanels):
            stats['invalid']+=1;continue
        from parquet_z_skew_closures import traverse
        from parquet_c16_direct_caps import pivot
        from functools import partial
        from parquet_rim10_realization import certify_realization
        terminals,log=traverse(fs,False,IntervalSurface,pivot_rule=partial(pivot,words=WORDS))
        stats['visited']+=log['visited']
        for key,closed in terminals.items():
            if key in types:continue
            fs=[(f.ring,f.word) for f in closed]
            assert code(fs)==key
            verdict=certify_realization(closed)
            assert verdict['status'] in ('realized','infeasible')
            if verdict['status']=='realized':types[key]=dict(faces=fs,vertices=verdict['vertices'])
    return types,stats

def census():
    rings=belt_rings();x,t,other=m_pins()
    rows=[];models={}
    for r in rings:
        if r==(Q,)*8:
            assert edge_folds(r,0,REAL(0))
            continue
        k=next(j for j,f in enumerate(r) if f in (M,D))
        assert edge_folds(r,k,x)
        if M not in r:continue
        i=r.index(M)
        xs_set={tuple(map(fold_id,z)):z for v in (x,t,other) if (z:=edge_folds(r,i,v))}
        found=set(); stats=Counter()
        for xs in xs_set.values():
            group,n=pinned_layers(r,xs);stats.update(n)
            found.update(group);models.update(group)
        print(r,'pins',len(xs_set),'models',len(found),stats,flush=True)
        rows.append(dict(sectors=r,fixedfolds=len(xs_set),types=sorted(found),stats=stats))
    assert len(rings)==9 and len(rows)==7
    return dict(all_angular=rings,with_monomer=rows,models=models)
if __name__=='__main__':
    with ctx.workprec(192):ans=census()
    save(OUT/'parquet-c8-quad-monomers.json.gz',ans)
