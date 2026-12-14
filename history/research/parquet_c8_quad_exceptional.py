"""All-dimer C8 with a trapezoidal corner-only face, including its isolated hinges."""
from collections import Counter
from flint import ctx
from parquet_c8_quad import D, SEED, LABELS, CAT, fits, edge_folds, spokes, domain
from parquet_gj_angle_checks import angle,c,s
from parquet_mixed_chains import REAL
from parquet_hp_window import transfer
from parquet_layer_belts import layer_word_domains
from parquet_layer_links import dot,fold_id
from parquet_octagon_layers import linked_assignments
from parquet_hendecagon_outer import triangle_ray
from parquet_z_3344_paired_anchors import save
from parquet_z_trivalent_totals import OUT
from parquet_z_4444_continuous_cover import obligations
from parquet_hp_outer import ball,spokes as interval_spokes
from parquet_c10_dimer_rim import groups
from parquet_c8_anchored import trace
from parquet_sixty_single_quad_completion import _frames,IncompatiblePanels
from parquet_sixty_33443_rim_screen import first_disk
from parquet_rim10_search_topology import encode, Invalid
from parquet_octagon_layers import orbit
from parquet_belt_symmetry import belt_symmetries

def root_hinges():
    h=REAL(1)/2;ss=s(3)
    yl,yh=domain(D[::-1])
    lo,hi=[(s(8)*y-h*h)/(ss*ss) for y in (yl,yh)]
    assert lo==-1 and REAL.lt(hi,-REAL(63)/100)
    # At a basal Z the known obtuse and corner-only obtuse sectors allow at
    # most one closing face. Their ray cosine is h²+s3²*g.
    assert [n for n in LABELS if angle(n)<2-2*angle(6) and REAL.lt(h*h+ss*ss*lo,c(n)) and REAL.lt(c(n),h*h+ss*ss*hi)]==[5]
    # At a T with both obtuse far labels closure without adding any sector
    # would require identical rays. Their transverse components have strict
    # opposite signs because -1/4-3g/4>0 on the full interval.
    assert REAL.gt(-h*h-ss*ss*hi,0)
    # A single obtuse far label leaves strictly less than 120 degrees.
    # Its squared outer chord is 3/4+9g²/4, strictly above the C3 chord.
    low_chord=ss**2+9*hi**2/4
    assert [n for n in LABELS if angle(n)<2-2*angle(3)-angle(6) and REAL.gt(2-2*c(n),low_chord) and REAL.lt(2-2*c(n),ss**2+9*lo**2/4)]==[4,5]
    roots={'Z5':(c(5)-h*h)/(ss*ss)}
    for n in (4,5):
        g=-((5-8*c(n))/9).sqrt()
        assert dot(triangle_ray(6,g,1,True),triangle_ray(3,g,-1,True))==c(n)
        roots[f'T{n}']=g
    assert roots['Z5']==roots['T4'] and roots['Z5']!=roots['T5']
    return {'Z5=T4':roots['Z5'],'T5':roots['T5']}

def paths(g):
    y=(s(3)**2*g+c(3)**2)/s(8)
    x=transfer(8,D[::-1],y)
    r=(D,D[::-1])*4
    xs=edge_folds(r,0,x)
    assert xs==(y,x)*4 and spokes(D,x,y)[0]==g
    # Each short segment includes the upper vertices of two adjacent
    # rectangles and the tip(s) of an intervening triangle or trapezoid.
    herim=interval_spokes(8,D,ball(x),ball(y))
    hs=(herim[1],herim[0],herim[0],herim[1])
    _,_,crown=obligations(hs)
    good={}
    for name,rim in groups():
        if 'Z' not in (name[0],name[-1]): continue
        good[name]=all(crown(l,v,r) for l,v,r in zip(rim,rim[1:],rim[2:]))
    return r,xs,good

def run():
    models={};rows={}
    for name,g in root_hinges().items():
        r,xs,goods=paths(g)
        stats=Counter()
        if any(goods.values()):
            panels,corners=layer_word_domains(r,CAT)
            sf=tuple(spokes(f,xs[i-1],xs[i]) for i,f in enumerate(r))
            sym=belt_symmetries(SEED,r)
            seen=set()
            frames=None
            for e,b in linked_assignments(r,panels,corners,sf,fits):
                if all(w==(3,3,3) for w in b):continue
                # An exceptional station has a corner-only Z at one or both
                # ends. A TTT or TZT station may occur elsewhere in its ring.
                def symbol(w):return 'T' if w==(3,3,3) else 'Z'
                stations=[symbol(b[i])+symbol(f)+symbol(b[(i+1)%8])
                          for i,f in enumerate(e) if f[0]==3]
                if any(not goods.get(st,True) for st in stations):continue
                stats['oriented_linked']+=1
                key=min(orbit((e,b),sym))
                if key in seen:continue
                seen.add(key)
                stats['up_to_symmetry']+=1
                try:
                    if frames is None:frames=_frames(r,tuple(map(fold_id,xs)),SEED)
                    fs=encode(first_disk(dict(edge_words=e,corner_words=b),frames,SEED))
                except (Invalid,IncompatiblePanels):
                    stats['incompatible']+=1;continue
                counts,hits,free=trace(fs,False,1500)
                assert not counts['pending'] and not free
                stats.update(counts);models.update(hits)
        print(name,goods,stats,flush=True)
        rows[name]=dict(stations=goods,stats=stats,physical_spoke=float(ball(g)))
    return dict(roots=rows,models=models)

if __name__=='__main__':
    with ctx.workprec(192):result=run()
    save(OUT/'parquet-c8-quad-exceptional.json',result)
