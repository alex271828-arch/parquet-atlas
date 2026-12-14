"""Pass 10: reuse the three-triangle flexible fold certificate on a decagonal base.

The two ascending hinges solve exactly the Q27 outer block problem. After
recovering its symmetric hinge, enumerate with a decagon in the middle, without
any restrictions on contractible edges or the number of facets in a core.
"""
from functools import partial
from collections import Counter
from flint import ctx, fmpz_poly
from parquet_c10_pent import ALLOWED
from parquet_c16_direct_caps import pivot
from parquet_c20_collar import code
from parquet_c10_belts import N,Q
from parquet_gj_angle_checks import c,s
from parquet_hp_window import quad_domain, boundary_transfer
from parquet_hp_outer import ball
from parquet_layer_links import fold_id
from parquet_mixed_chains import REAL
from parquet_rim10_realization import certify_realization
from parquet_rim10_search_topology import encode
from parquet_sixty_33443_rim_screen import first_disk
from parquet_sixty_43343_interval import IntervalSurface
from parquet_sixty_q27_flexible_crowns import far_sixes, local_ends
from parquet_sixty_q27_flexible_roots import compatible, catalogue
from parquet_sixty_44444_intervals import transfer as interval_transfer
from parquet_sixty_single_quad_completion import _frames
from parquet_z_skew_closures import traverse
from parquet_z_3344_paired_anchors import save
from parquet_z_trivalent_totals import OUT

SEED=(N,)*N
T=(3,3,3)
Z=(3,3,6,6)

def symmetric_fold():
    return -s(20)/((1-c(20))*REAL(3).sqrt())

def block_audit():
    # The ring's physical u interval is (-c10,1). It equals the
    # whole Q27 scalar interval. DET H fixes v on the strict convex branch.
    lo,hi=quad_domain(10,Q)
    midpoint=(1-c(10))/2
    slope=s(10)*s(3)
    assert lo==-hi and (midpoint+c(10))/slope==hi and (midpoint-1)/slope==lo
    bound=ball(-c(10));centre=ball(midpoint);den=ball(slope)
    general,single=catalogue()
    checked=0
    candidates=[]
    for poly in sorted(general|single):
        for root,_ in fmpz_poly(list(poly)).complex_roots():
            if not root.imag.is_zero():
                continue
            u=root.real
            if u<bound or u>1:
                continue
            if u.overlaps(bound) or u.contains(1):
                assert poly in ((-1,1),(-1,-2,4))
                continue
            checked+=1
            basal=(centre-u)/den
            adjacent=interval_transfer(10,Q,(basal,(1-basal*basal).sqrt()))[0]
            v=centre-den*adjacent
            g,h=(1-4*u)/3,(1-4*v)/3
            # Solve the actual C10 spherical link on its physical branch for
            # every isolated root, independently of the optional Q27 parameterization.
            far=[far_sixes(f) for f in (g,h)]
            matches={(a,p,b,q) for a,p,x in local_ends(g) for b,q,y in local_ends(h)
                     if compatible(p[-1],q[-1]) and x.overlaps(y)}
            if not matches and not any(far):
                continue
            if any(far):
                assert not matches and len([a for a in far if a])==1
                assert next(a for a in far if a)=={('T',3,6,5),('T',6,3,5)}
                verdict='far six on one parity; a genuine middle triangle has incompatible ends'
            elif len(matches)==1:
                a,p,b,q=next(iter(matches))
                assert (a=='T3' and p!=p[::-1]) or (b=='T3' and q!=q[::-1])
                verdict='forced ordered apex cannot reverse'
            else:
                fixed=symmetric_fold()
                assert boundary_transfer(10,Q,fixed)==fixed
                exact_u=midpoint-slope*fixed
                value=REAL(0)
                for coeff in reversed(poly):
                    value=value*exact_u+coeff
                assert value==0 and u.overlaps(ball(exact_u))
                assert all(a==b and p==q for a,p,b,q in matches)
                assert {a for a,p,b,q in matches}=={'T3','Z'}
                verdict='symmetric fold; all triangles or all trapezoids'
            candidates.append(dict(u_polynomial=poly,u_approx=float(u),verdict=verdict))
    assert checked==114 and len(candidates)==11
    assert sorted(Counter(row['verdict'] for row in candidates).values())==[1,2,8]
    return dict(physical_root_isolants=checked,surviving_local_tests=sorted(candidates,key=lambda v:v['u_approx']))


def start(panel):
    fixed=symmetric_fold()
    frames=_frames((Q,)*N,(fold_id(fixed),)*N,SEED)
    assign=dict(edge_words=(panel,)*N,corner_words=(T,)*N)
    return encode(first_disk(assign,frames,SEED))


def search(panel):
    disk=start(panel)
    rule=partial(pivot, words=ALLOWED)
    ts,log=traverse(disk,False,IntervalSurface,pivot_rule=rule)
    again,replay=traverse(disk,True,IntervalSurface,pivot_rule=rule)
    assert ts.keys()==again.keys()
    models={};rejected={}
    from parquet_c10_witnesses import nonfamily
    standard=[]
    for key,fs in sorted(ts.items()):
        faces=[(f.ring,f.word) for f in fs]
        assert key==code(faces)
        witness=certify_realization(fs)
        if witness['status']=='infeasible':rejected[key]=witness
        elif witness['status']=='realized':
            if nonfamily(faces):models[key]=dict(faces=faces,vertices=witness['vertices'])
            else:standard.append(key)
        else:raise ArithmeticError(witness)
    assert (len(ts),len(models),len(standard),len(rejected))==((28,10,1,17) if panel==T else (0,0,0,0))
    return dict(forward=log,reverse=replay,standard=standard,models=models,rejected=rejected)

if __name__=='__main__':
    import sys
    with ctx.workprec(224):
        if len(sys.argv)>1:
            part=sys.argv[1]
            r=block_audit() if part=='interval' else search({'T':T,'Z':Z}[part]);save(OUT/f'parquet-c10-antiprism-{part}.json',r)
            print('interval table confirmed' if part=='interval' else (part,r['forward'],len(r['models']),len(r['standard']),len(r['rejected'])),flush=True)
        else:
            p=block_audit();t=search(T);z=search(Z)
            save(OUT/'parquet-c10-antiprism.json',dict(folds=p,all_triangles=t,all_trapezoids=z))
            print(len(t['models']),len(z['models']))
