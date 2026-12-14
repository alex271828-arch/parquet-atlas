"""Degree-three/four belts and outer links of the residual (3,12,12)^2 hexagon."""
from collections import defaultdict
from itertools import combinations, combinations_with_replacement
import json

from flint import ctx

from parquet_belt_analysis import analyze_document
from parquet_belt_symmetry import assignment_counts, belt_symmetries
from parquet_decagon_belts import compatible, in_open
from parquet_face_domains import FACES, canonical_face, get_catalogue
from parquet_hp_window import quad_domain, transfer
from parquet_k_belts import Q
from parquet_layer_belts import layer_spokes, layer_word_domains
from parquet_layer_links import dot
from parquet_octagon_33_rim import known_chain
from parquet_mixed_chains import REAL, tri_cos, trig
from parquet_pentagon_bounds import corner_states
from parquet_right_heptagon_belts import FACE as G, RETIRED as BEFORE_G
from parquet_trivalent_ring import transitions


FACE = (3,12,12)*2
RETIRED = BEFORE_G | {canonical_face(G)}
RECTANGLE = (4,)*4
T = (3,)*3
Z = (3,3,6,6)


def arm_joins(excluded=RETIRED):
    """Join the two 150-degree runs at their shared acute corner."""
    catalogue = get_catalogue(excluded)
    assert all(max(w) <= 12 for w in FACES if canonical_face(w) not in excluded)
    eaves = corner_states(12)
    trivalent = [s for s in eaves if len(s)==2]
    assert [s for s in eaves if len(s)>2] == [Q]
    bounds = quad_domain(12,Q)
    folds = {s: tri_cos(12,*s,True) for s in trivalent}
    cos162,sin18 = trig(20,True)
    assert all(REAL.lt(cos162,x) and REAL.lt(x,-cos162)
               for x in (*folds.values(),*bounds))
    # A corner-only angle >=150 at a 60-degree vertex would have two
    # bounding rays at elevations greater than 15 degrees if its label
    # exceeded 12. Both neighboring 60-degree sectors are then forced.
    assert REAL.gt(trig(3,True)[1]*sin18, ((1+trig(12,True)[0])/2).sqrt())

    pairs = transitions(12,12,True,catalogue)
    assert len(pairs)==len(trivalent)==17
    assert all(pairs[s]==[s[::-1]] for s in trivalent)
    assert all(not in_open(folds[s],bounds) for s in trivalent
               if catalogue.admits_edge(3,s[0]))
    # Each run exposes the same fold and label at both ends, including
    # a free run because two identical Q transfers compose to identity.
    folds[Q] = None
    ordinary = [s for s in corner_states(3) if len(s)<4]
    joins = defaultdict(list)
    for a,b in combinations_with_replacement(folds,2):
        for s in ordinary:
            if not (catalogue.admits_edge(a[0],s[0]) and catalogue.admits_edge(b[0],s[-1])):
                continue
            if compatible(s,folds[a],folds[b],bounds,seed=3):
                joins[a,b].append(s)
    return joins, folds


def mixed_obstruction(belt, domains):
    """The n-gon and the panel between it and acute corner 0 cannot meet."""
    edges,corners = domains
    n = belt[5][0]
    assert belt[4]==(3,n) and belt[5]==(n,3)
    assert edges[4]==((n,)*n,) and set(edges[5])=={T,Z}
    labels = sorted({w[1] for w in corners[0]})
    # A surviving possibility is never discarded by the interval routine.
    spokes = layer_spokes(FACE,belt,exact=False)
    u,v = spokes[5][1],spokes[0][0]
    def gap(labels,folds):
        rays = known_chain(labels,folds)
        return dot(rays[0],rays[-1])

    c3,c4,c5 = (trig(k,False)[0] for k in (3,4,5))
    # A 255-degree used angle leaves strictly less than 105 degrees:
    # only a single 60- or 90-degree sector, or a coincident pair of
    # end rays, could complete any of these chains.
    assert c5 < gap((n,6),(u,)) < c4
    for a in labels:
        g = gap((n,3,a),(u,v))
        if a==3:
            assert c5 < g < c4
        elif a==4:
            assert c4 < g < c3
        else:
            assert a in (6,12) and c3 < g < 1
    return {'n':n, 'corner_face_adjacent_labels':labels,
            'trapezoid_rejected_chain':(n,6),
            'triangle_rejected_chains':[(n,3,a) for a in labels]}


def census():
    catalogue = get_catalogue(RETIRED)
    joins, folds = arm_joins()
    assert dict(joins)=={((4,4),(4,4)):[(4,4)], ((3,8),Q):[Q],
                         ((3,10),Q):[(3,3,6),(3,3,12)],
                         ((3,11),Q):[(3,3,6),(3,3,12),(3,4,3)]}
    rows=[]
    for (a,b),states in sorted(joins.items()):
        # On a mixed pair of arms, read both acute corners FROM the fixed
        # arm. Distinct local states must prescribe distinct free-arm folds.
        # This explicitly tests whether the two ends could have different states.
        if b==Q:
            values = [transfer(3,s,folds[a]) for s in states]
            assert all(x!=y for x,y in combinations(values,2))
        else:
            assert a==b==(4,4) and states==[(4,4)]
        for s in states:
            belt=(s,b,b[::-1],s[::-1],a,a[::-1])
            if b!=Q:
                r=analyze_document({'seed':FACE, 'corner_states':belt, 'excluded_face_words':RETIRED})
                assert r['survivors']==[{'edge_words':(RECTANGLE,)*6,'corner_words':((),)*6}]
                rows.append({k:r[k] for k in ('corner_states','raw_after_exclusions',
                            'after_outer_links','after_positive_lengths','survivors')})
                continue
            domains=layer_word_domains(belt,catalogue)
            obstruction=mixed_obstruction(belt,domains)
            raw=assignment_counts(*domains,belt_symmetries(FACE,belt))
            zero={'indexed':0,'up_to_symmetry':0}
            rows.append({'corner_states':belt,'raw_after_exclusions':raw,'after_outer_links':zero,
                         'after_positive_lengths':zero,'survivors':[],'obstruction':obstruction})
    return {'seed':FACE,'excluded_face_words':sorted(RETIRED),'maximum_seed_label':12,
            'angular_belts_by_degree_pattern':{'all_trivalent':1,'mixed_3_4':6,'all_quadrivalent':0},
            'after_outer_links_up_to_symmetry':sum(r['after_outer_links']['up_to_symmetry'] for r in rows),
            'belts':rows}


if __name__=='__main__':
    with ctx.workprec(192):
        print(json.dumps(census(),indent=2))
