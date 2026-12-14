"""Reconcile the pass-10 angular catalogue with explicit models and exclusions."""
from collections import Counter
from itertools import product
from fractions import Fraction

from parquet_c10_belts import D,M,Q,N
from parquet_c10_witnesses import physical_belts,nonfamily
from parquet_trivalent_survey import move_pattern
from parquet_z_3344_paired_anchors import save
from parquet_z_trivalent_totals import OUT,read

X=((3,10),(10,3))
Y=((6,4),(4,6))
P=((3,5),(5,3))
V=((6,3),(3,6))
C=(M,M)


def canonical(ring):
    return min(move_pattern(ring,i,sign) for i in range(N) for sign in (1,-1))


def predicted_witnesses():
    rings={canonical((Q,)*N)}
    for a,b in ((3,4),(4,4),(4,5)):
        rings.add(canonical(((a,b),(b,a))*5))
    rings.update(canonical(sum(word,())) for word in product((P,V),repeat=5))
    for word in product((X,Y,C),repeat=5):
        if all(word[j]!=C or word[j-1]!=C for j in range(5)):
            rings.add(canonical(sum(word,())))
    return rings


def predicted_angular():
    shared = {canonical((Q,)*N), canonical(((3,8),(8,3))*5)}
    for a,b in ((3,4),(4,4),(4,5)):
        shared.add(canonical(((a,b),(b,a))*5))
    shared.update(canonical(sum(word,())) for word in product((P,V),repeat=5))
    # An anchored gap begins and ends at x0. M toggles x0 and J(x0).
    # D is strict only on the latter value. Across X or Y the pin is x0.
    for anchored in (False, True):
        def walk(blocks,remaining,odd):
            if remaining==0:
                if not odd:
                    shared.add(canonical(sum(blocks,())))
                return
            walk(blocks+((M,),),remaining-1,not odd)
            if remaining>=2:
                if not anchored or odd:
                    walk(blocks+((D,D[::-1]),),remaining-2,odd)
                if anchored and not odd:
                    for b in (X,Y):
                        walk(blocks+(b,),remaining-2,False)
        if anchored:
            for b in (X,Y):
                walk((b,),8,False)
        else:
            walk((),10,False)
    return shared


def report():
    angular=read('parquet-c10-belts.json')
    rows=angular['belts']
    assert predicted_angular()=={tuple(map(tuple,r['sectors'])) for r in rows}
    fixed=read('parquet-c10-fixed-exclusions.json')
    witnesses=read('parquet-c10-witnesses.json')['witnesses']
    quads=read('parquet-c10-quad.json')
    dimer=read('parquet-c10-dimer-cycle.json')
    assert not dimer['unresolved_boxes'] and dimer['belt']==2
    segments=sorted((Fraction(i,n),Fraction(i+1,n)) for i,n in dimer['closed_interval_exclusions'])
    assert segments[0][0]==0 and segments[-1][1]==1
    assert all(a[1]==b[0] for a,b in zip(segments,segments[1:]))
    pent=read('parquet-c10-pent.json')
    collar=read('parquet-c10-collar.json')
    subcounts={'(3,4)':len(pent['cap_types']['4']), '(3,5)':len(pent['cap_types']['5']),
               '(4,4)':collar['rectangle_belt']['nonfamily_types'],
               '(4,5)':pent['rectangle_pentagon']['types']}
    codes=[set(pent['cap_types']['4']),set(pent['cap_types']['5']),
           {r['type'] for r in collar['rectangle_belt']['models']},set(pent['rectangle_pentagon']['models'])]
    assert len(set.union(*codes))==sum(subcounts.values())==94
    assert quads['excluded_with_a_monomer']==13
    assert set(predicted_witnesses())=={tuple(map(tuple,r['sectors'])) for r in rows if str(r['id']) in witnesses}
    totals=Counter()
    for row in rows:
        i=row['id']
        ring=tuple(map(tuple,row['sectors']))
        w=witnesses.get(str(i))
        if w:
            assert nonfamily(w['faces']) and (w['marked_face'],i) in physical_belts(w['faces'])
            row.update(nonfamily='realized',example=w['type'])
        elif str(i) in fixed:
            row.update(nonfamily='excluded',proof=fixed[str(i)]['reason'])
        else:
            assert row['family']=='M,D'
            row.update(nonfamily='excluded',proof=('opposite corner of the middle rectangle'
                        if M in ring else 'all-dimer continuous fold certificate'))
        degrees={len(f)+1 for f in ring}
        category='trivalent' if degrees=={3} else 'quadrivalent' if degrees=={4} else 'mixed'
        totals[category,row['nonfamily']]+=1
    return dict(seed='10^10',excluded_larger_constants=[20,16,12],previous_pass='12',
                closed_types_on_four_individual_belts=subcounts, distinct_types_on_these_four=94,
                all_dimer_cover_intervals=len(segments),allowed_constants=angular['allowed_constant'],
                allowed_mixed=['Z','A'],endpoint_compatible=angular['endpoint']['up_to_dihedral'],
                adjacent_fold_compatible=angular['local']['up_to_dihedral'],cyclic_fold_compatible=len(rows),
                nonfamily_belts=len(witnesses),by_degree={k:{v:totals[k,v] for v in ('realized','excluded')}
                for k in ('trivalent','mixed','quadrivalent')},belts=rows)

if __name__=='__main__':
    data=report()
    save(OUT/'parquet-pass-10.json',data)
    print(data['by_degree'])
