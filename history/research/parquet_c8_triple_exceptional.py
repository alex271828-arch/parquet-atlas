"""Outward-rounded rim certificates for isolated all-(3,3,3) octagon belts.

A face with three consecutive labels 3 is a triangle. When neither phase
admits a far 6, every corner-only face is thus triangular. Each edge face can
independently be T or Z. Enumerating all 256 labelled choices avoids choosing
a parity convention for the two basal hinges.
"""
from collections import Counter
from itertools import product

from flint import arb,ctx,fmpz_poly

from parquet_c8_triple import T,Z,Q
from parquet_gj_angle_checks import c,s
from parquet_hp_outer import ball,spokes
from parquet_sixty_44444_intervals import transfer
from parquet_z_3344_paired_anchors import save
from parquet_z_4444_continuous_cover import obligations
from parquet_z_4444_isolated_rim import rim_types
from parquet_z_trivalent_totals import OUT,read


def root_interval(row):
    # Identify and enclose exactly one real root by a rational isolating box.
    denominator=10**9
    numerator=int(row['u']*denominator)
    lower=arb(numerator)/denominator
    upper=arb(numerator+1)/denominator
    (u,)=(root.real for root,_ in fmpz_poly(list(row['poly'])).complex_roots()
          if root.imag.is_zero() and lower<root.real<upper)
    return u,(numerator,numerator+1,denominator)


def root_test(row,n=8):
    u,box=root_interval(row)
    x=(ball((1-c(n))/2)-u)/ball(s(n)*s(3))
    y=transfer(n,Q,(x,(1-x*x).sqrt()))[0]
    basal=(x,y)*(n//2)
    hinges=sum((spokes(n,Q,basal[i-1],basal[i]) for i in range(n)),())
    local,fits,crown=obligations(hinges)
    rejection={}
    stats=Counter()
    survivors=[]
    for letters in product('TZ',repeat=n):
        panels=tuple(T if t=='T' else Z for t in letters)
        rim=rim_types(panels,(T,)*n)
        # A closed or unbounded link is handled conservatively by the tests.
        failed=next((('vertex',i) for i,v in enumerate(rim)
                     if local(v)[2]==()),None)
        failed=failed or next((('edge',i) for i,v in enumerate(rim)
                               if not fits(v,rim[(i+1)%len(rim)])),None)
        failed=failed or next((('spoke',i) for i,v in enumerate(rim)
                               if not crown(rim[i-1],v,rim[(i+1)%len(rim)])),None)
        word=''.join(letters)
        if failed:
            rejection[word]=failed
            stats[failed[0]]+=1
        else:
            survivors.append(word)
    return dict(isolating_box=box,poly=row['poly'],counts=stats,
                rejection=rejection,survivors=survivors)


def main():
    rows=read('parquet-c8-triple-folds.json')['local']
    results={}
    for i,row in enumerate(rows,1):
        # Upper/lower swap is a rotation but check both independently.
        if any(row['far']):continue
        results[i]=root_test(row)
        q=results[i]
        print(i,q['counts'],len(q['survivors']),flush=True)
    assert results[3]['survivors']==results[17]['survivors']==[]
    save(OUT/'parquet-c8-triple-exceptional.json.gz',results)


if __name__=='__main__':
    with ctx.workprec(192):main()
