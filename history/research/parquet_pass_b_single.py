"""Join four independently sealed ledgers for degree pattern 43333 without duplicate markings."""
from collections import Counter
from hashlib import sha256
import json

from parquet_pass_b_single_q27 import OUT
from parquet_sixty_trivalent_sweep import atomic_json


def run():
    inputs={}
    def read(name):
        raw=(OUT/name).read_bytes()
        inputs[name]=sha256(raw).hexdigest()
        return json.loads(raw)
    q27=read('q27-marks.json');q9=read('q9-marks.json')
    small=read('single-finite.json');tri=read('trivalent-q25.json')
    def counter(rows,convert):
        result=Counter()
        for word,count in rows.items(): result[frozenset(convert(word))]+=count
        return result
    c27=counter(q27['exact_memberships'],lambda k:k.split('+'))
    c9=counter(q9['intersections_within_q9'],lambda k:['Q9',*(
        [] if k.startswith('Q9 alone') else k.replace('otherQ','small').split('+'))])
    names={'0':'T','9':'Q9','25':'Q25','27':'Q27'}
    cs=counter(small['membership_histogram'],lambda k:['small',*(
        [] if k=='none' else (names[i] for i in k.split(',')))])
    c25={frozenset(['Q25']):tri['Q25_beyond_trivalent'],
         frozenset(['Q25','T']):tri['Q25_T22_intersection']}
    assert tri['Q25_nonT22_trivalent']==tri['Q9_Q25']==0
    hist=Counter()
    for region in (c9,c25,c27,cs):
        for key,count in region.items():
            if key in hist:assert hist[key]==count,(key,hist[key],count)
            hist[key]=count
    for tag,ledger in (('Q9',c9),('Q25',c25),('Q27',c27),('small',cs)):
        assert {k:v for k,v in hist.items() if tag in k}==ledger
    # Independent trivalent-map reader for all cross-cells with T, including
    # the 5,724,448 large dodecahedral T22/Q25 maps counted by symmetry.
    tri_hits=Counter()
    for markset,count in tri['finite_trivalent_mark_combinations'].items():
        seen=set(markset.split(','))
        qs={q for q in seen if q.startswith('Q')}
        if not qs:continue
        band={'T'}
        band.update(q if q in ('Q9','Q25','Q27') else 'small' for q in qs)
        tri_hits[frozenset(band)]+=count
    tri_hits[frozenset(['Q25','T'])]+=tri['Q25_T22_intersection']
    assert tri_hits=={k:v for k,v in hist.items() if 'T' in k}
    totals=Counter()
    for band,value in hist.items():
        totals['types']+=value
        totals['also_trivalent' if 'T' in band else 'outside_trivalent']+=value
    owners={}
    order=['Q25','Q9','Q27','small']
    for i,tag in enumerate(order):
        owned={k:v for k,v in hist.items() if tag in k and not k.intersection(order[:i])}
        owners[tag]=dict(marginal=sum(v for k,v in hist.items() if tag in k),
                         first_single_belt_owner=sum(owned.values()),
                         first_owner_after_trivalent=sum(v for k,v in owned.items() if 'T' not in k))
    assert sum(r['first_single_belt_owner'] for r in owners.values())==totals['types']
    assert sum(r['first_owner_after_trivalent'] for r in owners.values())==totals['outside_trivalent']
    return dict(scope='Unmarked residual PP types carrying at least one B with degree pattern 43333.',
                degrees=[4,3,3,3,3],access_bands=dict(small='the other 24 single-quad belts'),
                counts=totals,owner_order=order,owners=owners,
                intersections={'+'.join(sorted(k)):v for k,v in sorted(hist.items(),key=lambda x:sorted(x[0]))},
                source_sha256=inputs)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions to reconcile the catalogues')
    d=run();atomic_json(OUT/'single.json',d)
    print(d['counts'],d['owners'])
