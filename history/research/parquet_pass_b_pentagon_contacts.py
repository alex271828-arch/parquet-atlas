"""Generate parent children with all possible contacts of freshly clipped pentagons."""
from collections import Counter, defaultdict
from itertools import combinations
from functools import cache
from hashlib import sha256
from flint import arb, fmpq
import json
from multiprocessing import Pool

from parquet_pass_b_pentagon_clipping import index, possible_b
from parquet_pass_b_vertex_parents import OUT, CoreTopology, clip
from parquet_sixty_trivalent_sweep import atomic_json, fingerprint


def subsets(items):
    for n in range(len(items)+1):
        yield from combinations(items,n)


@cache
def trihedral(a,b,c):
    # Spherical law of cosines for the link. Disjoint Arb enclosures prove
    # inequality. Overlapping enclosures leave the candidate in the census.
    def trig(k):
        return arb(fmpq(k-2,k)).sin_cos_pi()
    sa,ca=trig(a)
    sb,cb=trig(b)
    _,cc=trig(c)
    return (cc-ca*cb)/(sa*sb)


def fixed_edge_folds(code):
    t=CoreTopology(code)
    cosines={}
    for s in t.stars:
        if len(s)!=3:continue
        for j,d in enumerate(s):
            a,b=sorted((t.label[d],t.label[s[(j+1)%3]]))
            cosines[d]=trihedral(a,b,t.label[s[j-1]])
    return all(cosines[d].overlaps(cosines[t.twin[d]]) for d in cosines if t.twin[d] in cosines)


def generate(item):
    uid, code, expected, weights=item
    t=CoreTopology(code)
    tips=[s[0] for s in t.stars if len(s)==5 and all(t.label[d]==3 for d in s)]
    keys=set(tips)
    edges=[tuple(sorted((t.vid[d],t.vid[e]))) for d,e in enumerate(t.twin) if d<e and
           t.vid[d] in keys and t.vid[e] in keys]
    forced,possible=[],[]
    for s in t.stars:
        if len(s)!=3 or sum(t.label[d]==6 for d in s)!=2:continue
        x=next(t.label[d] for d in s if t.label[d]!=6)
        d,=(d for d in s if t.label[d]==t.label[t.follow[t.twin[d]]]==6)
        a=t.vid[t.twin[d]]
        if a in keys:
            (forced if x==5 else possible).append((a,s[0]))
    generated=set()
    fold_ok=set()
    tested=set()
    raw_choices=0
    for subset in subsets(tips):
        mask=set(subset)
        mandatory=[p for p in edges if set(p)<=mask]
        mandatory.extend(e for e in forced if e[0] in mask)
        for hits in subsets([p for p in possible if p[0] in mask]):
            touches=[sorted(e) for e in [*mandatory,*hits]]
            c=tuple(code) if not mask else clip(code,dict(tips=subset,contacts=touches))
            k=fingerprint(c)
            raw_choices+=1
            if k not in tested:
                if possible_b(c):
                    generated.add(k)
                    if fixed_edge_folds(c): fold_ok.add(k)
                tested.add(k)
    assert expected<=fold_ok
    assert expected<=generated,(uid,expected-generated)
    return uid,dict(number_tips=len(tips),expected=len(expected),expected_pp=sum(weights.values()),
                    raw_choices=raw_choices,possible_contacts=len(possible),extras=sorted(generated-expected),
                    outcomes=len(generated),extra_after_fixed_folds=len(fold_ok-expected),
                    surviving_extra_ids=sorted(fold_ok-expected))


def run():
    tasks=index()
    owners={k:p for p,_,keys,_ in tasks for k in keys}
    with Pool(4) as pool:
        rows=dict(pool.imap_unordered(generate,tasks,chunksize=3))
    totals=defaultdict(Counter)
    extra_hits=Counter()
    for uid,r in rows.items():
        for key in r['extras']:
            extra_hits[key]+=1
            assert key not in owners,(uid,key,owners[key])
        for part in ('all','positive_tips') if r['number_tips'] else ('all',):
            totals[part].update(parents=1,candidates=r['outcomes'],extra=len(r['extras']),raw_choices=r['raw_choices'])
            totals[part].update(extra_after_fixed_folds=r['extra_after_fixed_folds'])
            if not r['extra_after_fixed_folds']:
                totals[part].update(fold_exact_parents=1,fold_exact_cores=r['expected'],
                                    fold_exact_pp=r['expected_pp'])
            if not r['extras']:
                totals[part].update(exact_parents=1,exact_cores=r['expected'],exact_pp=r['expected_pp'])
    assert all(v==1 for v in extra_hits.values())
    assert sum(r['extra_after_fixed_folds'] for r in rows.values())==1857
    assert sum(r['extra_after_fixed_folds']>0 for r in rows.values())==181
    inputs=['residual-core-codes.json.gz','ordinary-core-union.json']
    return dict(scope='Candidate ordinary cores generated from all pentagon-untruncation parents. '
                      'The expected sets are read after generation for exact comparison.',
                choice_rule='Choose a subset of degree-five all-60-degree tips. On each original edge between two '
                            'chosen tips identify the two pentagon cut ends. If a chosen tip faces the shared 6–6 '
                            'edge of an existing trivalent (k,6,6) vertex, bring its cut to that vertex for k=5. '
                            'For k=3,4 this contact is optional. All choices up to this step are independent.',
                b_test='Some mixed facet has enough eligible ordinary sites to split all but one of its acute corners.',
                fixed_fold_test='For each permanent edge whose endpoints are both trivalent, compare the cosines '
                                'of its dihedral from the two spherical links. Reject only for disjoint Arb intervals. '
                                'Ordinary openings preserve those stars and their shared edge.',
                units='Distinct canonical angle-labelled maps including reflection; all candidate IDs are '
                      'disjoint between parents. extra IDs fail membership in the archived pass-B core set.',
                input_sha256={f:sha256((OUT/f).read_bytes()).hexdigest() for f in inputs},
                parent_count=len(rows),totals=totals,global_extras=len(extra_hits),missed_cores=0,
                per_parent=dict(sorted(rows.items())))


if __name__=='__main__':
    r=run()
    atomic_json(OUT/'pentagon-vertex-contacts.json',r)
    print(r['totals'])
