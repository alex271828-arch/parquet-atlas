"""Enumerate all subsets of the degree-five all-acute tips of each pentagon parent."""
import argparse
from collections import Counter, defaultdict
import gzip
from hashlib import sha256
import json
from multiprocessing import Pool

from parquet_pass_b_vertex_parents import OUT, CoreTopology, candidates, clip, remove_caps
from parquet_sixty_q27_contract_maps import contract
from parquet_sixty_trivalent_sweep import atomic_json, fingerprint


def possible_b(code):
    # Distinct vertices in every face permit all specified numbers as bare
    # choices of sites. Simultaneous frame and metric conditions may tighten this.
    t=CoreTopology(code)
    for f in t.faces:
        if all(t.label[d] in (3,6) for d in f):
            acute=[d for d in f if t.label[d]==3]
            if acute and sum(t.vid[d] in t.optional for d in acute)>=len(acute)-1:
                return True
    return False


def subset_trial(item):
    uid,raw,expected,weights=item
    t=CoreTopology(raw)
    tips=[s[0] for s in t.stars if len(s)==5 and all(t.label[d]==3 for d in s)]
    rawset=set()
    eligible=set()
    for mask in range(1<<len(tips)):
        subset=[v for i,v in enumerate(tips) if mask & (1<<i)]
        c=tuple(map(tuple,raw)) if not subset else clip(raw,dict(tips=subset,contacts=[]))
        code,_=contract(c)
        key=fingerprint(code)
        if key not in rawset:
            rawset.add(key)
            if possible_b(code):
                eligible.add(key)
    return uid,dict(tips=len(tips),raw_orbits=len(rawset),eligible=len(eligible),expected=len(expected),
                    matched=len(expected&eligible),extra=len(eligible-expected),missing=len(expected-eligible),
                    exclude_b=len(rawset-eligible),expected_pp=sum(weights.values()),
                    matched_pp=sum(weights[k] for k in expected&eligible))


def index():
    data=json.load(gzip.open(OUT/'residual-core-codes.json.gz','rt'))
    w=json.loads((OUT/'ordinary-core-union.json').read_bytes())['fibers']
    parents={};expected=defaultdict(set)
    for key,raw in data.items():
        t=CoreTopology(raw)
        faces=candidates(t,{5})
        parent=remove_caps(t,faces)[0] if faces else tuple(map(tuple,raw))
        uid=fingerprint(parent)
        expected[uid].add(key)
        parents[uid]=parent
    assert len(parents)==2225
    return [(k,code,expected[k],{uid:w[uid]['types'] for uid in expected[k]}) for k,code in parents.items()]


def run(workers):
    tasks=index()
    with Pool(workers) as pool:
        rows=dict(pool.imap_unordered(subset_trial,tasks,chunksize=4))
    summary={}
    for name,subset in [('all',rows.values()),('at_least_one_tip',(r for r in rows.values() if r['tips']))]:
        sums=defaultdict(Counter)
        for row in subset:
            cat=('exact' if not row['extra'] and not row['missing'] else 'missing only' if not row['extra']
                 else 'extra only' if not row['missing'] else 'extra and missing')
            sums[cat].update(roots=1,expected=row['expected'],matched=row['matched'],extra=row['extra'],
                             missing=row['missing'],expected_pp=row['expected_pp'],matched_pp=row['matched_pp'])
        summary[name]=sums
    return dict(parent_count=len(rows),summary=summary,families=dict(sorted(rows.items())))


if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('--workers',type=int,default=3); args=ap.parse_args()
    r=run(args.workers)
    atomic_json(OUT/'pentagon-vertex-choices.json',r)
    print(r['summary'])
