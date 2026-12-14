"""Cross-reference the complete degree-pattern ledger for marked residual pass-B faces."""
from collections import Counter
from hashlib import sha256
from itertools import product
import json

from parquet_sixty_trivalent_sweep import DATA,atomic_json


def run():
    source={}
    def read(name):
        raw=(DATA/name).read_bytes()
        source[name]=sha256(raw).hexdigest()
        return json.loads(raw)

    # Every incident sector measures at least 60 degrees. The strict
    # curvature inequality allows at most 5/4 faces at a 60/120 vertex.
    # The acute corner is unique, so the only marking symmetry is reversal.
    words={a+min(''.join(t),''.join(t[::-1])) for a in '345' for t in product('34',repeat=4)}
    assert Counter(w[0] for w in words)=={'3':10,'4':10,'5':10}
    rows={}
    def record(w,paths,n,**details):
        assert w in words and w not in rows
        assert all(p in source for p in paths)
        rows[w]=dict(complete=True,distinct_types_with_this_mark=n,certificates=paths,**details)

    tr='parquet-pass-b-roadmap-evidence/trivalent.json'
    d=read(tr)
    assert d['all_trivalent_seed_belts_exhausted']
    record('33333',[tr],d['exact_distinct_closed_types'])

    sq='parquet-sixty-single-quad/'
    st=sq+'summary.json'
    s=read(st)['patterns']
    for pos,w in [('adjacent','33334'),('farther','33343')]:
        assert s[pos]['complete'] and s[pos]['bounded_angular_belts']==0
        record(w,[st],0)
    outstanding={r['belt'] for r in s['acute']['belts'] if not r['complete']}
    assert outstanding=={9,23,25,27} and s['acute']['bounded_angular_belts']==len(s['acute']['belts'])==27
    files=[sq+'b9-final/octagonal-caps/final-verdict.json',sq+'b23-quadrivalent-upper-summary.json',
           sq+'q25-classification.json',sq+'q27-core-search/classification.json']
    nine,twentythree,twentyfive,twentyseven=map(read,files)
    assert nine['complete'] and not nine['open_first_layers']
    assert twentythree['closed_types_for_belt_23']==twentythree['closed_types_for_layer_1']+twentythree['closed_types_on_other_62_layers']-twentythree['layer_1_overlap_with_other_layers']
    counts={9:nine['final_unmarked_pp'],23:twentythree['closed_types_for_belt_23'],
            25:twentyfive['distinct_closed_PP_types'],27:twentyseven['distinct_closed_PP_types']}
    record('43333',[st,*files],None,initially_exhausted_belts=23,remaining_belts_subsequently_exhausted=counts,
           count_note='The 27 belts can intersect. This index does not assign a combined cardinality.')

    for w in ['33434','34334','33444']:
        p=f'parquet-sixty-{w}-belts.json'
        assert read(p)['belts_up_to_reflection']==[]
        record(w,[p],0)
    selection='parquet-sixty-three-quad-belt-selection.json'
    three=read(selection)['patterns']
    for w in ('34344','43434'):
        assert three[w]['belts_up_to_reflection']==[]
        record(w,[selection],0)
    for w in ('33344','33443','43343'):
        p=f'parquet-sixty-{w}-completion/reconciliation.json'
        d=read(p)
        assert d['coverage_consistent']
        if w=='43343':
            assert all(not r['pending_layers'] and not r['open_layers'] and r['expected_layers']==r['exhausted_layers']
                       for r in d['belts'].values())
        else:assert d['complete']
        record(w,[p],d['union']['exact_types'])
    for w,field in [('43334','distinct_types'),('43344','closed_types'),('43443','pattern_total'),
                    ('44334','distinct_closed_types'),('34444','distinct_closed_types'),
                    ('43444','distinct_closed_types'),('44344','distinct_closed_types'),('44444','distinct_closed_types')]:
        p=f'parquet-sixty-{w}-completion/final-classification.json'
        d=read(p)
        assert d['complete']
        record(w,[p],d[field])
    new_pentavalent={}
    for w in sorted(w for w in words if w[0]=='5' and w!='54444'):
        p=f'parquet-sixty-{w}/classification.json'
        d=read(p)
        assert d['complete']
        count=d['union']['types'] if 'union' in d else d['closed_types']
        new_pentavalent[w]=d['union']['new'] if 'union' in d else d['new_types']
        record(w,[p],count)
    p='parquet-sixty-54444/classification.json'
    final=read(p)
    assert final['complete']
    ico='parquet-sixty-54444/ico-census.json'
    sixth='parquet-sixty-54444/39-sixth-fixed.json'
    fixed=read(ico)
    extra=read(sixth)
    assert len(extra['exclusively_54444'])==extra['distinct_by_metric']['realized']==len(extra['maps'])
    assert not (extra['maps'].keys()&fixed['families'].keys())
    from parquet_sixty_q27_contract_maps import contract
    from parquet_sixty_trivalent_sweep import fingerprint
    for uid,r in extra['maps'].items():
        c,n=contract(tuple(map(tuple,r['code'])))
        assert n==0 and fingerprint(c)==uid
    count=fixed['counts']['types']+len(extra['maps'])
    new_pentavalent['54444']=fixed['counts']['only_54444']+len(extra['exclusively_54444'])
    record('54444',[p,ico,sixth],count)
    assert rows.keys()==words
    return dict(scope='Residual pass B; marked pentagonal face word (3,6,6,6,6); unmarked angle-labelled PP types up to reflection within each row.',
                degree_bound='Curvature is positive and all face angles are at least 60 degrees. The acute corner has degree 3,4,5 and the four 120-degree corners have degree 3,4.',
                reflection_orbits='The four outer degrees form a binary string up to reversal, giving (16+4)/2=10 per acute degree.',
                complete=True,completed_patterns=len(rows),patterns_by_acute_degree={i:10 for i in (3,4,5)},
                positive_patterns=sum(r['distinct_types_with_this_mark']!=0 for r in rows.values()),
                zero_patterns=sum(r['distinct_types_with_this_mark']==0 for r in rows.values()),
                pentavalent_only_B_marks=dict(distinct_unmarked_types=sum(new_pentavalent.values()),increments=new_pentavalent,
                    definition='Every B in the polyhedron has acute degree five. Each increment excludes all earlier patterns.'),
                count_convention='Different degree patterns can mark the same PP, so the row totals are not added.',
                patterns=dict(sorted(rows.items())),source_sha256=source)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable proof assertions')
    result=run()
    atomic_json(DATA/'parquet-pass-b-degree-index.json',result)
    print(result['completed_patterns'],result['positive_patterns'],result['zero_patterns'])
