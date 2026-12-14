"""Reconcile all 2..5-quadrivalent degree words preceding the pentavalent passes.

Ownership is assigned only if no earlier degree word occurs at any B in the
same unmarked type. The first three nonempty rows are independently read
from the complete explicit angle-labelled maps. The later archived counts
use that same physical predicate on ordinary transport/opening families.
"""
from collections import Counter
from hashlib import sha256
import json
from parquet_sixty_54344_prior import degrees_at_b
from parquet_sixty_trivalent_sweep import DATA, atomic_json, encode_code, facet_code, fingerprint

ORDER=('43343','33443','33344','43334','43443','44334','43344','34444','43444','44344','44444')
FIELDS={
    '43343':('union','in_searches_without_trivalent_or_single_quad_B_marking'),
    '33443':('union','additional_to_trivalent_single_quad_and_43343'),
    '33344':('union','additional_to_trivalent_single_quad_43343_and_33443'),
    '43334':('additional_to_earlier_degree_patterns',),
    '43443':('pattern_new_to_earlier_degrees',),'44334':('new_to_preceding_passes',),
    '43344':('new_types',),'34444':('new_to_pass',),'43444':('new_types',),
    '44344':('new_types',),'44444':('new_types',),
}


def run():
    sources={}
    def read(p):
        raw=p.read_bytes()
        sources[str(p.relative_to(DATA))]=sha256(raw).hexdigest()
        return json.loads(raw)
    index=read(DATA/'parquet-pass-b-degree-index.json')
    assert index['complete']
    rows={}
    occupied={k for k,r in index['patterns'].items() if '5' not in k and k.count('4')>=2 and r['distinct_types_with_this_mark']}
    assert occupied==set(ORDER)
    earlier={'33333','33334','33343','43333'}
    by_number=Counter(); explicit={}
    for degree in ORDER:
        ir=index['patterns'][degree]
        report=read(DATA/ir['certificates'][0])
        assert report.get('complete',report.get('coverage_consistent'))
        owned=report
        for k in FIELDS[degree]:owned=owned[k]
        gross=ir['distinct_types_with_this_mark']
        r=dict(all_types=gross,owned=owned)
        if degree in ORDER[:3]:
            codes={}
            directories=[DATA/f'parquet-sixty-{degree}-completion']
            if degree=='43343':
                directories.append(DATA/'parquet-sixty-43343-deferred')
            for folder in directories:
                for p in sorted(folder.glob('belt-*/layer-*.json')):
                    for v in read(p)['result']['maps']:
                        if v['metric_status']!='realized':continue
                        uid=v['unmarked_map_sha256']
                        code=encode_code(v['unmarked_code'])
                        assert fingerprint(code)==uid
                        if uid in codes:
                            assert codes[uid][0]==code
                            continue
                        assert facet_code(v['facets'])==code
                        faces=[(f['vertices'],f['angles']) for f in v['facets']]
                        marks={''.join(map(str,d)) for d in degrees_at_b(faces)}
                        assert degree in marks
                        codes[uid]=code,marks
            assert len(codes)==gross
            new={k for k,(_,marks) in codes.items() if marks.isdisjoint(earlier)}
            assert len(new)==owned
            if 'additional_unmarked_ids' in report['union']:
                assert set(report['union']['additional_unmarked_ids'])==new
            assert new.isdisjoint(explicit)
            explicit.update(dict.fromkeys(new,degree))
            r['physical_mark_readback']=len(codes)
        earlier.add(degree)
        rows[degree]=r
        by_number[degree.count('4')]+=owned
        if degree=='43344': assert by_number[3]==report['total_new_beyond_lower_degree_patterns']
        if degree=='44344': assert by_number[4]==report['four_quadrivalent_one_trivalent_sector']['new_beyond_zero_to_three_quadrivalent']
        assert sources[ir['certificates'][0]]==index['source_sha256'][ir['certificates'][0]]
    return dict(prerequisite='All types carrying any 33333 or single-quadrivalent seed have been accounted for.',
                equivalence='Unmarked angle-labelled maps including reflections.',
                owner_order=ORDER,by_pattern=rows,zero_patterns=sorted(k for k,r in index['patterns'].items()
                if '5' not in k and k.count('4')>=2 and r['distinct_types_with_this_mark']==0),
                by_least_quadrivalent_count=dict(sorted(by_number.items())),distinct_additions=sum(by_number.values()),
                input_sha256=sources)
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run with assertions enabled')
    data=run();atomic_json(DATA/'parquet-pass-b-union'/'multi.json',data)
    print(data['by_least_quadrivalent_count'],data['distinct_additions'])
