"""Collect marked finite-fold walks with unmarked, exact metric certificates."""
from collections import Counter
from parquet_c20_collar import code
from parquet_c5_anchored import WORDS
from parquet_z_3344_paired_anchors import load,save
from parquet_z_trivalent_totals import OUT


def collect():
    records=sorted((OUT.parent/'tmp'/'parquet-smallz-four-anchors').glob('*.json.gz'))
    gold=sorted((OUT.parent/'tmp'/'parquet-smallz-four-golden').glob('*.json.gz'))
    models={};starts=Counter();stats=Counter()
    seen=set();extra=0
    for path in records+gold:
        b=load(path)
        for layer in b['layers']:
            for p in layer['points']:
                identity=(b['belt'],layer['orbit'],p['fold'])
                if identity in seen:
                    continue
                seen.add(identity)
                if path in gold:
                    extra+=1
                starts[p['verdict']]+=1
                stats.update(p.get('stats',{}))
                for k,m in p.get('closed',{}).items():
                    if m['status']!='realized':continue
                    fs=[(f['vertices'],f['angles']) for f in m['facets']]
                    assert code(fs)==k and all(tuple(w) in WORDS for _,w in fs)
                    row=models.setdefault(k,dict(faces=fs,vertices=m['vertices'],
                                                 parquet_certificate=m['parquet_certificate'],marks=[]))
                    row['marks'].append((b['belt'],layer['orbit'],p['fold']))
    result=dict(completed_anchor_belts=len(records),extra_golden_sections=extra,
                starts=starts,stats=stats,models=models)
    save(OUT/'parquet-smallz-4444-walked-models.json.gz',result)
    print('belts',len(records),'starts',starts,'stats',stats,'types',len(models))
    return result
if __name__=='__main__':collect()
