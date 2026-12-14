"""Reconcile every pentagon marking with five quadrivalent vertices on the current budget."""
from collections import Counter
from parquet_c5_quad import OUT,BASE,load,save
from parquet_c5_witnesses import canonical,marks

def run():
    rows=load(BASE)['rows']
    index={tuple(map(tuple,r['ring'])):r['belt'] for r in rows}
    closure=load(OUT/'parquet-c5-quad-closures.json.gz')
    ledger={}; sources={}
    for src in ('witnesses','quad-closures','quad-caps','anchored-closures','anchored-frusta','core-models'):
        data=load(OUT/f'parquet-c5-{src}.json.gz'); models=data.get('models',data)
        for k,m in models.items():
            if m.get('status','realized')!='realized' or k in ledger:continue
            mk=m.get('marks')
            if mk is None:mk=marks(m['faces'])
            ids=tuple(sorted(index[tuple(map(tuple,w))] for j,w in mk if all(len(f)==3 for f in w)))
            if not ids:continue
            ledger[k]=ids;sources[k]=src
    hist=Counter(i for b in ledger.values() for i in set(b))
    assert all(rows[i-1].get('layers') for i in hist)
    return dict(angular=sum('bracket' in r for r in rows),rim_belts=sum(bool(r.get('layers')) for r in rows),
                layers=sum(len(r.get('layers',())) for r in rows),searched=len(closure['rows']),missing=closure['missing'],
                witnessed_belts=dict(sorted(hist.items())),witnessed_types=len(ledger),marks=ledger,
                first_sources=dict(Counter(sources.values())))
if __name__=='__main__':
    d=run();save(OUT/'parquet-c5-quad-totals.json.gz',d);print({k:v for k,v in d.items() if k!='marks'})
