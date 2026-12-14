"""One verdict per strict all-nontrivalent pentagon belt containing a five-link."""
from collections import Counter,defaultdict
from parquet_c5_five_rims import OUT,load,save,data,V
from parquet_c5_witnesses import marks

def run():
    rings=data();witnesses=defaultdict(set)
    models=load(OUT/'parquet-c5-witnesses.json.gz')['models']
    for key,model in models.items():
        for _,r in model['marks']:
            witnesses[tuple(map(tuple,r))].add(key)
    for key,model in load(OUT/'parquet-c5-core-models.json.gz').items():
        for _,r in marks(model['faces']):witnesses[r].add(key)
    all_rims=load(OUT/'parquet-c5-five-rims-coupled-8.json.gz')
    anchors={r['number']:r for r in load(OUT/'parquet-c5-five-anchored-lengths.json.gz')}
    noanchors={r['number']:r for r in load(OUT/'parquet-c5-five-rim-no-anchors.json.gz')}
    exact_path=OUT/'parquet-c5-five-anchored-exact.json.gz'
    exact={r['number']:r for r in load(exact_path)} if exact_path.exists() else {}
    cycles=OUT/'parquet-c5-five-anchored-rim-cycle.json.gz'
    finite_done=load(cycles) if cycles.exists() else None
    ledger=[]
    for i,(r,d) in enumerate(zip(rings,all_rims,strict=True),1):
        assert d['number']==i and tuple(map(tuple,d['ring']))==r
        row=dict(number=i,ring=r,five_links=r.count(V),surviving_rim_boxes=len(d['open_cells']),
                 witnessed_keys=sorted(witnesses[r]))
        if not d['open_cells']:
            row['status']='excluded by whole-face exposed rim'
        elif i in anchors:
            fixed=anchors[i]['anchors'];free=noanchors[i]['open_cells']
            row.update(discrete_outer_spokes_after_lengths=len(fixed),unanchored_boxes=len(free))
            if i in exact:
                row.update(discrete_fold_tuples=len(exact[i]['groups']),
                           discrete_first_layers=sum(len(v['layers']) for v in exact[i]['groups']))
                fixed=exact[i]['groups']
                if finite_done is not None:
                    row['discrete_layers_with_consistent_rim']=sum(1 for v in finite_done if v['number']==i and v['possible'])
                    fixed=row['discrete_layers_with_consistent_rim']
            row['status']='open' if fixed or free else 'excluded by outer-spoke alternatives'
        else:row['status']='open'
        if row['witnessed_keys']:
            assert row['status']=='open'
            row['status']='closure witnessed, further closures open'
        ledger.append(row)
    hist=Counter(row['status'] for row in ledger)
    open_ids=[r['number'] for r in ledger if not r['status'].startswith('excluded')]
    save(OUT/'parquet-c5-five-verdicts.json.gz',dict(status_counts=hist,open_ids=open_ids,belts=ledger))
    print(hist)
    for q in ledger:
        if q['witnessed_keys']:print(q['number'],len(q['witnessed_keys']))
    print('additional exclusions', [r['number'] for r in ledger if 'alternatives' in r['status']])
if __name__=='__main__':run()
