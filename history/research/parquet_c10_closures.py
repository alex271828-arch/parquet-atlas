"""Reconcile the unmarked pass-10 union and audit its physical belt incidences."""
from collections import Counter
from itertools import product

from parquet_c10_pass import P, V, X, Y, C, canonical
from parquet_c10_witnesses import physical_belts, nonfamily
from parquet_c20_collar import code
from parquet_z_trivalent_totals import OUT, read
from parquet_z_3344_paired_anchors import load, save

FAMILIES = {
    'uniform': (1,41,89,90),
    'PV': tuple(range(73,81)),
    'XY': (*range(82,89),91),
    'XYS': tuple(range(57,73))
}

def names():
    belts = {tuple(map(tuple,r['sectors'])):r['id'] for r in read('parquet-pass-10.json')['belts']}
    names={1:'(3,3,3)',41:'(3,4)',89:'(4,4)',90:'(4,5)'}
    for alpha,blocks in [('PV',dict(P=P,V=V)),('XYS',dict(X=X,Y=Y,S=C))]:
        for letters in product(alpha,repeat=5):
            if any(a==letters[j-1]=='S' for j,a in enumerate(letters)):
                continue
            i=belts[canonical(sum((blocks[n] for n in letters),()))]
            names.setdefault(i,''.join(letters))
    assert set(names)==set().union(*FAMILIES.values())
    return names

def base_ledger():
    ledger={}
    def add(k,hist,source):
        belts={int(j):n for j,n in hist.items()}
        if k in ledger:
            assert ledger[k]['belts']==belts,(k,source)
        else:
            ledger[k]=dict(belts=belts,source=source)
    def model(faces,source,key=None):
        k=code(faces)
        assert (key is None or k==key) and nonfamily(faces)
        add(k,Counter(b for _,b in physical_belts(faces)),source)
    archive=read('parquet-c10-archive.json.gz')
    for k,r in archive['models'].items():add(k,r['belts'],'archive')
    for k,r in read('parquet-c10-archive-inverse.json.gz').items():model(r['faces'],'inverse TT bevel',k)
    for k,r in read('parquet-c10-pv.json.gz')['models'].items():model(r['faces'],'PV search',k)
    for k,r in read('parquet-c10-antiprism-T.json')['models'].items():model(r['faces'],'three triangles',k)
    for k,r in read('parquet-c10-pent.json')['rectangle_pentagon']['models'].items():model(r['faces'],'rectangle and pentagon',k)
    for r in read('parquet-c10-collar.json')['rectangle_belt']['models']:model(r['faces'],'rectangle collar',r['type'])
    for row in read('parquet-c20-direct-caps.json')['rows']:
        if row['pair']==[3,4]:
            for r in row['realized'].values():model(r['faces'],'triangle and rectangle')
    return ledger,add,model

def residual():
    layers=read('parquet-c10-anchored-layers.json')
    result={}
    sums=Counter()
    terminals={}
    reverse_totals=Counter()
    reverse_terminals=set()
    for row in layers:
        i=row['id']
        if i not in (*FAMILIES['XY'],*FAMILIES['XYS']):
            continue
        for j in range(1,len(row['layers'])+1):
            d=load(OUT/'parquet-c10-residual-tt'/f'{i}-{j}.json.gz')
            b,l,ok,t=d['summary']
            assert (b,l)==(i,j) and ok==(not t.get('free') and not t['pending']) and t['pending']==0
            assert ok==((i,j)!=(91,1))
            check=load(OUT/'parquet-c10-residual-tt-reverse'/f'{i}-{j}.json.gz')
            ib,jb,done,rev=check['summary']
            assert (i,j,ok)==(ib,jb,done) and not rev['pending']
            assert set(check['models'])==set(d['models'])
            reverse_totals.update(rev)
            reverse_terminals.update(check['models'])
            result[f'{i}.{j}']=dict(forward=t,reverse=rev)
            sums.update(t)
            for k,r in d['models'].items():
                assert r['status']=='realized'
                terminals[k]=r
    assert len(result)==320 and len(terminals)==1
    assert reverse_terminals==terminals.keys()
    return dict(layers=result,tree_totals=sums,reverse_tree_totals=reverse_totals,models=terminals)

def finish():
    ledger,add,model=base_ledger()
    direct=residual()
    for k,r in direct['models'].items():model(r['faces'],'residual terminal',k)
    before=set(ledger)
    caps=read('parquet-c10-xys-caps.json.gz')
    for k,r in caps['models'].items():add(k,r['belts'],'cut cupola')
    assert all(set(ledger[k]['belts'])=={91} for k in ledger.keys()-before)
    index=names()
    ids=set(index)
    counts=Counter()
    physical=Counter()
    groups=Counter()
    strata=Counter()
    multiplicities=Counter()
    for k,r in ledger.items():
        m=r['belts']
        assert m and m.keys()<=ids
        counts.update(m.keys())
        physical.update(m)
        family=tuple(g for g,bs in FAMILIES.items() if set(bs) & m.keys())
        groups.update(family)
        strata['+'.join(family)]+=1
        multiplicities[sum(m.values())]+=1
    pv=read('parquet-c10-pv.json.gz')['by_belt']
    cap_control=read('parquet-c10-pent.json')
    controls={**pv,'41':cap_control['cap_types']['4'],'90':list(cap_control['rectangle_pentagon']['models']),
              '1':list(read('parquet-c10-antiprism-T.json')['models']),
              '89':[r['type'] for r in read('parquet-c10-collar.json')['rectangle_belt']['models']]}
    for i,keys in controls.items():assert set(keys)=={k for k,r in ledger.items() if int(i) in r['belts']}
    assert len(ledger)==sum(multiplicities.values())==sum(strata.values())
    from parquet_sixty_q27_three_triangle_regular_cores import references
    regular={}
    for name,title,fs,_ in references():
        full=[(r,(len(r),)*len(r)) for r in fs]
        if nonfamily(full):
            k=code(full)
            assert k in ledger,(name,k)
            regular[k]=name
    print('control regular reference models',len(regular),sorted(regular.values()))
    by_belt={i:dict(word=index[i],distinct_types=counts[i],physical_decagons=physical[i]) for i in sorted(index)}
    shells={name:set(keys) for name,keys in read('parquet-c10-archive-family-keys.json.gz')['sets'].items()}
    hosts=set().union(*shells.values())
    assert sum(map(len,shells.values()))==len(hosts) and hosts<=ledger.keys()
    structural={name:len(keys) for name,keys in shells.items()}
    for name,keys in shells.items():
        for k in keys:ledger[k]['family']=name
    base_pool=set()
    last=set()
    for k in ledger.keys()-hosts:
        m=set(ledger[k]['belts'])
        hits=m-{91}
        if hits:
            i,=hits
            assert i in {1,41,89,*FAMILIES['PV']}
            group='PV' if i in FAMILIES['PV'] else index[i]
            base_pool.add(k)
        else:
            assert m=={91} and k in caps['models']
            group='cut cupola on remaining caps'
            last.add(k)
        structural[group]=structural.get(group,0)+1
        ledger[k]['family']=group
    parents={caps['models'][k]['parent'] for k in last}
    standard=read('parquet-c10-archive-standards.json')['standard_keys']
    assert parents==base_pool|{standard['singly clipped pentagonal antiprism']}
    assert sum(structural.values())==len(ledger)
    assert set.union(*(set(r['belts']) for k,r in ledger.items() if k not in hosts))=={1,41,89,91,*FAMILIES['PV']}
    summary=dict(unmarked_nonfamily=len(ledger),physical_decagons=physical.total(),
        type_belt_incidences=counts.total(),distinct_belt_words=len(counts),by_belt=by_belt,
        disjoint_structural_families=structural,cut_cupola_remaining_parents=len(parents),
        distinct_by_family=dict(groups),family_intersections_exact=dict(strata),
        histogram_decagons_per_type=dict(sorted(multiplicities.items())),
        before_cut_cupola=len(before),additional_on_final_cap=len(ledger)-len(before),
        cut_cupola=dict(parents=caps['parent_types'],physical_choices=caps['physical_attachments'],
                        distinct_children=caps['distinct_children']),
        residual_tree=direct['tree_totals'],regular_controls=regular)
    save(OUT/'parquet-c10-residual-summary.json.gz',direct)
    save(OUT/'parquet-pass-10-closures.json.gz',dict(summary=summary,models=ledger))
    save(OUT/'parquet-pass-10-closure-counts.json',summary)
    return summary

if __name__=='__main__':
    if not __debug__: raise RuntimeError('Enable assertions for the audit.')
    s=finish()
    print({k:v for k,v in s.items() if k not in ('by_belt','regular_controls')})
    print([(r['word'],r['distinct_types']) for r in s['by_belt'].values()])
