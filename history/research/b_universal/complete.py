"""Union of the disjoint pass B branches. Optional post hoc comparison only."""
from collections import Counter,defaultdict
from multiprocessing import get_context
import argparse,json
from census import CoreTopology,OUT,load_maps,dump_maps,summary,phase
from from_z import base
from wheels import fingerprint
from length_test import matrix,feasible

def kind(d):
    t=CoreTopology(d)
    if max(t.label)>6:return 'C'+str(max(t.label))
    cols,slots=matrix(t)
    verdict=feasible(cols,set(range(len(cols)-len(slots))),set(slots.values()))
    small=all(len(f)<=4 or t.label[f[0]]==5 for f in t.faces)
    return ('five' if small else 'seven')+(' positive' if verdict else ' nonmetric')

def read(p):
    return json.loads(p.read_bytes())

def collect(pool):
    counts={}
    parents={}
    sources={'seven': ('five positive','five nonmetric','seven positive','seven nonmetric'),
             'eight': ('C8',), 'ten': ('C10',)}
    for name,kinds in sources.items():
        path=OUT/name
        small=name=='seven'
        cs=load_maps(path/('certified.json.gz' if small else 'cores.json.gz' if name=='eight' else 'survivors.json.gz'))
        bs=load_maps(path/('contributing-bases.json.gz' if small else 'bases.json.gz'))
        assert not cs.intersection(counts)
        if name=='eight':
            assert all(not CoreTopology(c).pentagons for c in cs)
            cnt={c:1 for c in cs}
        else:
            table=read(path/'openings.json')
            assert set(table)=={fingerprint(c) for c in cs} and len(table)==len(cs)
            cnt={}
            for c in cs:
                r=table[fingerprint(c)]
                assert r['group']==len(r['fixed']) and sum(r['fixed'])==r['types']*r['group']>0
                cnt[c]=r['types']
        assert set(map(kind,bs))<=set(kinds)
        back=dict(zip(cs,pool.imap(base,cs,chunksize=12),strict=True))
        assert set(back.values())==bs
        assert not set(parents.values()).intersection(bs)
        parents.update(back)
        counts.update(cnt)
    for r in read(OUT/'c20.json')['cores']:
        c=tuple(map(tuple,r['darts']))
        assert c not in counts and fingerprint(c)==r['id'] and max(c)[0]>=12
        assert 10 not in CoreTopology(c).label
        assert len(set(r['types']))==r['count']
        counts[c]=r['count']
        parents[c]=base(c)
    return counts,parents

def rollup(cnt,parents,key):
    rows=defaultdict(Counter)
    for b in set(parents.values()):rows[key[b]]['bases']+=1
    for c,d in parents.items():rows[key[d]].update(cores=1,types=cnt[c])
    return rows

def assemble(pool):
    counts,parents=collect(pool)
    folder=OUT/'complete'
    folder.mkdir(exist_ok=True)
    bs=sorted(set(parents.values()))
    cs=sorted(counts)
    assert len(set(map(fingerprint,cs)))==len(cs)
    ind={b:i for i,b in enumerate(bs)}
    dump_maps(folder/'bases.json.gz',bs)
    dump_maps(folder/'cores.json.gz',cs)
    rows=rollup(counts,parents,{b:kind(b) for b in bs})
    with (folder/'fibres.tsv').open('w') as f:
        print('core_index','ordinary_base_index','openings','core_sha256',sep='\t',file=f)
        for i,c in enumerate(cs):
            print(i,ind[parents[c]],counts[c],fingerprint(c),sep='\t',file=f)
    paired=sorted(load_maps(OUT/'ten/paired.json.gz'))
    assert not set(paired).intersection(bs)
    table=read(OUT/'ten/bevels.json')
    assert len(table)==len(paired) and set(table)==set(map(fingerprint,paired))
    for c in paired:
        assert base(c)==c
        x=table[fingerprint(c)]
        a,b,v=map(sum,zip(*x['fixed']))
        n=x['group']
        assert n==len(x['fixed']) and v==x['types']*n>0
        assert (v-b,v-a,a+b-v)==tuple(x[k]*n for k in ('T22_only','Q25_only','both'))
    dec={k:sum(x[k] for x in table.values()) for k in ('types','T22_only','Q25_only','both')}
    dump_maps(folder/'all-bases.json.gz',set(bs)|set(paired))
    with (folder/'bases.tsv').open('w') as f:
        print('all_base_index','ordinary_base_index','branch','cores','types','base_sha256',sep='\t',file=f)
        by=Counter(parents.values())
        num=Counter()
        for c,d in parents.items():num[d]+=counts[c]
        for i,b in enumerate(sorted(set(bs)|set(paired))):
            if b in by:
                print(i,ind[b],kind(b),by[b],num[b],fingerprint(b),sep='\t',file=f)
            else:
                m=table[fingerprint(b)]['types']
                print(i,'','decorated',m,m,fingerprint(b),sep='\t',file=f)
    summary(folder/'result.json',dict(branches=rows,ordinary=dict(bases=len(bs),cores=len(cs),
           types=sum(counts.values())),decorated=dict(bases=len(paired),**dec),
           bases=len(bs)+len(paired),pass_B=sum(counts.values())+dec['types']))
    return counts,parents

def compare(counts,parents):
    from wheels import controls
    dec=read(OUT/'complete/result.json')['decorated']
    independent=read(OUT/'decorated/burnside.json')['orbits']
    assert independent['with_B']==dec['types']
    assert all(independent[k]==dec[k] for k in ('T22_only','Q25_only','both'))
    assert set(counts)==set(controls())
    assert set(parents.values())==load_maps(OUT/'bases.json.gz')
    fibers=read(OUT.parent/'parquet-pass-b-union/ordinary-core-union.json')['fibers']
    assert {fingerprint(c):v for c,v in counts.items()}=={k:v['types'] for k,v in fibers.items()}
    small=load_maps(OUT/'seven/contributing-bases.json.gz')
    seven={b for b in small if kind(b).startswith('seven')}
    for branch,token in (('from-z','five positive'),('five','five nonmetric')):
        bases=load_maps(OUT/branch/'contributing-bases.json.gz')
        assert bases=={b for b in small-seven if kind(b)==token}
        assert {c for c,b in parents.items() if b in bases}==load_maps(OUT/branch/'certified.json.gz')
    inside=load_maps(OUT/'mirrors/two/contributing-bases.json.gz')
    outside=load_maps(OUT/'mirrors/other/contributing-bases.json.gz')
    assert seven==inside|outside and not inside&outside
    def label(b):
        t=CoreTopology(b)
        words={''.join(str(t.label[d]) for d in f) for f in t.faces}
        return ('B' if any(len(s)==5 and '3' in s for s in words) else '')+('H' if '666666' in words else '')
    data={}
    for key,bs in [('on_mirrors',inside),('off_mirrors',outside)]:
        back={c:b for c,b in parents.items() if b in bs}
        assert set(back)==load_maps(OUT/'mirrors'/('two' if key=='on_mirrors' else 'other')/'certified.json.gz')
        data[key]=rollup(counts,back,{b:label(b) for b in bs})
    ordinals={b:i for i,b in enumerate(sorted(set(parents.values())))}
    names={'333':'T','4444':'R','55555':'P','666666':'H','3366':'Z','3636':'A','36666':'B'}
    with (OUT/'complete/cases-101.tsv').open('w') as f:
        print('ordinary_base_index','branch','vertices','edges','faces','T','R','P','A','Z','B','H',
              'cores','types','base_sha256',sep='\t',file=f)
        for b in sorted(outside,key=lambda b:(label(b),len(b),b)):
            t=CoreTopology(b)
            inventory=Counter()
            for face in t.faces:
                w=''.join(str(t.label[x]) for x in face)
                inventory[names[min(w[i:]+w[:i] for i in range(len(w)))]]+=1
            values=[counts[c] for c in parents if parents[c]==b]
            print(ordinals[b],label(b),len(t.stars),len(b)//2,len(t.faces),
                  *(inventory[k] for k in 'TRPAZBH'),len(values),sum(values),fingerprint(b),sep='\t',file=f)
    summary(OUT/'complete/comparison.json',dict(exact_core_set=True,exact_base_set=True,
           each_multiplicity_equal=True,seven=data))

if __name__=='__main__':
    if not __debug__:raise RuntimeError('assertions required')
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--compare',action='store_true')
    p.add_argument('--workers',type=int,default=5)
    a=p.parse_args()
    phase.install()
    with get_context('fork').Pool(a.workers) as pool:
        r=assemble(pool)
    if a.compare:compare(*r)

