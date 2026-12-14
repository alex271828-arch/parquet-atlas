"""Reconcile angular pentagon belts and actual unmarked pass-five witnesses.

The union uses the full canonical labelled dart map, forgetting the marked
pentagon and allowing reflection. An empty incidence list is an exclusion
only where the independent local search has certified one.
"""
import gzip
import json
from collections import Counter,defaultdict
from parquet_c5_witnesses import allowed,canonical,marks
from parquet_rim10_search_topology import map_code
from parquet_sixty_trivalent_sweep import fingerprint
from parquet_z_3344_paired_anchors import load,save
from parquet_z_trivalent_totals import OUT

def read(s):
    return load(OUT/('parquet-c5-'+s))

def indexed():
    a=read('anchored-belts.json')['belts']
    b=read('quad.json.gz')['rows']
    f=read('anchored-five.json.gz')['groups']
    h=read('five-angular.json.gz')
    rows={}
    def add(tag,i,r,category):
        key=canonical(tuple(map(tuple,r)))
        assert key not in rows
        rows[key]=dict(id=tag+str(i),fans=key,category=category,types=[])
    for i,r in enumerate(a,1):add('T',i,r,'trivalent, no degree five')
    for s in b:
        if 'bracket' in s:add('Q',s['belt'],s['ring'],'all degree four')
    for name,tag in [('strict_fixed','F'),('strict_free','U')]:
        for i,r in enumerate(f[name],1):add(tag,i,r,'trivalent and degree five')
    hs=[s for s in h if s['status']=='strict']
    for i,s in enumerate(hs,1):add('H',i,s['ring'],'degree five, no trivalent')
    assert len(rows)==900
    for s in read('anchored-layers.json.gz'):
        if not s['layers']:rows[canonical(tuple(map(tuple,a[s['id']-1])))]['excluded_by']='outer links'
    for s in b:
        if 'bracket' in s and not s['layers']:
            rows[canonical(tuple(map(tuple,s['ring'])))]['excluded_by']='outer links'
    for s in read('five-rims-coupled-8.json.gz'):
        if not s['open_cells']:
            rows[canonical(tuple(map(tuple,s['ring'])))]['excluded_by']='coupled rim constraints'
    return rows

def reconcile():
    angular=indexed()
    archive=read('witnesses.json.gz')
    models={};incidence=defaultdict(set);first=Counter()
    def merge(src,items):
        for k,r in items.items():
            if r.get('status','realized')!='realized':continue
            if k in models and src in models[k]['sources']:continue
            fs=r['faces']
            assert allowed(fs)
            c=map_code(fs,None)
            assert k==fingerprint(c)
            if k in models:
                assert c==models[k]['dart_code']
                models[k]['sources'].append(src)
                continue
            mm=[(i,angular[fan]['id']) for i,fan in marks(fs)]
            assert mm
            for _,m in mm:incidence[m].add(k)
            models[k]=dict(id=k,faces=fs,pentagon_marks=mm,dart_code=c,sources=[src])
            first[src]+=1
    merge('archive and regular-faced controls',archive['models'])
    merge('Q27 openings',read('core-models.json.gz'))
    for name,label in [('quad-closures','quadrivalent growth'),('quad-caps','decagonal cap replacement'),('anchored-closures','anchored growth'),('anchored-frusta','pentagonal frusta')]:
        path=OUT/f'parquet-c5-{name}.json.gz'
        if path.exists():
            data=load(path)
            merge(label,data['models'])
    # A closed and exactly realized terminal remains a witness when its
    # originating layer still has other continuations awaiting a verdict.
    folder=OUT.parent/'tmp'/'parquet-c5-anchored'
    for path in sorted(folder.glob('*.json.gz')):
        src='pentavalent anchored growth' if path.name.startswith(('five-','grow-','arc-')) else 'anchored growth'
        merge(src,load(path).get('models',{}))
    quad_dir=OUT.parent/'tmp'/'parquet-c5-quad'
    for path in sorted(quad_dir.glob('*.json.gz')):
        merge('quadrivalent growth',load(path).get('models',{}))
    conditional=read('conditional.json.gz')['models']
    merge('published conditional-edge catalogue',conditional)
    standards=archive['standards']
    report={}
    for r in angular.values():
        r['types']=sorted(incidence[r['id']])
        r['witnesses']=len(r['types'])
        r['outside_standard']=len(set(r['types'])-standards.keys())
        assert not (r.get('excluded_by') and r['types']),r['id']
        report[r['id']]=r
    # A lower-valent pentagon encountered in the U search can only transfer
    # to an exhausted marked class. arc-final checks Q932 explicitly.
    by_five=read('five-verdicts.json.gz')['belts']
    exact_five=read('anchored-five-closures.json.gz')
    assert exact_five['angular']==14 and not exact_five['closing']
    open_quad={i for i,j in read('quad-totals.json.gz')['missing']}
    checks=OUT.parent/'tmp'/'parquet-c5-anchored'
    arc_rims={s['id']:s for s in read('arc-rims-6.json.gz')}
    for path in (OUT.parent/'tmp'/'parquet-c5-arc-rims-12').glob('*.json.gz'):
        s=load(path)
        if not s['open']:arc_rims[s['id']]=s
    for k,r in report.items():
        i=int(k[1:]);tag=k[0]
        if tag=='H':
            h=by_five[i-1];assert h['number']==i
            finished=h['status'].startswith('excluded')
            if finished:r['exclusion']=h['status']
        elif tag=='U':
            checked=checks/f'arc-final-{i}-0.json.gz'
            done=load(checked) if checked.exists() else None
            if done is None:
                prior=checks/f'arc-{i}-0.json.gz'
                if prior.exists():
                    prev=load(prior)
                    if not prev['stats'].get('other_low_pentagon'):done=prev
            finished=not arc_rims[i]['open'] or (done is not None and not done['free'] and not done['stats']['pending'])
        else:
            finished=tag in ('F','T') or (tag=='Q' and i not in open_quad)
        r['closure_status']=('exhausted with closures' if r['types'] else 'excluded') if finished else (
                'witnessed with further closures open' if r['types'] else 'open')
        if tag=='F':assert not r['types']
    data=list(sorted(models.values(),key=lambda r:r['id']))
    for r in data:del r['dart_code']
    tiers={}
    for category in dict.fromkeys(r['category'] for r in report.values()):
        rows=[r for r in report.values() if r['category']==category]
        kk=set().union(*(set(r['types']) for r in rows))
        tiers[category]=dict(angular=len(rows),closing=sum(bool(r['types']) for r in rows),
                             witnessed_types=len(kk),excluded=sum(r['closure_status']=='excluded' for r in rows),
                             unfinished=sum('open' in r['closure_status'] for r in rows))
    profiles=Counter()
    for row in data:
        if row['id'] in standards:continue
        words=[w for _,w in row['faces'] if len(set(w))>1]
        az={('Z' if any(a==b for a,b in zip(w,w[1:]+w[:1])) else 'A') for w in words}
        profiles['+'.join(sorted(az)) if az else 'constant']+=1
    assert profiles['constant']==len(archive['regular_faced'])
    assert {r['id'] for r in data if any(3 in w and 6 in w for _,w in r['faces'])
            and not any(3 in w and 6 in w and any(a==b for a,b in zip(w,w[1:]+w[:1])) for _,w in r['faces'])}==set(conditional)
    summary=dict(no_trapezoid_types=len(conditional)+len(archive['regular_faced'])+len(standards),
        conditional_edge_reference='https://tupelo-schneck.org/polyhedra/index.html',status='partial',angular_belts=len(report),closing_belts=sum(bool(r['types']) for r in report.values()),
        witnessed_types=len(models),outside_standard=len(models)-len(standards),standards=standards,
        regular_faced=archive['regular_faced'],by_category=tiers,first_source=first,by_face_profile_outside_standard=profiles,
        allowed_words=[[3]*3,[4]*4,[5]*5,[3,3,6,6],[3,6,3,6]],belts=report)
    return summary,data


if __name__=='__main__':
    summary,data=reconcile()
    save(OUT/'parquet-pass-5.json',summary)
    rows=b''.join(json.dumps(v,separators=(',',':')).encode()+b'\n' for v in data)
    path=OUT/'parquet-pass-5-maps.jsonl.gz'
    path.write_bytes(gzip.compress(rows,mtime=0))
    assert gzip.decompress(path.read_bytes())==rows
    print({k:v for k,v in summary.items() if k not in ('belts','regular_faced','standards')},flush=True)
