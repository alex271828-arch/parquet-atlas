"""Reconcile pass 8 by unmarked angle-labelled maps and reread every octagon."""
from collections import Counter, defaultdict
import gzip
import json

from parquet_c8_archive import ALLOWED, BASE, canonical, code, marks, standard_examples
from parquet_rim10_search_topology import map_code
from parquet_c10_dimer_cycle import verify_partition
from parquet_sixty_q27_three_triangle_regular_cores import references
from parquet_z_3344_paired_anchors import load, save
from parquet_z_trivalent_totals import OUT

def read(part):
    return load(OUT/f'parquet-c8-{part}')

def reconcile():
    anchored=read('anchored-belts.json')
    angular=anchored['belts']+read('quad-monomers.json.gz')['all_angular']
    ids={canonical(tuple(map(tuple,r))):j for j,r in enumerate(angular,1)}
    assert len(ids)==len(angular)==53
    archived=read('archive.json.gz')
    cubes=read('archive-cube.json.gz')['models']
    first=read('anchored-closures.json.gz')
    assert set(first['free'])=={'43.1'} and len(first['layers'])==614
    cups=read('cut-cupola.json.gz')
    inv=archived['inverses']
    assert inv.keys()<=cubes.keys()
    quad=read('quad-dimer-cycle.json.gz')
    windows=read('quad-dimer-windows.json')
    resolved=[*windows['fixed'],*windows['common_pin']]
    assert not quad['unresolved']
    assert {tuple(e) for e in quad['individual']}=={tuple(e) for e in resolved}
    verify_partition(quad['excluded']+resolved)
    assert len(quad['excluded'])==522 and len(resolved)==8
    cases=['TTTT','TTTZ','TTZZ','TZTZ','TZZZ','ZZZZ']
    final={w:read(f'dimer-grown-{w}.json.gz') for w in cases}
    assert [w for w,r in final.items() if r['models']]==['TTTT','ZZZZ']
    assert all(len(final[w]['models'])==1 for w in ('TTTT','ZZZZ'))
    assert set(final['TTTT']['models'])==set(read('dimer-square.json.gz')['models'])
    assert set(final['ZZZZ']['models'])==set(read('dimer-square-opened.json.gz')['models'])
    upper=read('dimer-upper.json.gz')
    assert {w for w,r in upper.items() if r['survive']}=={'TTTT','ZZZZ'}
    assert not read('triple-Z.json.gz')['models']
    assert not read('quad-monomers.json.gz')['models'] and not read('quad-exceptional.json')['models']
    special={code(fs):name for name,fs in standard_examples().items()}
    models={}
    origins=defaultdict(list)
    def add(k,fs,origin):
        assert all(tuple(w) in ALLOWED for _,w in fs) and any(tuple(w)==BASE for _,w in fs)
        assert code(fs)==k
        if k in models:
            assert map_code(fs,None)==map_code(models[k],None)
        else:models[k]=fs
        origins[k].append(origin)
    for origin,rows in [('archived trapezoid',archived['models']),('cube construction',cubes),
        ('inverse bevel',inv),('direct anchored',first['models']),
        ('three-triangle belt',read('triple-T.json.gz')['models']),('cut cupola',cups['models'])]:
        for k,r in rows.items():
            assert r.get('status','realized')=='realized'
            add(k,r['faces'],origin)
    for w,r in final.items():
        for k,m in r['models'].items():
            assert m['status']=='realized'
            add(k,m['faces'],f'four dimers: {w}')
    for name,fs in standard_examples().items():add(code(fs),fs,name)
    # A surface with constant face words has a regular-faced representative.
    regular={}
    for name,title,rs,_ in references():
        fs=[(r,(len(r),)*len(r)) for r in rs]
        if any(w==BASE for _,w in fs) and all(w in ALLOWED for _,w in fs):
            k=code(fs)
            assert k in models
            regular[k]=name
    files=[];belts=defaultdict(list); profiles=Counter(); multiplicity=Counter()
    z=(3,3,6,6);a=(3,6,3,6)
    for k,fs in sorted(models.items()):
        seats=[(i,ids[r]) for i,r in marks(fs)]
        incidence=Counter(j for _,j in seats)
        for j in incidence:belts[j].append(k)
        mixed={min(w[j:]+w[:j] for j in range(len(w))) for _,raw in fs
               if len(set(w:=tuple(raw)))>1}
        assert mixed<={z,a}
        if k not in special:
            assert (not mixed)==(k in regular)
            profiles[''.join(letter for letter,word in [('Z',z),('A',a)] if word in mixed) or 'equiangular']+=1
            multiplicity[len(seats)]+=1
        files.append(dict(type=k,faces=fs,octagon_marks=seats,origins=origins[k],
            standard_family=special.get(k),regular_faced_control=regular.get(k)))
    rows=[]
    for j,r in enumerate(angular,1):
        degrees={len(f)+1 for f in r}
        family='trivalent' if degrees=={3} else 'quadrivalent' if degrees=={4} else 'mixed'
        rows.append(dict(belt=j,ring=r,degree_class=family,types=sorted(set(belts[j])-special.keys()),
                         standards=sorted(set(belts[j])&special.keys())))
    groups={}
    for family in ('trivalent','mixed','quadrivalent'):
        part=[r for r in rows if r['degree_class']==family]
        groups[family]=dict(angular=len(part),realized_nonfamily=sum(bool(r['types']) for r in part),
              distinct_nonfamily=len({k for r in part for k in r['types']}))
    cube=set(cubes); cup=set(cups['models'])
    nf=models.keys()-special.keys()
    assert cube|cup<=nf
    assert sum(multiplicity.values())==sum(profiles.values())==len(nf)
    report=dict(allowed_constants=[3,4,5,6,8],allowed_mixed=[z,a],unmarked_nonfamily=len(nf),
      standard_types=special,including_standard=len(models),face_profiles=profiles,octagon_multiplicity=multiplicity,
      endpoint_cycles=anchored['endpoint']['up_to_dihedral'],adjacent_cycles=anchored['local']['up_to_dihedral'],
      cyclic_belts=len(ids),degree_classes=groups,regular_faced_controls=regular,
      cube_types=len(cube),cut_cupola_types=len(cup),intersection=len(cube&cup),
      outside_both=sorted(nf-cube-cup),dimer_bracelets={w:list(r['models']) for w,r in final.items()},belts=rows)
    return report,files

if __name__=='__main__':
    summary,records=reconcile()
    save(OUT/'parquet-pass-8.json',summary)
    target=OUT/'parquet-pass-8-maps.jsonl.gz'
    data=''.join(json.dumps(r,separators=(',',':'))+'\n' for r in records).encode()
    target.write_bytes(gzip.compress(data,mtime=0))
    assert [json.loads(line) for line in gzip.decompress(target.read_bytes()).splitlines()]==json.loads(json.dumps(records))
    print({k:v for k,v in summary.items() if k in ('degree_classes','face_profiles','octagon_multiplicity','including_standard')})
