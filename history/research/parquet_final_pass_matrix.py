"""Cross the 13 Atlas families with all 28 original first-face passes.

Run python3.10 research/parquet_final_pass_matrix.py [--replay].
--replay rebuilds both the original ledger and the post-B contraction register
from their sources, without writing to either register. No Atlas edits.
"""
from collections import Counter, defaultdict
from pathlib import Path
import csv
import gzip
import json
import sys

from parquet_dodecahedron_without_decagons import decagon_free_dodecahedra
from parquet_face_domains import canonical_face
from parquet_sixty_trivalent_sweep import fingerprint

BASE=Path(__file__).resolve().parents[1]
OUT=BASE/'output'
APP=OUT/'dodecahedral-explorer/dist'
REG=OUT/'parquet-atlas-remainder'
B=OUT/'parquet-pass-b-union'
NAMES=['Decorated dodecahedra','Paired rotundas','Midpoint cuts of the icosahedron',
       'Beveled paired rotundas','Beveled icosahedral cuts','Pentagonal wheels and extensions',
       'Two disjoint diamonds','One diamond and extensions','No pentagon contacts',
       'Paths and disjoint paths','Triangles and extensions','Prisms and slabs',
       'Cycles, prisms and antiprisms']


def load(file):
    with (gzip.open if file.suffix=='.gz' else open)(file,'rt') as stream:
        return json.load(stream)


def table(file):
    with file.open(newline='') as stream:
        return list(csv.DictReader(stream))


def site(stub):
    return json.loads((APP/(stub+'-data.js')).read_text().split('=',1)[1].strip().rstrip(';'))


def words(code):
    seen=set()
    for i in range(len(code)):
        if i in seen:continue
        seq=[]
        d=i
        while d not in seen:
            seen.add(d)
            k,d,_=code[d]
            seq.append(k)
        assert d==i
        yield tuple(seq)


def matrix(replay=False):
    ledger=load(OUT/'parquet-grand-reconciliation.json')
    roots=load(OUT/'parquet-construction-roots.json.gz')
    if replay:
        import parquet_grand_reconciliation as old
        import parquet_construction_roots as contractions
        assert old.reconcile()==ledger
        assert contractions.catalogue()==roots
    late=roots['types']
    names=[x['name'] for x in ledger['passes']]
    totals=[x['types'] for x in ledger['passes']]
    assert len(names)==len(set(names))==28 and names[16]=='B'
    priority={canonical_face(tuple(x['word'])):j for j,x in enumerate(ledger['passes'])}
    def first(angles):
        return names[min(priority.get(canonical_face(tuple(w)),len(names)) for w in angles)]
    rows=defaultdict(Counter)
    # Reassign the 155 early Atlas models by reading the actual face cycles.
    prisms=site('prisms')['types']
    early={x['id'] for x in prisms}
    assert len(early)==len(prisms)==155
    for x in prisms:
        sector=first(x['angles'])
        assert sector==x['seed'] and sector in names[:16]
        rows[12][sector]+=1
    assert rows[12]=={r['pass']:int(r['types']) for r in table(REG/'early-passes.csv')}

    # Dodecahedral singletons in pass B, the four C10 recipes, and six C5 cases.
    union=load(B/'ordinary-core-union.json')
    fibers=union['fibers']
    cls=load(B/'classification.json')
    chapter=load(B/'dodecahedral-chapter.json')
    rows[1]['B']=union['dodecahedral_singleton_cores']
    assert rows[1]['B']==chapter['distinct_types']==cls['by_disjoint_construction_source']['dodecahedral']
    assert rows[1]['B']==chapter['ordinary_count']+chapter['single_center_modes']+sum(chapter['exceptional_counts'].values())
    c10={}
    with gzip.open(OUT/'parquet-pass-10-maps.jsonl.gz','rt') as src:
        header=json.loads(next(src))
        for r in map(json.loads,src):
            uid=r['key']
            assert uid not in c10
            c10[uid]=r['family']
            code=tuple(map(tuple,r['darts']))
            assert fingerprint(code)==uid
            assert first(words(code))=='C10'
            if r['family'] in roots['skipped_dodecahedral_C10']:
                rows[1]['C10']+=1
                assert uid not in late
            else:assert late[uid]['sector']=='C10'
    assert Counter(c10.values())==header['families']
    assert rows[1]['C10']==sum(roots['skipped_dodecahedral_C10'].values())
    small=load(OUT/'parquet-host-decoder/icosahedron-without-trapezoids.json')['types']
    c5=set(decagon_free_dodecahedra())|{k for k,r in small.items() if 'dodecahedral' in r['catalogue']}
    assert len(c5)==6
    assert not early.intersection(late.keys()|c10.keys())

    # Assign every other ordinary core to exactly one Atlas family.
    atlas_owner={}
    def own(i,cores):
        for uid in cores:
            assert uid not in atlas_owner,(uid,i,atlas_owner.get(uid))
            atlas_owner[uid]=i
    own(1,c5)
    joined=load(B/'double-wheel-vertex-families.json')['families']
    own(2,(c for family in joined.values() for c in family['choices']))
    own(3,(c['id'] for c in load(OUT/'parquet-core-seed-search/icosahedral-cuts.json')['types'] if c['midpoint_type']))
    br=site('br')
    bi=site('bi')['rows']
    own(4,(r[4] for r in br))
    own(5,(r[6] for r in bi))
    cross=load(OUT/'parquet-beveled-icosahedral-crosswalk.json')
    assert {r['core']:(r['sector'],r['pass_B']) for r in cross}=={r[6]:(r[7],r[8]) for r in bi}
    core_rows=table(REG/'ordinary-cores.csv')
    shapes={int(r['shape']):r for r in table(REG/'contact-shapes.csv')}
    by_shape={k:i for i,a,b in [(6,1,2),(7,3,3),(8,4,7),(9,23,23),(10,8,13),(11,14,17),(13,18,22)] for k in range(a,b+1)}
    assert len(by_shape)==len(shapes)==23
    for r in core_rows:
        own(by_shape[int(r['shape'])],[r['core']])
    assert set(atlas_owner)==set(fibers)|{r['core'] for r in late.values()}
    per_core=defaultdict(Counter)
    by_source=Counter()
    for uid,f in fibers.items():
        assert sum(f['disjoint_counts'].values())==f['types']
        by_source.update(f['disjoint_counts'])
        rows[atlas_owner[uid]]['B']+=f['types']
        per_core[uid]['B']=f['types']
    assert by_source==union['disjoint_weight_sums']
    by_source['dodecahedral']=rows[1]['B']
    assert by_source==cls['by_disjoint_construction_source']
    for uid,r in late.items():
        owner=atlas_owner[r['core']]
        if owner==1:assert uid in c5 and r['sector']=='C5'
        rows[owner][r['sector']]+=1
        per_core[r['core']][r['sector']]+=1
    for r in table(OUT/'parquet-remaining-cores.csv'):
        uid=r['core']
        i=atlas_owner[uid]
        assert {4:'paired_rotundas',5:'icosahedron'}.get(i,'other')==r['construction']
        assert per_core[uid]['B']==int(r['pass_B']) and per_core[uid].total()==int(r['types'])
    for r in br:
        assert per_core[r[4]].total()==sum(r[3])
    for r in bi:
        assert per_core[r[6]].total()==sum(r[5]) and per_core[r[6]]['B']==r[8]
    check_shapes=defaultdict(Counter)
    for r in core_rows:
        counts=per_core[r['core']]
        assert counts==Counter({s:int(r[s]) for s in names[16:]}) and counts.total()==int(r['types'])
        check_shapes[int(r['shape'])].update(counts)
    for k,r in shapes.items():
        assert check_shapes[k]==Counter({s:int(r[s]) for s in names[16:]}) and check_shapes[k].total()==int(r['types'])
    for i in (9,13):
        direct=site({9:'no-contacts',13:'cycles'}[i])['types']
        assert {c['id'] for c in direct}=={uid for uid,k in atlas_owner.items() if k==i}
        assert rows[i]==Counter(c['pass' if i==9 else 'sector'] for c in direct)

    # Audit row sums using the shipped site, including the separate bare dodecahedron.
    sizes=[1+sum(sum(x['counts']) for g in site('atlas')['groups'].values() for x in g),
           sum(sum(r[5]) for r in site('rot')['rows']),sum(sum(r['by_openings']) for r in site('ico')['cores']),
           sum(sum(r[3]) for r in br),sum(sum(r[5]) for r in bi)]
    for name in ('wheel','diamond','one','no-contacts','paths','triangles','prisms','cycles'):
        d=site(name)
        sizes.append(len(d['types']) if isinstance(d,dict) else sum(len(c['masks']) for f in d for c in f['cores']))
    array=[[rows[i][s] for s in names] for i in range(1,14)]
    assert [sum(r) for r in array]==sizes
    assert [sum(c) for c in zip(*array)]==totals
    assert sum(sizes)==sum(totals)==ledger['grand_total']==53319718
    tree=load(OUT/'parquet-construction-tree.json')['tree']
    for i,j in [(1,0),(2,1),(3,2),(12,4)]:
        assert rows[i]==tree['children'][j]['by_pass']
    assert sum((rows[i] for i in range(4,14) if i!=12),Counter())==sum((Counter(tree['children'][j]['by_pass']) for j in (3,5)),Counter())
    return dict(passes=names,rows=array,totals=totals,families=NAMES,row_totals=sizes,grand_total=sum(sizes),
          scope=ledger['scope'],angle_words=[r['word'] for r in ledger['passes']],
          core_counts_excluding_dodecahedra_and_early=[sum(1 for k in atlas_owner.values() if k==i) if i not in (1,12) else None for i in range(1,14)],
          pass_B_core_counts_excluding_dodecahedra=[sum(1 for k in fibers if atlas_owner[k]==i) if i not in (1,12) else None for i in range(1,14)],
          contraction_register_types=len(late),replayed_registers=replay)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    result=matrix('--replay' in sys.argv)
    (BASE/'tmp/final-pass.json').write_text(json.dumps(result,indent=2)+'\n')
    for name,r in zip(NAMES,result['rows']):
        print(name,sum(r),r[16:])
