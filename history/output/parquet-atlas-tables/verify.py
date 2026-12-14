"""Run with Python 3.10+ in the unpacked tables directory. Uses only the standard library."""
import csv
from pathlib import Path
from collections import Counter
if not __debug__:
    raise SystemExit('Enable assertions to run these checks.')
here = Path(__file__).resolve().parent
def read(name):
    with (here / (name + '.csv')).open(encoding='utf-8', newline='') as source:
        return list(csv.DictReader(source))
def add(rows, field='types'):
    return sum(int(r[field]) for r in rows)
def belongs(rows, number):
    return [r for r in rows if r['number'] == str(number)]
f, parts, matrix, words, shapes, cores, later = map(read, [
    'families', 'subdivisions', 'pass-matrix', 'pass-words', 'graph-shapes', 'ordinary-cores', 'later-map-ids'])
total=matrix.pop()
ps=[w['pass'] for w in words]
assert len(f)==len(matrix)==13 and len(set(ps))==len(ps)==28 and ps[16]=='B'
assert len(parts)==232 and len(set((r['number'],r['construction'],r['parameter']) for r in parts))==len(parts)
assert all(int(r['types'])>0 for r in parts)
assert add(f)==add(parts)==add(matrix)==add(words)==int(total['types'])==53319718
assert len(cores)==len({r['core_id'] for r in cores})==7322 and add(cores)==30354258
assert len(later)==len({r['map_id'] for r in later})==66948
assert len(shapes)==len({r['shape'] for r in shapes})==23 and add(shapes)==55987
assert sum(int(r['B'])>0 for r in cores)==6373
assert add([r for r in cores if int(r['B'])>0])-add(cores,'B')==17370
for w in words:
    p=w['pass']
    assert add(matrix,p)==int(w['types'])==int(total[p])
for i,(r,row) in enumerate(zip(f,matrix),1):
    assert r['number']==row['number']==str(i) and r['family']==row['family']
    assert int(r['types'])==int(row['types'])==add(belongs(parts,i))==sum(int(row[p]) for p in ps)
    assert int(r['early'])==sum(int(row[p]) for p in ps[:16])
    assert int(r['B'])==int(row['B'])
    assert int(r['later'])==sum(int(row[p]) for p in ps[17:])
    assert Counter(x['pass'] for x in belongs(later,i))==Counter({p:int(row[p]) for p in ps[17:]})
    if i not in (1,12):
        source=belongs(cores,i)
        assert len(source)==int(r['cores_in_B'])+int(r['other_cores'])
        assert sum(int(x['B'])>0 for x in source)==int(r['cores_in_B'])
        for p in ps[16:]:
            assert add(source,p)==int(row[p])
    if i>=6 and i!=12:
        assert add(belongs(shapes,i))==int(r['types'])
    print(f"{i:2}  {r['family']:<40} {int(r['types']):>12,}")
by_core=Counter((r['ordinary_core_if_applicable'],r['pass'],r['number']) for r in later if r['number']!='1')
for r in cores:
    assert sum(int(r[p]) for p in ps[16:])==int(r['types'])
    for p in ps[17:]:
        assert by_core.pop((r['core_id'],p,r['number']),0)==int(r[p])
assert not by_core
print('Verified 53,319,718 types in the supplied tables.')
print('All 232 subdivisions, 13 families, 28 passes, 23 shapes, 7,322 cores and 66,948 later IDs reconcile.')
print('The full reconstruction from maps requires the original project registers and Atlas files.')

