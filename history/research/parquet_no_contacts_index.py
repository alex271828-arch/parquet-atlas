"""Serialize the seven construction branches in the No pentagon contacts browser.
Run parquet_empty_frame.py and parquet_empty_nonframe.py first.
"""
from pathlib import Path
from collections import Counter
from itertools import product, permutations
import json, csv
import numpy as np

ROOT=Path(__file__).resolve().parents[1]
TMP=ROOT/'tmp'
SHAPES=['333','4444','3366','3636','36666','55555','666666','8','10','12','16','20']
FRAMES=['Box with diagonal cuts','Two reflected cubic frames','Reflected frames plus equatorial planes']
BRANCH=FRAMES+['Octagonal constructions','Decagonal constructions','Other large faces','Remaining small faces']
PARTS=FRAMES+['Decorated cube with optional whole square cupola','Cut square cupola','Other octagonal belts',
             'Cut pentagonal cupola','Flat decagonal base','Decagonal belts','Large collars and roofs',
             'Other removable caps or collars','Roofed prisms on a B face','Cut triangular cupola',
             'Other small faces with an equiangular pentagon','Other small faces without an equiangular pentagon']

def shape(w):
    if len(w)>=8:
        assert w==[len(w)]*len(w)
        return str(len(w))
    return min(''.join(map(str,w[i:]+w[:i])) for i in range(len(w)))

def group(part,a):
    if part<3:return part
    if a[7]:return 3
    if a[8]:return 4
    if sum(a[9:]):return 5
    return 6

def key(q):
    a=q['a']
    return (q['g'],q['s'],-a[1] if q['g']<3 else 0,-a[4] if q['g']<3 else 0,
            tuple(-i for i in a[::-1]),q['t'],q['id'])

# Select projections by projected area, face variety and foreshortening.
cube=np.array(sorted({tuple(np.array(p)*sign) for p in permutations([.87,.52,.37])
                       for sign in product([-1,1],repeat=3)}))
i=np.arange(144)
z=1-(i+.5)/72
sphere=np.stack([np.cos(2.399963*i)*np.sqrt(1-z*z),np.sin(2.399963*i)*np.sqrt(1-z*z),z],1)
def view(m,kinds):
    candidates=cube if 'normals' in m else sphere
    candidates=candidates/np.linalg.norm(candidates,axis=1)[:,None]
    pts=np.array(m['v'])
    ns=[]
    for ring,w in m['f']:
        a=pts[ring]
        ns.append(np.cross(a,np.roll(a,-1,axis=0)).sum(0))
    areas=np.linalg.norm(ns,axis=1)
    d=np.maximum(0,candidates@(np.array(ns)/areas[:,None]).T)
    s=1.6*(d@areas)/areas.sum()+np.sqrt(d*areas).sum(1)/(areas.sum()*len(areas))**.5
    for k in set(kinds):
        best=d[:,np.array(kinds)==k].max(1)
        s+=.085*np.minimum(.50,best)
        if k>=7:s+=.48*np.minimum(.82,best)
    s+=.035*candidates[:,2]
    return np.round(candidates[s.argmax()],7).tolist()
def run():
    models={}
    for part in ('frame','nonframe'):
        models.update(json.loads((TMP/('empty-'+part+'.json')).read_bytes()))
    with (ROOT/'output/parquet-atlas-remainder/ordinary-cores.csv').open() as f:
        rows=[r for r in csv.DictReader(f) if r['shape']=='23']
    assert len(rows)==len(models)==2257 and set(models)=={r['core'] for r in rows}
    types=[]
    for r in rows:
        uid=r['core']
        m=models[uid]
        sector,=[k for k in list(r)[11:] if int(r[k])]
        kinds=[SHAPES.index(shape(w)) for v,w in m['f']]
        a=[kinds.count(i) for i in range(12)]
        sub=PARTS.index(r['empty_subgroup'])
        g=group(sub,a)
        types.append({'id':uid,'pass':sector,'t':r['template'],'g':g,'s':sub,'a':a, 'eye':view(m,kinds),**m})
    types.sort(key=key)
    templates=list(dict.fromkeys(t['t'] for t in types))
    for t in types:t['t']=templates.index(t['t'])+1
    assert len(templates)==650
    assert len({(t['t'],t['g']) for t in types})==650
    assert list(Counter(t['g'] for t in types).values())==[693,694,36,391,63,6,374]
    inventories=Counter(tuple(t['a']) for t in types)
    assert (len(inventories),max(inventories.values()),list(inventories.values()).count(1))==(1386,10,894)
    for g in range(7):
        group_types=[(n,t) for n,t in enumerate(types,1) if t['g']==g]
        print(BRANCH[g],group_types[0][0],group_types[-1][0],group_types[0][1]['a'],len(set(tuple(t['a']) for n,t in group_types)))
    data=dict(templates=templates,types=types,branches=BRANCH,parts=PARTS)
    (TMP/'no-contacts-data.js').write_text('const NoContactsData='+json.dumps(data,separators=(',',':'),allow_nan=False)+';\n')
    with (TMP/'no-contacts.csv').open('w',newline='') as f:
        w=csv.writer(f)
        w.writerow(['Type','Construction','Subgroup','Template','First pass','Map ID','Template ID',
                    'Triangles','Rectangles','Trapezoids','Parallelograms','Mixed pentagons','Equiangular pentagons',
                    'Hexagons','Octagons','Decagons','Dodecagons','Hexadecagons','Icosagons'])
        for n,t in enumerate(types,1):
            w.writerow([n,BRANCH[t['g']],PARTS[t['s']],t['t'],t['pass'],t['id'],templates[t['t']-1],*t['a']])

if __name__=='__main__':run()
