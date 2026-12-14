"""Build or --check the last Parquet Atlas family with python3.10.

Run parquet_cycle_mesh, parquet_prism_graph_mesh, parquet_cycles_index, then
parquet_cycles_layout first. The generators verify the individual meshes,
all 78 labelled maps and the planar drawings against the census.
"""
import csv
import io
import json
import sys
from collections import Counter
from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
SRC = ROOT/'output'/'parquet-atlas-remainder'
APP = ROOT/'output'/'dodecahedral-explorer'/'dist'
NAMES = {2:'Gyroelongated square pyramid · J10', 23:'Snub disphenoid · J84',
         38:'Snub square antiprism · J85', 46:'Triaugmented triangular prism · J51',
         53:'Gyroelongated square dipyramid · J17'}


def read(name):
    return json.loads((ROOT/'tmp'/(name+'.json')).read_text())


def unit(x):
    return x/np.linalg.norm(x)


def align(m,t):
    # Center each drawing. The cycle has a natural axis given by its first
    # Fourier harmonic. Put the bottom octagon or opposite rectangle below it.
    x=np.asarray(m['vertices'],dtype=float)
    x-=x.mean(0)
    if t['shape'] in (18,19):
        p=x[t['mapping']['tips']]
        a=np.arange(len(p))*2*np.pi/len(p)
        u,v=np.cos(a)@p,np.sin(a)@p
        z=unit(np.cross(u,v))
        o=t['mapping']['faces']
        if t['template']!=3:
            bottom=x[m['faces'][o.index(forms[t['template']-1]['outer'])]].mean(0)
            if (bottom-p.mean(0))@z>0:
                z=-z
        y=unit(u)
        x=x@np.column_stack([np.cross(y,z),y,z])
        m['viewDirection']=[.50,-1,.74]
        if t['template']==2:
            # Show P and Q from the same side across the twenty patterns.
            q,r=[x[v].mean(0) for v in t['mapping']['sites'][1:]]
            d=unit((q-r)[:2])
            m['viewDirection']=[d[0]-.48*d[1],d[1]+.48*d[0],.74]
    elif t['shape']==20:
        # Place ABC above DEF with the P wall toward the viewer.
        a,b,c,d=x[t['mapping']['tips'][:4]]
        z=unit(a-d)
        y=unit(c-(a+b)/2)
        x=x@np.column_stack([np.cross(y,z),y,z])
        m['viewDirection']=[.82,-.66,.58]
    m['vertices']=x.round(11).tolist()
    return m


def output(file,data):
    if '--check' in sys.argv:
        assert (APP/file).read_text()==data
    else:
        (APP/file).write_text(data)


data=read('cycles-index')
forms,types=data['templates'],data['types']
layout=read('cycles-layout')
meshes=read('cycle-mesh')|read('prism-graph-constructive')
assert set(layout)=={t['id'] for t in forms}
assert len(types)==len(set(t['id'] for t in types))==len(meshes)==53
shapes={int(r['shape']):r for r in csv.DictReader((SRC/'contact-shapes.csv').open())}
cases={r['uid']:r for r in csv.DictReader((SRC/'later-cases.csv').open()) if 18<=int(r['shape'])<=22}
assert set(meshes)==set(cases)
assert not set(meshes)&{r['type_id'] for r in csv.DictReader((APP/'prisms.csv').open())}
assert [int(shapes[j]['types']) for j in range(18,23)]==[37,1,10,2,3]
assert (sum(int(r['types']) for r in shapes.values())+155+22965305+17463561+
        10378824+1361433+1094453)==53319718
for f in forms:
    f.update(layout[f['id']])
    assert f['outer'] not in f['nodes']
    if f['outer'] in [s['face'] for s in f['sites']]:
        assert f['number'] in (10,12) and f['sites'][1]['face']==f['outer']
    rings=f['faces']
    assert all(len(v)==len(w) for v,w in rings)
    assert len(f['xy'])==1+max(max(v) for v,w in rings)
buf=io.StringIO()
writer=csv.writer(buf,lineterminator='\n')
writer.writerow(['type','completed_graph','template','pattern','P','Q','R','S','labelled_patterns',
                 'name','pass','vertices','edges','faces','template_id','type_id'])
names=dict(F='Face',T='Fourfold tip',X='Ridge X',Y='Ridge Y')
for t in types:
    f=forms[t['template']-1]
    m=align(meshes[t['id']],t)
    t.update(m)
    if t['n'] in NAMES:
        t['name']=NAMES[t['n']]
        assert t['name'].split(' · ')[0].lower()==cases[t['id']]['catalogue'].lower()
    x=np.array(m['vertices'])
    edges=Counter()
    for v,w in zip(m['faces'],m['angles'],strict=True):
        edges.update(zip(v,v[1:]+v[:1]))
        pts=x[v]
        e=np.roll(pts,-1,0)-pts
        h=np.linalg.norm(e,axis=1)
        assert min(h)>1.e-7
        if 'name' in t:
            assert max(abs(h-1))<1.e-7
        u=e/h[:,None]
        assert np.max(abs((u*np.roll(u,1,0)).sum(1)-np.cos(2*np.pi/np.array(w))))<1.e-7
        n=unit(np.cross(e[0],e[1]))
        off=(x-pts[0])@n
        assert np.max(abs(off[v]))<1.e-7
        assert np.delete(off,v).max() < -1.e-7
    assert all(k==edges[b,a]==1 for (a,b),k in edges.items())
    assert len(x)+len(t['faces'])-len(edges)//2==2
    writer.writerow([t['n'],shapes[t['shape']]['diagram'],f['number'],t['pattern'],
                    *[names.get(c,'') for c in t['pattern'].ljust(4)],' '.join(t['equivalent']),
                    t.get('name',''),t['sector'],len(x),len(edges)//2,len(t['faces']),f['id'],t['id']])
output('cycles-data.js','const CycleData='+json.dumps(data,separators=(',',':'),allow_nan=False)+';\n')
output('cycles.csv',buf.getvalue())
print('Verified',len(types),'types,',len(forms),'templates,',sum(len(t['faces']) for t in types),'faces')
