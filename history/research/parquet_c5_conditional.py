"""Audit the complete conditional-edge census on the no-Z pentagon budget.

Robert R. Tupelo-Schneck's table independently lists the numbers of maximal
regular faces, rhombi and other composite faces. The OFF models give the
incidence map of the unit tiles. Only pairs of adjacent coplanar triangles
are joined on the eligible entries; the two end vertices of their common
edge are the obtuse corners of the resulting rhombus.
"""
from collections import Counter,defaultdict
from hashlib import sha256
from re import search
from urllib.request import urlopen
from zipfile import ZipFile
import numpy as np
from bs4 import BeautifulSoup
from parquet_c5_witnesses import code,marks,allowed
from parquet_z_3344_paired_anchors import save
from parquet_z_trivalent_totals import OUT

SOURCE='https://tupelo-schneck.org/polyhedra/'

def reduced(raw,expected):
    lines=[s for ln in raw.decode().splitlines() if (s:=ln.partition('#')[0].strip())]
    assert lines[0]=='OFF'
    n,m,_=map(int,lines[1].split())
    pts=np.array([list(map(float,ln.split()[:3])) for ln in lines[2:2+n]])
    faces=[tuple(map(int,ln.split()[1:int(ln.split()[0])+1])) for ln in lines[2+n:2+n+m]]
    inc=defaultdict(list)
    for i,r in enumerate(faces):
        for a,b in zip(r,r[1:]+r[:1]):inc[tuple(sorted((a,b)))].append(i)
    pairs=[]
    for (a,b),(p,q) in inc.items():
        s,t=faces[p],faces[q]
        if len(s)!=3 or len(t)!=3:continue
        c,=set(s)-{a,b};d,=set(t)-{a,b}
        volume=abs(np.linalg.det(np.array([pts[b]-pts[a],pts[c]-pts[a],pts[d]-pts[a]])))
        if volume<1e-8:pairs.append((p,q,((c,a,d,b),(3,6,3,6))))
        else:assert volume>1e-4
    merged={j for p,q,_ in pairs for j in (p,q)}
    assert len(merged)==2*len(pairs)
    fs=[(r,(len(r),)*len(r)) for i,r in enumerate(faces) if i not in merged]+[face for _,_,face in pairs]
    assert Counter(w for _,w in fs)==expected and allowed(fs)
    return fs

def run():
    folder=OUT.parent/'tmp'
    table=folder/'parquet-c5-conditional-index.html'
    data=folder/'parquet-c5-conditional-edges.zip'
    for path,name in [(table,'index.html'),(data,'polyhedra-data.zip')]:
        if not path.exists():path.write_bytes(urlopen(SOURCE+name).read())
    soup=BeautifulSoup(table.read_bytes(),'html.parser')
    census=soup.select('table.sortable tbody tr');assert len(census)==78
    models={}
    with ZipFile(data) as z:
        for tr in census:
            td=tr.select('td')
            num=[int(cell.get_text(strip=True) or '0') for cell in td[8:16]]
            tria,square,pent,hexag,octag,decag,rhomb,other=num
            if not pent or not rhomb or hexag or octag or decag or other:continue
            name=search(r"writeImageViewer\('([^']+)'",str(td[4]))[1]
            expect=Counter({(3,)*3:tria,(4,)*4:square,(5,)*5:pent,(3,6,3,6):rhomb})
            fs=reduced(z.read(f'polyhedra-data/{name}.off'),expect)
            key=code(fs);assert key not in models
            models[key]=dict(faces=fs,table_id=name,marks=marks(fs))
    return dict(table_rows=78,source=SOURCE,archive_sha256=sha256(data.read_bytes()).hexdigest(),models=models)
if __name__=='__main__':
    res=run();save(OUT/'parquet-c5-conditional.json.gz',res)
    print('pentagon and rhombi',len(res['models']))
