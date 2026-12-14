"""Pack exact Atlas face sets. Run after the 3 parquet_filter_* mask generators and parquet_filter_atoms.py."""
from pathlib import Path
from collections import Counter,defaultdict
import numpy as np,json,gzip,hashlib
base=Path(__file__).resolve().parents[1]
tmp=base/'tmp'
app=base/'output/dodecahedral-explorer/dist'
def read(stem):return json.loads((tmp/(stem+'.json')).read_text())
def site(stem):return json.loads((app/(stem+'-data.js')).read_text().split('=',1)[1].strip().rstrip(';'))
passdata=read('final-pass')
ff=read('final-families')
blocks=read('filter-atoms')
compact=lambda x:json.dumps(x,separators=(',',':'))
groups=site('atlas')['groups']
def compare(x):
    return [(len(x[k]),x[k]) for k in ['U','T','M','phases','D']]
rot=site('rot')
cells={1:[],2:[]}
cores=defaultdict(list)
def add(f,l):
    a=sum(cores[f])+1
    cores[f].extend(l)
    return a,sum(l)
for k,g in sorted(groups.items()):
    a,n=add(1,[sum(x['counts']) for x in sorted(g,key=compare)])
    cells[1].append([k.replace(',','-'),a,n])
cells[1].append(['bare',sum(cores[1])+1,1])
for k in ('seam','rectangles0','rectangles1','trapezoids1','antiprism'):
    for p in range(3):
        a,n=add(2,[sum(x[5]) for x in rot['rows'] if rot['joins'][x[0]][0]==k and sum(t>=30 for t in x[1])==p])
        cells[2].append([k+'-'+str(p),a,n])
for i,s in [(4,'br'),(5,'bi')]:cores[i]=[r['types'] for r in ff[s]]
templates={}
for i,s in [(6,'wheels'),(7,'diamonds'),(8,'one'),(10,'paths'),(11,'triangles')]:
    for t in ff[s]:
        a,n=add(i,[q['types'] for q in t['cores']])
        assert a==t['first'] and n==t['types']
        templates[i,a]=t['template']
allcounts=Counter()
families=[None]
atomdata=[]
tids={}
for f,size in enumerate(passdata['row_totals'],1):
    x=np.fromfile(tmp/f'filter-{f}.bin',dtype='<u4')
    assert len(x)==size and min(x.min(),1)==1
    code=np.unique(x)
    assert len(code)<256
    masks=code.tolist()
    seq=np.searchsorted(code,x).astype(np.uint8)
    assert np.array_equal(code[seq],x)
    counts=np.bincount(seq).tolist()
    per_pass=[0]*28
    for k,n in zip(masks,counts):
        per_pass[(k&-k).bit_length()-1]+=n
        allcounts[k]+=n
    assert per_pass==passdata['rows'][f-1]
    fam={'size':size,'masks':masks,'counts':counts}
    if f in cells:fam['cells']=cells[f]
    families.append(fam)
    # Deflate the ordinal stream once. It is fetched only for an active, partial match.
    dest=app/f'face-index-{f}.bin'
    dest.write_bytes(gzip.compress(seq.tobytes(),compresslevel=6,mtime=0))
    assert gzip.decompress(dest.read_bytes())==seq.tobytes()
    print(f,len(code),dest.stat().st_size)
    head=1;ic=0
    for family,a,n in blocks['atoms']:
        if f!=family:continue
        assert a==head
        sub=seq[a-1:a-1+n]
        vals,idx,mult=np.unique(sub,return_index=True,return_counts=True)
        terms=[[int(i),int(m),a+int(j)] for i,j,m in zip(vals,idx,mult)]
        union=Counter()
        if f in cores and not (f==1 and n==1 and a==size):
            while head<a+n:
                span=cores[f][ic]
                union[tuple(np.unique(seq[head-1:head-1+span]).tolist())]+=1
                head+=span;ic+=1
            assert head==a+n
        else:head+=n
        ref=templates.get((f,a))
        atomdata.append([f,terms,[[m,*v] for v,m in union.items()],tids.setdefault(ref,len(tids)+1) if ref else None])
    assert head==size+1 and ic==len(cores[f])
assert len(tids)==362
assert sum(allcounts.values())==53319718
W=passdata['angle_words']
freq=[sum(v for k,v in allcounts.items() if k&(1<<i)) for i in range(len(W))]
print('Face totals',list(zip(passdata['passes'],freq)))
assert min(freq)>0
shapes=[[[round(x*1000),round(y*1000)] for x,y in ring] for ring in read('filter-shapes')]
D=dict(families=families,words=W,labels=passdata['passes'],shapes=shapes,totals=freq,names=passdata['families'])
(app/'face-index.js').write_text('const FaceIndex='+compact(D)+';\n')
(app/'face-blocks.js').write_text('const FaceBlocks='+compact(dict(tables=blocks['tables'],atoms=atomdata))+';\n')
(tmp/'face-filter-check.json').write_text(compact(dict(occurrences=freq,sets=sorted(allcounts.items()))))

