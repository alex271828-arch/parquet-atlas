"""Combine exhausted root ranges. Never treat a timed-out or missing root as a negative answer."""
import argparse
from collections import Counter,defaultdict
import json
from pathlib import Path
import sys
G=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(G))
import certify
from reduce_maps import direct_length_test,key

def require(ok,label):
    if not ok: raise ValueError(label)

def unpack(line,words,offset,rectangle,pair):
    bit,*faces=line.split()
    f=[]
    stars=defaultdict(list)
    for face in faces:
        vs,w=[],[]
        for dart in face.split(','):
            v,a=map(int,dart.split('/'))
            vs.append(v); w.append(int(words[a][0]))
            stars[v].append(w[-1])
        f.append((vs,w))
    p=sum(len(vs)==5 for vs,w in f)
    d=12-p-sum(w==[3]*5 for w in stars.values())
    require(d==offset+int(bit) and any(w==[4]*4 for vs,w in f)==rectangle,'wrong stratum')
    require(sum(len(w)==4 and w[0]!=w[2] for vs,w in f)>=2,'missing trapezoids')
    if pair: require(p==2 and all(w.count(5)<=1 for w in stars.values()),'wrong pair')
    return d,f

def combine(folder,out,lo,hi,mode='rank'):
    words,roots,stats=json.loads((folder/'menu.json').read_text())
    offset=3 if mode=='rank' else 0
    mask=sum(1<<(d-offset) for d in range(lo,hi+1))
    rows={}; reports={}; count=Counter(); maps=defaultdict(dict)
    for path in sorted(folder.glob('[0-9]*.stats')):
        label=path.stem
        x,y=map(int,label.split('-'))
        r=json.loads(path.read_text())
        require((r['roots']==r['started_roots']==y-x+1 and not r['timed_out']
                 and not r['open_roots'] and bool(r.get('terminal_only'))==bool(offset)),label)
        reports[label]=r
        logs=path.with_suffix('.log').read_text().splitlines()
        require(len(logs)==r['roots'],label)
        nodes=closed=0
        for i,row in enumerate(logs,x):
            a=row.split()
            require(int(a[0])==i and i not in rows and int(a[3])==1 and int(a[5])==mask and int(a[6])==0,row)
            nodes+=int(a[1]);closed+=int(a[2]);rows[i]=row
        require(r['nodes']==nodes and r['closed']==closed,label)
        if mode=='rank':
            for j,k in [(9,'patch_rejects'),(10,'whole_rejects')]:
                require(sum(int(row.split()[j]) for row in logs)==r[k],k)
        with path.with_suffix('.maps').open() as f:
            for line in f:
                d,faces=unpack(line,words,offset,mode!='z',mode=='pair')
                require(lo<=d<=hi,'out of scope')
                code=key(faces)
                if code not in maps[d] or faces<maps[d][code]:maps[d][code]=faces
                count[d]+=1
                closed-=1
        require(not closed,label)
    require(set(rows)==set(range(len(roots))),'incomplete root coverage')
    out.mkdir(exist_ok=True,parents=True)
    (out/'roots.log').write_text(''.join(rows[i]+'\n' for i in range(len(roots))))
    deficits={}
    for d in range(lo,hi+1):
        sub=out/f'd{d}'
        sub.mkdir(exist_ok=True)
        positive=0
        with (sub/'positive.jsonl').open('w') as stream:
            for code,faces in sorted(maps[d].items()):
                edges={tuple(sorted((x,v[i-1]))) for v,_ in faces for i,x in enumerate(v)}
                if direct_length_test(faces,edges):
                    print(json.dumps(dict(d=d,faces=faces),separators=(',',':')),file=stream)
                    positive+=1
        deficits[d]=dict(open=0,open_roots=[],angular_exhausted=True,rooted=count[d],angular=len(maps[d]),positive=positive)
        print(d,deficits[d],flush=True)
        subdata=dict(menu=stats,mode=mode,terminal_only=mode=='rank',angular_exhausted=[d],sweeps=[dict(deficits={d:deficits[d]})])
        (sub/'summary.json').write_text(json.dumps(subdata,indent=2)+'\n')
    total={k:sum(r[k] for r in reports.values()) for k in ['nodes','closed','wall_seconds','cpu_seconds']}
    print(total)
    report=dict(mode=mode,menu=stats,deficits=deficits,totals=total,groups=reports,root_words=roots)
    (out/'summary.json').write_text(json.dumps(report,indent=2)+'\n')

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('folder',type=Path)
    p.add_argument('out',type=Path)
    p.add_argument('lo',type=int)
    p.add_argument('hi',type=int)
    p.add_argument('mode',choices=['rank','pair','r','z'])
    args=p.parse_args()
    combine(**vars(args))
