"""Test joint folds on saved queue entries. Positive controls are a separate stream."""
import argparse
import gzip
from itertools import product
import json
from pathlib import Path
import struct
import subprocess
from joint_charts import boxes

ROOT=Path(__file__).resolve().parents[3]
LABELS=['4444','3636','6363','3366','3663','6633','6336']

def table(dest,bins):
    angle={'3':60,'4':90,'5':108,'6':120}
    words={}
    for n in (3,4,5):
        for w in map(''.join,product('3456',repeat=n)):
            a=list(map(angle.get,w))
            if 2*max(a)<sum(a)<360:
                rows=boxes(w,bins,bins)
                if not rows:raise ValueError(w)
                words[w]=rows
    with dest.open('w') as out:
        print(len(words),file=out)
        for w,rows in words.items():
            print(w,len(rows),file=out)
            for row in rows:
                print(*(v for m in row for v in (m>>64,m%(1<<64))),file=out)

def queued(src):
    for line in src.open():
        key,phase,c,im,hexdata=line.split()
        data=bytes.fromhex(hexdata)
        nf,nd=struct.unpack_from('<HH',data)
        assert len(data)==14+2*nf+20*nd
        result=[key,nf]
        d=0
        for f in range(nf):
            ty,mask=data[14+2*f:16+2*f]
            ty=chr(ty)
            result.extend((ty,mask))
            n={'T':3,'P':5,'Q':4}[ty]
            for i in range(n):
                a,b,e,_,mate,v=struct.unpack_from('<6h',data,14+2*nf+20*(d+i))
                assert (a,b,e)==(f,d+(i+1)%n,d+(i-1)%n)
                result.extend((mate,v))
            d+=n
        assert d==nd
        yield result

def controls():
    src=ROOT/'output/parquet-small-z-4455-search/pass-z-final/pass-z-catalogue.json.gz'
    for key,obj in json.load(gzip.open(src))['types'].items():
        faces=obj['faces']
        sides=[(a,b) for vs,_ in faces for a,b in zip(vs,vs[1:]+vs[:1])]
        index={pair:j for j,pair in enumerate(sides)}
        result=[key,len(faces)]
        for vs,w in faces:
            n=len(vs)
            result.extend(('Q',1<<LABELS.index(''.join(map(str,w)))) if n==4 else ('T' if n==3 else 'P',0))
            for a,b in zip(vs,vs[1:]+vs[:1]):
                result.extend((index[b,a],a))
        yield result

def run(a):
    chart=a.out/'links.dat'
    table(chart,a.bins)
    for name,stream in [('positive',controls()),('sample',queued(a.jobs))]:
        inp=''.join(' '.join(map(str,line))+'\n' for line in stream)
        res=subprocess.run([a.worker.resolve(),chart],input=inp,text=True,check=True,capture_output=True)
        output=res.stdout.splitlines()
        if len(output)!=inp.count('\n'):raise ValueError('dropped records')
        failed=[l.split()[0] for l in output if l.split()[1]=='0']
        if name=='positive' and (failed or len(output)!=6202):
            raise ValueError((len(failed),failed[:4]))
        print(name,len(output),'rejected',len(failed),'seconds',sum(float(r.split()[3]) for r in output),flush=True)
        if name=='sample':
            (a.out/'joint.txt').write_text(res.stdout)

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--jobs',type=Path,required=True)
    p.add_argument('--worker',type=Path,required=True)
    p.add_argument('--out',type=Path,required=True)
    p.add_argument('--bins',type=int,choices=range(2,129),default=128)
    run(p.parse_args())
