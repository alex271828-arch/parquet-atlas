"""Glue every balanced multiplicity vector and canonically identify the spheres."""
from argparse import ArgumentParser
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from tempfile import TemporaryDirectory
from time import monotonic
import json
import subprocess

from collar_search import output_map,neighborhood_affordable,propagate,glue,HERE


def initialize(path,exe,vertices):
    global ROWS,EXE,V
    ROWS=json.loads(Path(path).read_text())['rows']
    EXE=exe;V=vertices

def sew(job):
    p,idx,mult,limit=job
    selected=[ROWS[i] for i,n in mult]
    if neighborhood_affordable(selected):
        supported,trace=propagate(selected)
        if len(supported)!=len(selected):
            return dict(profile=p,vector=idx,supported=False,exhausted=True)
    root=min(range(len(mult)),key=lambda j:(mult[j][1],-len(selected[j]['fans'])))
    with TemporaryDirectory() as tmp:
        ans=glue(ROWS,dict(mult),EXE,limit,Path(tmp),vertices=V,root=root)
    return dict(profile=p,vector=idx,supported=True,exhausted=ans['exhausted'],nodes=ans['states'],rooted=ans['rooted'],
                maps=[output_map(s) for s in ans['maps']])

def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument('angular',type=Path);p.add_argument('balances',type=Path);p.add_argument('output',type=Path)
    p.add_argument('--workers',type=int,default=2);p.add_argument('--nodes',type=int,default=250000)
    a=p.parse_args();records=[json.loads(row) for row in a.balances.read_text().splitlines()]
    domains=json.loads(a.angular.read_text())
    inv=domains['inventory'];v=2+sum({'P':3,'T':1,'Z':2,'A':2,'R':2}[s]*n for s,n in inv.items())//2
    jobs=[(r['profile'],i,m,a.nodes) for r in records for i,m in enumerate(r['multiplicities'])]
    decisions=[];maps={};t=monotonic()
    with TemporaryDirectory() as temp:
        exe=Path(temp)/'glue'
        subprocess.run(['c++','-O3','-std=c++17',HERE.parent/'z_core_pilot/eight_tri_glue.cpp','-o',exe],check=True)
        with ProcessPoolExecutor(a.workers,initializer=initialize,initargs=(a.angular,exe,v)) as pool:
            for row in pool.map(sew,jobs):
                row['ids']=[]
                for m in row.pop('maps',[]):
                    maps[m['id']]=m
                    row['ids'].append(m['id'])
                decisions.append(row)
                if row['ids']:print('recovered',row['profile'],row['ids'],flush=True)
    live=0
    for m in domains['allowed']:live|=int(m,16)
    covered={i for i in range(live.bit_length()) if live>>i&1}
    covered_all=(len(records)==len(covered) and covered=={r['profile'] for r in records}
                 and all(r['exhausted'] for r in records))
    out=dict(inventory=inv,vertices=v,profiles_covered=covered_all,balanced_profiles=sum(bool(r['multiplicities']) for r in records),
             balanced_vectors=len(jobs),supported=sum(r['supported'] for r in decisions),
             gluing_nodes=sum(r.get('nodes',0) for r in decisions),rooted=sum(r.get('rooted',0) for r in decisions),
             exhausted=covered_all and all(r['exhausted'] for r in decisions),seconds=round(monotonic()-t,3),
             decisions=decisions,surfaces=list(maps.values()))
    a.output.write_text(json.dumps(out,separators=(',',':'))+'\n')
    print({k:x for k,x in out.items() if k not in ('decisions','surfaces')},len(maps),flush=True)

if __name__=='__main__':main()
