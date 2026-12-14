"""Exhaust branches rooted on any face, remove their collars and repeat.

Input table from rim_search.py. Every cyclic orientation of a live family
is available throughout a round, including families indexed before the root.
"""
from pathlib import Path
import os, shutil, subprocess, json, argparse
from collections import Counter


def setup(src,dest):
    from term_search import edit
    dest.mkdir(parents=True,exist_ok=False)
    for name in ('worker.hpp','metric.hpp','vertex_domains.hpp','rank.hpp','rim.hpp',
                 'parallel.cpp','table','menu.json'):
        shutil.copy(src/name,dest/name)
    edit(dest/'parallel.cpp',[
        ('    if (!pool->want.load', '    if (limit) return false;\n    if (!pool->want.load'),
        ('    root_family = family;', '    root_family = family;\n    fill_n(visits,max_jobs,0);'),
        ('    int lo = stoi(argv[4]), hi = lo;', '''    int lo = stoi(argv[4]), hi = stoi(getenv("Z_UPPER"));
    limit = stoull(getenv("Z_CAP"));
    if (hi>11 || hi<lo) throw runtime_error("deficit range");'''),
        ('    while (n < int(required.size()) && required[n]) ++n;', '    n=int(root.size());'),
        ('if (bool(required[i]) != (i < n) || (i < n) != (sector[root[i][0]] == 108 || any_of(root[i].begin(),root[i].end(),[](int w){return star[w].valence==5 && price[w].need[2]==5;})))', 'if (!required[i])'),
        ('budget == 0 && r.pending','budget == 0 && !limit && r.pending')
    ])
    edit(dest/'worker.hpp',[
        ('(p.family < root_family ? p.terminal & ~required[p.family] : p.terminal)', 'p.terminal'),
        ('r.max_extension_family < root_family ? r.longer & ~lower : r.longer;', 'r.longer;')])
    edit(dest/'rim.hpp',[('return q.family>=root_family || q.max_extension_family>=root_family;', 'return q.family>=0 || q.max_extension_family>=0;')])


class Menu:
    def __init__(self,folder):
        lines=(folder/'table').read_text().splitlines()
        n,m=map(int,lines[0].split())
        self.header=lines[1:3+n]
        self.chart=lines[3+n+m:]
        self.words=json.loads((folder/'menu.json').read_text())[0]
        self.groups={}
        self.pairs={}
        self.kind={}
        self.charged=set()
        for line in lines[3+n:3+n+m]:
            a=list(map(int,line.split()))
            j,z,k=a[:3]
            self.groups.setdefault(j,[]).append(' '.join(map(str,a[1:-1]))+' 1')
            w=[self.words[v] for v in a[3:-2:2]]
            self.kind[j]={5:'P',3:'T'}.get(k,'Z' if z else 'R' if w[0][0]=='4' else 'A')
            if '33333' in w or k==5: self.charged.add(j)
            self.pairs.setdefault(j,set()).update(zip(w,w[1:]+w[:1]))
        self.dual={(x,y):(y[-1]+y[:-1],x[1:]+x[0]) for g in self.pairs.values() for x,y in g}

    def prune(self,ids):
        # Each oriented side must have a possible second incident collar.
        while ids:
            available=set().union(*(self.pairs[j] for j in ids))
            supported={e for e in available if self.dual[e] in available}
            new=[j for j in ids if self.pairs[j]<=supported]
            if len(new)==len(ids): break
            ids=new
        return ids

    def write(self,ids,file):
        lines=[f'{i} {z}' for i,j in enumerate(ids) for z in self.groups[j]]
        file.write_text('\n'.join([f'{len(self.words)} {len(lines)}',*self.header,*lines,*self.chart])+'\n')


def sweep(folder,out,lo,hi,caps,workers):
    out.mkdir(parents=True,exist_ok=False)
    menu=Menu(folder)
    ids=sorted(menu.groups)
    rounds=[]
    for index,cap in enumerate(caps):
        before=len(ids)
        ids=menu.prune(ids)
        by_kind=Counter(menu.kind[j] for j in ids)
        if not by_kind['R'] or not by_kind['Z'] or not menu.charged.intersection(ids):
            ids=[]
            break
        base=out/f'round{index}'
        menu.write(ids,out/'active')
        (base.with_suffix('.ids')).write_text(json.dumps(ids))
        with base.with_suffix('.log').open('w') as log, base.with_suffix('.stats').open('w') as stats:
            subprocess.run([folder/'search',out/'active','0',str(len(ids)-1),str(lo),
                            base.with_suffix('.maps'),str(workers)],stdout=log,stderr=stats,check=True,
                           env=dict(os.environ,Z_CAP=str(cap),Z_UPPER=str(hi)))
        r=json.loads(base.with_suffix('.stats').read_text())
        log=[s.split() for s in base.with_suffix('.log').read_text().splitlines()]
        if [int(x[0]) for x in log]!=list(range(len(ids))) or sum(int(x[1]) for x in log)!=r['nodes']:
            raise ValueError('log coverage')
        ids=[j for j,row in zip(ids,log) if row[3]=='0']
        if len(ids)!=r['open_roots']: raise ValueError('open count')
        row=dict(index=index,cap=cap,before=before,active=by_kind,stats=r,
                 left=Counter(menu.kind[j] for j in ids))
        rounds.append(row)
        print(index,cap,before,dict(by_kind),r['nodes'],r['wall_seconds'],r['closed'],len(ids),row['left'],flush=True)
        if not ids:break
    (out/'sweep.json').write_text(json.dumps(dict(lo=lo,hi=hi,rounds=rounds,open_ids=ids),indent=2)+'\n')


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('folder',type=Path)
    p.add_argument('out',type=Path)
    p.add_argument('--build',action='store_true')
    p.add_argument('--lo',type=int,default=3)
    p.add_argument('--hi',type=int,default=8)
    p.add_argument('--caps',nargs='+',type=int,default=[500,2000,5000])
    p.add_argument('--workers',type=int,default=32)
    args=p.parse_args()
    if args.build: setup(args.folder,args.out)
    else: sweep(args.folder.resolve(),args.out,args.lo,args.hi,args.caps,args.workers)

