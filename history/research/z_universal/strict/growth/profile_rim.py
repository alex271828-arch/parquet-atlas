"""Timing only. Draw a breadth-first reservoir using the same C++ search."""
from pathlib import Path
import json
from statistics import median,mean
import argparse
import subprocess
from concurrent.futures import ThreadPoolExecutor


def build(folder):
    base=Path(__file__).resolve().parents[2]/'comparison'
    code=(base/'estimate_growth.cpp').read_text()
    src=(folder/'parallel.cpp').read_text()
    init=src[src.index('    int lo = stoi(argv[4])'):src.index('#ifdef TRACK_INVENTORIES',src.index('    int lo = stoi(argv[4])'))]
    code='#define WIDE_FOLDS\n#define Z_HOLE_BUDGET\n'+code.replace('"vertex_growth.cpp"','"worker.hpp"')
    code=code.replace('if (argc!=5)','if (argc!=6)').replace('    width=stoull', '    int last=0;\n'+init.replace('stoi(argv[4])','stoi(argv[5])')+'    width=stoull')
    (folder/'measure.cpp').write_text(code)


def test(task):
    folder,d,seed,width=task
    line=subprocess.check_output([folder/'measure',folder/'table',str(width),str(seed),'1',str(d)],text=True)
    k,n,est,sec,weighted,depth,levels=line.split()
    return dict(menu=folder.name,d=d,width=width,seed=int(k),nodes=int(n),estimate=float(est),time=float(sec),
                weighted_time=float(weighted),depth=int(depth),sampled=int(levels))


def run(args):
    tasks=[(p.resolve(),d,42000+100*d+i,args.width)
           for d in range(args.hi,args.lo-1,-1) for p in args.folders for i in range(args.samples)]
    with ThreadPoolExecutor(args.workers) as pool:
        result=list(pool.map(test,tasks))
    rows=[]
    for menu,d in sorted(set((r['menu'],r['d']) for r in result)):
        sub=[r for r in result if r['menu']==menu and r['d']==d]
        counts=[r['estimate'] for r in sub]
        rows.append(dict(menu=menu,d=d,lo=min(counts),median=median(counts),mean=mean(counts),hi=max(counts)))
        print(menu,d,*(f'{v:.3g}' for v in list(rows[-1].values())[2:]),flush=True)
    args.output.write_text(json.dumps(dict(summary=rows,runs=result),indent=2)+'\n')


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('folders',type=Path,nargs='+')
    p.add_argument('--build',action='store_true')
    p.add_argument('--output',type=Path,default=Path('sample.json'))
    p.add_argument('--workers',type=int,default=32)
    p.add_argument('--samples',type=int,default=8)
    p.add_argument('--width',type=int,default=4096)
    p.add_argument('--lo',type=int,default=3)
    p.add_argument('--hi',type=int,default=10)
    a=p.parse_args()
    if a.build:
        for folder in a.folders:build(folder)
    else:run(a)

