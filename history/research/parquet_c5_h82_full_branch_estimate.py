"""Estimate the remaining DFS work by sampling each unfinished quotient seed.

Set H82_P_TABLE and H82_Z_TABLE to the census tables used for the reference
sweep. All exact seeds are copied from its detailed verdicts in the aggregate.
"""
import argparse
import csv
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory
import threading
import zlib

from parquet_c5_h82_branch_sweep import parents
from parquet_c5_h82_branch_quotient_sweep import seed_groups


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('binary',type=Path)
    parser.add_argument('quotients',type=Path)
    parser.add_argument('detail',type=Path)
    parser.add_argument('--particles',type=int,default=64)
    parser.add_argument('--replicates',type=int,default=4)
    parser.add_argument('--workers',type=int,default=3)
    parser.add_argument('--output',type=Path,required=True)
    parser.add_argument('--calibration',type=int,default=0,help='also sample this many largest known complete seeds')
    parser.add_argument('--largest',type=int,default=0,help='restrict to this many highest pilot orbit estimates in --ranked')
    parser.add_argument('--ranked',type=Path)
    parser.add_argument('--top-particles',type=int,help='increase the particle count on the largest pilot strata and keep all other seeds')
    parser.add_argument('--rng-salt',default='')
    args=parser.parse_args()
    with args.detail.open() as stream:
        detail={(r['parent'],r['first_rim_identifications']):r for r in csv.DictReader(stream)}
    covered=[(k,int(r['nodes'])) for k,r in detail.items() if not int(r['limited'])]
    controls={k for k,_ in sorted(covered,key=lambda a:-a[1])[:args.calibration]}
    chosen={k for k,r in detail.items() if int(r['limited'])}|controls
    highest=set()
    if args.largest:
        ranked={}
        with args.ranked.open() as stream:
            for r in csv.DictReader(stream):
                key=r['parent'],r['quotient']
                ranked[key]=ranked.get(key,0)+float(r['cpu_estimate'])
        highest=set(sorted((k for k in ranked if k in chosen),key=ranked.get,reverse=True)[:args.largest])
        if not args.top_particles:chosen &= highest
    groups=seed_groups(args.quotients)
    masks={name.replace(' ',''):v for name,v in parents()}
    jobs=[(shape,data) for shape,entries in groups.items() for data in entries if (shape,data[0]) in chosen]
    assert len(jobs)==len(chosen)
    local=threading.local();processes=[]
    def initialize():
        local.proc=subprocess.Popen([args.binary.resolve()],stdin=subprocess.PIPE,stdout=subprocess.PIPE,text=True)
        processes.append(local.proc)
    def run(job):
        shape,(q,faces,holes,typings,_,_)=job
        key=shape,q
        capacity=args.top_particles if args.top_particles and key in highest else args.particles
        with TemporaryDirectory() as temp:
            seed=Path(temp)/'seed'
            first=Path(temp)/'first'
            with seed.open('w') as f:
                print(16,file=f)
                for i,vs in enumerate(faces):
                    print(len(vs),*vs,sum(1<<w for w in {t[i] for t in typings}),file=f)
                print('holes',len(holes),file=f)
                for h in holes:print(len(h),*h,file=f)
            first.write_text(''.join(' '.join(map(str,t))+'\n' for t in sorted(typings)))
            # Give independent streams to the seeds and to the resolution tiers.
            rng_key=f'{shape}:{q}:{capacity}' + (':'+args.rng_salt if args.rng_salt else '')
            rng=zlib.crc32(rng_key.encode())
            print(shape,masks[shape],seed,first,capacity,args.replicates,rng,file=local.proc.stdin,flush=True)
            rows=[]
            for trial in range(args.replicates):
                response=local.proc.stdout.readline()
                if not response:raise RuntimeError(f'estimator failed on {shape} {q}')
                nodes,orbits,cpu=response.split()
                rows.append((shape,q,trial,capacity,int(key in controls),nodes,orbits,cpu))
        return rows
    with ThreadPoolExecutor(args.workers,initializer=initialize) as pool,args.output.open('w') as f:
        out=csv.writer(f)
        out.writerow(('parent','quotient','trial','particles','control','node_estimate','orbit_estimate','cpu_estimate'))
        for rows in pool.map(run,jobs):
            out.writerows(rows);f.flush()
    for proc in processes:
        proc.stdin.close()
        if proc.wait():raise RuntimeError('batch worker failed')


if __name__=='__main__':
    main()
