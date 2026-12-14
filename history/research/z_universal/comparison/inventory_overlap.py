"""Compare separate and joint pass Z trees at fixed V and P.

Pass one to three distinct T,R,U triples in root priority order. The first
group keeps its original root order. A timeout is recorded as an open search.
Build split_vertex.cpp with -DTRACK_INVENTORIES -DWIDE_FOLDS.
"""
from argparse import ArgumentParser
from collections import Counter
from pathlib import Path
from tempfile import TemporaryDirectory
from time import monotonic
import json
import os

import scale_growth as timing
import shared_growth as growth


def summarize(row, masks, roots):
    if row['group_masks'] != masks + [0] * (3-len(masks)):
        raise ValueError('inventory and histogram bits disagree')
    by_size = row['by_vertices_and_subset']
    visits = [sum(column) for column in zip(*by_size)]
    if visits[0] or sum(visits) != row['nodes']:
        raise ValueError('incorrect shared work total')
    def subset(bits):
        return sum(1 << i for i,m in enumerate(masks) if bits & m)
    counts = Counter(subset(r['roots']) for r in roots)
    if 0 in counts or len(roots) != row['roots']:
        raise ValueError('incorrect roots')
    return dict(root_subsets=[counts[i] for i in range(8)], subset_visits=visits,
                shared_nodes=sum(n for i,n in enumerate(visits) if i.bit_count()>1),
                inventory_visits=[sum(n for j,n in enumerate(visits) if j & (1<<i))
                                  for i in range(len(masks))],
                extra_visits=sum((i.bit_count()-1)*n for i,n in enumerate(visits)))


def run(args):
    os.environ['Z_PROFILE_FRONTIER'] = str(args.frontier)
    args.out.mkdir(parents=True, exist_ok=True)
    begin = monotonic()
    jobs, masks, info = [], [], []
    groups = [(args.vertices,args.pentagons,*map(int,b.split(','))) for b in args.counts]
    if not 1 <= len(groups) <= 3 or len(set(groups)) != len(groups):
        raise ValueError('please specify one to three distinct groups')
    valid = {(v,p,t,r,a+z) for v,(t,r,a,z,p) in growth.inventories(args.vertices,args.pentagons)
             if z == 2}
    for group in groups:
        if group not in valid:
            raise ValueError(f'invalid group {group}')
        live, empty, n = timing.tables(group,args.out)
        if not live:
            raise ValueError('empty root menu for an entire inventory')
        masks.append(((1<<len(live))-1)<<len(jobs))
        jobs.extend(live)
        info.append(dict(group=group,active=len(live),empty=len(empty),collars=n))
    if len(jobs)>64:
        raise ValueError('at most 64 active degree histograms')
    row = dict(id=args.id, groups=info, seconds_limit=args.seconds, bins=128, grid=128)
    roots = [r for r in growth.families(jobs) if r['roots']]
    with TemporaryDirectory(dir=args.out) as sub:
        records = timing.growth(jobs,Path(sub),row,args)
    if row.get('frontier',0) != args.frontier:
        raise ValueError('wrong profiling frontier')
    row.update(summarize(row,masks,roots))
    row.update(elapsed=round(monotonic()-begin,4),
               candidate_maps=None if records is None else len(records))
    if records is not None:
        timing.save(args.out/(args.id+'.maps.json'),records)
    timing.save(args.out/(args.id+'.json'),row)
    print(json.dumps({k:row[k] for k in ('id','groups','root_subsets','nodes','subset_visits',
          'shared_nodes','inventory_visits','cpu_seconds','wall_seconds','open_roots','timed_out',
          'candidate_maps','elapsed')}),flush=True)


if __name__=='__main__':
    p = ArgumentParser(description=__doc__)
    p.add_argument('id')
    p.add_argument('counts',nargs='+',help='T,R,U in root priority order')
    p.add_argument('--vertices', type=int, default=39)
    p.add_argument('--pentagons', type=int, default=9)
    p.add_argument('--out', type=Path, required=True)
    p.add_argument('--worker', type=Path, required=True)
    p.add_argument('--workers',type=int,default=32)
    p.add_argument('--frontier',type=int,default=0,
                   help='count nodes at this vertex count but do not expand them. Zero disables')
    p.add_argument('--seconds',type=float,default=240)
    p.add_argument('--max-records',type=int,default=5000)
    run(p.parse_args())
