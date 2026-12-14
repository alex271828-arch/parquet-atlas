"""Summarize independent depth-stratified estimates with exact closed strata."""
import argparse
import csv
import json
from collections import Counter, defaultdict
from pathlib import Path
from statistics import mean, stdev

from parquet_c5_h82_branch_sweep import parents


def read(path):
    with path.open() as f:
        return list(csv.DictReader(f))


def moments(x):
    return {'mean':mean(x),'monte_carlo_se':stdev(x)/len(x)**.5,
            'replicate_range':[min(x),max(x)]}


def report(detail, pilot):
    d={(r['parent'],r['first_rim_identifications']):r for r in detail}
    per_seed=defaultdict(list)
    for r in pilot:
        per_seed[r['parent'],r['quotient']].append(r)
    active={k for k,r in d.items() if int(r['limited'])}
    assert set(per_seed)>=active
    reps={len(rows) for rows in per_seed.values()}
    assert len(reps)==1
    n=reps.pop()
    aggregate=[Counter() for _ in range(n)]
    by_parent={name: [Counter() for _ in range(n)] for name,_ in parents()}
    marked={name.replace(' ',''):name for name in by_parent}
    controls=[Counter() for _ in range(n)]
    control_exact=Counter()
    for key,r in d.items():
        values=by_parent[marked[key[0]]]
        if key in active:
            for s in per_seed[key]:
                i=int(s['trial'])
                items={'remaining_nodes':float(s['node_estimate']),
                       'remaining_orbits':float(s['orbit_estimate']),
                       'remaining_cpu_hours':float(s['cpu_estimate'])/3600}
                aggregate[i].update(items)
                values[i].update(items)
        else:
            for i in range(n):
                items={'exact_orbits':int(r['minimum_orbits']),'exact_nodes':int(r['nodes'])}
                aggregate[i].update(items)
                values[i].update(items)
            if key in per_seed:
                control_exact.update({'orbits':int(r['minimum_orbits']),'nodes':int(r['nodes'])})
                for s in per_seed[key]:
                    controls[int(s['trial'])].update({'orbits':float(s['orbit_estimate']),
                        'nodes':float(s['node_estimate']),'cpu_seconds':float(s['cpu_estimate'])})
    labels=('remaining_nodes','remaining_orbits','remaining_cpu_hours')
    summary={k:moments([z[k] for z in aggregate]) for k in labels}
    summary['total_orbits']=moments([z['exact_orbits']+z['remaining_orbits'] for z in aggregate])
    return {'replicates':n,'sampled_seeds':len(active),'fully_counted_seeds':len(d)-len(active),
            'particles_by_seed':dict(Counter(rows[0]['particles'] for k,rows in per_seed.items() if k in active)),
            'aggregate':summary,'cpu_hour_replicates':[z['remaining_cpu_hours'] for z in aggregate],
            'exact_contribution':{'nodes':aggregate[0]['exact_nodes'],'orbits':aggregate[0]['exact_orbits']},
            'controls':{'exact':dict(control_exact),'estimate':{k:moments([z[k] for z in controls]) for k in controls[0]}},
            'parents':{key:{'total_orbits_estimate':mean(z['remaining_orbits']+z['exact_orbits'] for z in values),
                            'remaining_cpu_hours_estimate':mean(z['remaining_cpu_hours'] for z in values)}
                       for key,values in by_parent.items()}}


if __name__=='__main__':
    args=argparse.ArgumentParser(description=__doc__)
    args.add_argument('detail',type=Path)
    args.add_argument('uniform_pilot',type=Path)
    args.add_argument('independent_adaptive_pilot',type=Path)
    args.add_argument('output',type=Path)
    args.add_argument('--control-cpu-seconds',type=float)
    args=args.parse_args()
    detail=read(args.detail)
    result={'meaning':'Count of marked TQP second-layer arity maps passing stated filters; estimated local single-core DFS work.',
            'timing':'Seconds of process CPU per sampled node during a separate DFS expansion, excluding particle reservoir and reconstruction. Other hardware, sharding and load can differ.',
            'uncertainty':'Monte Carlo SE measures between-replicate variation. It is not a rigorous error or runtime bound. Per-parent estimates with small samples can be highly variable.',
            'uniform_pilot':report(detail,read(args.uniform_pilot)),
            'independent_adaptive_pilot':report(detail,read(args.independent_adaptive_pilot))}
    if args.control_cpu_seconds is not None:
        result['control_cpu_seconds_measured']=args.control_cpu_seconds
    args.output.write_text(json.dumps(result,indent=2)+'\n')
