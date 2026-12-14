"""Timing diagnostics for separate, full-resolution grouped inventory growth.

Worker throughput comes from actual depth-first searches. No time or map
verdict is inferred from the breadth-first sampler's own CPU utilization.
"""
from argparse import ArgumentParser
from collections import Counter
from pathlib import Path
from statistics import mean,median,stdev
import json
import math
from stratified_timing import draw,growth
from timing_tail_plan import plan,tail

ROOT=Path(__file__).resolve().parents[3]
DAY=86400

def read(src):
    return json.loads(src.read_text())

def survey(src,expected):
    meta=read(src/'plan.json')
    assert meta['plan']==expected
    rows=list(map(json.loads,(src/'timings.jsonl').read_text().splitlines()))
    assert len(rows)==len(expected)
    byid={r['id']:r for r in rows}
    assert len(byid)==len(rows)
    for r in expected:
        v=byid[r['id']]
        assert all(v[k]==r[k] for k in r)
        vals=v['samples']
        if not v['roots']:
            assert not vals and not v['mean_nodes']
        else:
            assert len(vals)==len({z['seed'] for z in vals})==meta['reps']
            assert v['mean_nodes']==mean(s['nodes'] for s in vals)
            assert all(z['nodes']>=z['visited'] for z in vals)
    return [byid[r['id']] for r in expected]


def project(rows,rates):
    def contribution(r):
        return r['mean_nodes']*r['N']/r['n']
    ranked=sorted(rows,key=contribution,reverse=True)
    total=math.fsum(map(contribution,ranked))
    def days(nodes):
        return nodes/(rates['median']*DAY)
    def item(r):
        values=[s['nodes'] for s in r['samples']]
        return dict(group=r['group'],estimated_nodes=r['mean_nodes'],
                    weight=r['N']/r['n'],share=contribution(r)/total,
                    machine_days=days(r['mean_nodes']),
                    within_group_relative_se=stdev(values)/mean(values)/math.sqrt(len(values)))
    return dict(draws=len(rows),weighted_nodes=total,
                ideal_days={k:total/(rate*DAY) for k,rate in rates.items()},
                contribution_r0_high=sum(contribution(r) for r in rows if tail(r['group']))/total,
                contribution_r0_high_11_12=math.fsum(contribution(r) for r in rows
                    if tail(r['group']) and r['group'][1]>=11)/total,
                omitted_largest_days={k:days(math.fsum(map(contribution,ranked[k:]))) for k in (1,5,10,25,50,100)},
                by_pentagons={p:days(math.fsum(contribution(r) for r in rows if r['group'][1]==p)) for p in range(13)},
                top=[item(r) for r in ranked[:15]])


def audit(src):
    inventories=Counter((v,p,t,r,a+z) for v,(t,r,a,z,p) in growth.g.inventories())
    assert all(m==u-1 for (v,p,t,r,u),m in inventories.items())
    counts=dict(grouped=len(inventories),fully_split=sum(inventories.values()),
                strata=len({g[:2] for g in inventories}),V39_P9=sum(g[:2]==(39,9) for g in inventories),
                p28_splits=inventories[39,9,11,4,14],high_r0=sum(map(tail,inventories)))
    assert tuple(counts.values())==(59116,541408,380,233,13,1853)
    scale=read(ROOT/'output/z-universal/scaling-128.json')['measurements']
    pilot={r['id']:r for r in scale['pilot64']+scale['retests'] if r['id'].startswith('p')}
    assert len(pilot)==64
    rates=[32*r['nodes']/r['cpu_seconds'] for r in pilot.values() if r['cpu_seconds']>=150]
    speeds=dict(slowest=min(rates),median=median(rates),fastest=max(rates))
    actual=dict(pilot)
    for f in (src/'sampling',src/'complete'):
        if (f/'results.json').exists():
            for r in read(f/'results.json')['rows']:
                assert r['group']==pilot[r['id']]['group']
                actual[r['id']]=r
    checks=[]
    for f in sorted((src/'costs').glob('*.estimate.json')):
        s=read(f)
        r=actual[s['id']]
        assert s['group']==r['group'] and s['roots']==r['roots']
        assert s['mean_nodes']==mean(t['nodes'] for t in s['samples'])
        if r['sewing_exhausted']:
            checks.append(dict(id=s['id'],group=s['group'],actual=r['nodes'],estimated=s['mean_nodes'],
                               ratio=s['mean_nodes']/r['nodes'],seconds=r['wall_seconds']))
    rows=survey(src/'survey',draw())
    assert round(sum(r['N']/r['n'] for r in rows))==59116
    report=dict(inventory_counts=counts,group_order=['vertices','pentagons','triangles','rectangles','A+Z'],
                units='A machine-day is 32 fully occupied workers for 86400 seconds.',
                method='The original depth-first search, one face inventory at a time, with its degree histograms grouped. Each selected tree is sampled independently. The expansion weight is the number of inventories in that (V,P) stratum divided by the number sampled there.',
                limitations='Search visits only. The rates span observed 32-core-equivalent throughput on the original large pilot runs. Neither the range nor deletion of expensive cases gives a statistical confidence interval. Rare branches and unsampled inventories can dominate. Geometry, external coordination and possible counter overflows are excluded.',
                rates=speeds,rate_runs=len(rates),validation=checks,primary=project(rows,speeds))
    if (src/'strict-r0/timings.jsonl').exists():
        extra=survey(src/'strict-r0',plan())
        high=[r for r in rows if tail(r['group'])]
        remainder=[r for r in rows if not tail(r['group'])]
        report.update(high_r0_original=project(high,speeds), high_r0_independent=project(extra,speeds),
                      sensitivity_replacing_high_r0=project(extra+remainder,speeds))
    if (src/'complete/results.json').exists():
        p=actual['p28']
        assert p['sewing_exhausted'] and p['exhausted'] and not p['timed_out']
        lines=[line.split() for line in (src/'complete/p28.roots').read_text().splitlines()]
        assert all(int(s[0])==i and int(s[3])==1 and int(s[6])==0 for i,s in enumerate(lines))
        assert sum(int(r[5]).bit_count() for r in lines)==p['job_roots']
        assert len(lines)==p['roots']==300
        for key,i in [('nodes',1),('rooted',2),('weighted_nodes',7),('fold_rejects',8)]:
            assert sum(int(s[i]) for s in lines)==p[key]
        earlier=ROOT/'output/z-universal/overlap-39-receipts/single/p28.roots'
        before=[r.split() for r in earlier.read_text().splitlines()]
        assert len(before)==len(lines)
        for a,b in zip(before,lines):
            assert a[5]==b[5] and int(a[1])<=int(b[1])
            if int(a[3]):assert all(a[i]==b[i] for i in (1,2,7,8))
        report['completed_39']=p
    if (src/'hole/test.json').exists():
        plan_rows=read(src/'hole/test.json')
        baseline=survey(src/'hole/native',plan_rows)
        holes=survey(src/'hole/holes',plan_rows)
        report['hole_probe']=[dict(group=a['group'],native=a['mean_nodes'],holes=b['mean_nodes'])
                              for a,b in zip(baseline,holes)]
    return report


if __name__=='__main__':
    parser=ArgumentParser(description=__doc__)
    parser.add_argument('data',type=Path)
    parser.add_argument('output',type=Path)
    a=parser.parse_args()
    d=audit(a.data)
    a.output.write_text(json.dumps(d,indent=2)+'\n')
    print(d['rates'],len(d['validation']))
    for label,x in d.items():
        if isinstance(x,dict) and 'weighted_nodes' in x and 'ideal_days' in x:
            print(label,x['draws'],x['ideal_days'],x['contribution_r0_high'],x['omitted_largest_days'])
