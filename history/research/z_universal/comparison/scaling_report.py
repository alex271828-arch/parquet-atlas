"""Audit the three timings and combine receipts. No generation or geometry."""
import argparse
from collections import Counter
import csv
import hashlib
import json
from pathlib import Path

CORE_DAY=86400*32


def load(p):
    return json.loads(p.read_text())


def check(rows,folder):
    if len(set(r['id'] for r in rows)) != len(rows):
        raise ValueError('duplicate timing')
    for r in rows:
        v,p,t,a,u=r['group']
        assert 2*(v-2)==t+2*(a+u)+3*p and u>=2
        assert r['workers']==32 and r['sewing_exhausted']==(not r['open_roots'])
        assert 0<=r['active_workers']<=32
        if r['roots']:
            path=folder/(r['id']+'.roots')
            roots=[line.split() for line in path.read_text().splitlines()]
            assert [int(line[0]) for line in roots]==list(range(r['roots']))
            assert sum(int(x[1]) for x in roots)==r['nodes']
            assert sum(int(x[2]) for x in roots)==r['rooted']
            assert sum(int(x[3]) for x in roots)==r['roots']-r['open_roots']
            assert sum(int(x[5]).bit_count() for x in roots)==r['job_roots']
            assert sum(int(x[6]).bit_count() for x in roots)==r['open_job_roots']
            assert sum(int(x[7]) for x in roots)==r['weighted_nodes']
            assert sum(int(x[8]) for x in roots)==r['fold_rejects']
            assert all(not(int(x[6])&~int(x[5])) and bool(int(x[3]))==(not int(x[6])) for x in roots)
            if r['sewing_exhausted']:
                assert r['started_roots']==r['roots']
            r['root_log_sha256']=hashlib.sha256(path.read_bytes()).hexdigest()
        r['open_roots']=int(r['open_roots'])
        assert r['open_roots']<=r['roots']
        if r['candidate_maps']:
            maps=load(folder/(r['id']+'.maps.json'))
            ids=[m['canonical_code'] for m in maps]
            assert len(set(ids))==len(ids)==r['candidate_maps']
            assert Counter(m['decision']['status'] for m in maps if 'decision' in m)==r['decisions']
        if r['exhausted']:
            assert r['sewing_exhausted'] and not r['decisions'].get('unknown')
            assert sum(r['decisions'].values())==r['candidate_maps']


def summarize(rows):
    return dict(groups=len(rows),angular_complete=sum(r['sewing_exhausted'] for r in rows),
                fully_decided=sum(r['exhausted'] for r in rows),
                angular_open=sum(not r['sewing_exhausted'] for r in rows),
                growth_cpu_seconds=round(sum(r['cpu_seconds'] for r in rows),5),
                growth_wall_seconds=round(sum(r['wall_seconds'] for r in rows),5),
                geometry_wall_seconds=round(sum(r.get('geometry_seconds',0) for r in rows),5),
                setup_seconds=round(sum(r['setup_seconds'] for r in rows),5),
                elapsed_seconds=round(sum(r['elapsed'] for r in rows),5),
                nodes=sum(r['nodes'] for r in rows),
                decisions=sum((Counter(r['decisions']) for r in rows),Counter()))


def report(src,out):
    plan=load(src/'sample.json')
    allgroups=plan['population']
    control=load(src/'run/results.json')['rows']
    pilot=load(src/'pilot64/results.json')['rows']
    retest=load(src/'retest/results.json')['rows']
    assert allgroups==59116
    draws=control[1:15]
    stress=control[15:]
    assert [r['group'] for r in control[1:]]==[r['group'] for r in plan['samples']+plan['stress']]
    assert [r['group'] for r in pilot]==[r['group'] for r in load(src/'plan64.json')['samples']]
    planned=load(src/'retest.json')['samples']
    assert [(r['group'],r['seconds_limit']) for r in retest]==[(r['group'],r['seconds']) for r in planned]
    assert len(set(tuple(r['group']) for r in draws+stress+pilot))==80
    for rows,name in [(control,'run'),(pilot,'pilot64'),(retest,'retest')]:
        check(rows,src/name)
    for r in draws+stress:
        r['weight']=next(s['weight'] for s in plan['samples']+plan['stress'] if s['id']==r['id'])
    for r in control:
        r['seconds_limit']=20
    for r in pilot:
        r['seconds_limit']=10
    assert sum(s['population'] for s in plan['samples'])==allgroups
    assert pilot[0]['group']==control[0]['group']==[21,3,9,1,9]
    previous={r['id']:r for r in control+pilot}
    for r in retest:
        test=previous[r['id']]
        assert test['group']==r['group']
        if test['sewing_exhausted']:
            for k in ('nodes','weighted_nodes','fold_rejects','rooted','candidate_maps'):
                assert test[k]==r[k]
            baseline={m['canonical_code'] for m in load(src/'run'/(r['id']+'.maps.json'))}
            repeated={m['canonical_code'] for m in load(src/'retest'/(r['id']+'.maps.json'))}
            assert baseline==repeated
    for r in (pilot[0],control[0],retest[0]):
        assert r['nodes']==4018359 and r['decisions']=={'excluded':2}
    first=summarize(pilot)
    first['mean_growth_cpu_seconds']=first['growth_cpu_seconds']/len(pilot)
    first['nominal_machine_days_at_observed_cost']=first['mean_growth_cpu_seconds']*allgroups/CORE_DAY
    strat=summarize(draws)
    strat['weighted_mean_growth_cpu_seconds']=sum(r['cpu_seconds']*r['weight'] for r in draws)
    strat['nominal_machine_days_at_observed_cost']=strat['weighted_mean_growth_cpu_seconds']*allgroups/CORE_DAY
    updated=dict(previous)
    for r in retest:
        if r['sewing_exhausted']:
            updated[r['id']]=r
    summary=dict(machine='parquet-compute-01',workers=32,bins=128,grid=128,
                 arithmetic_groups=allgroups,group_order='V,P,T,R,U',oblique='U=A+Z, Z>=2',
                 cpu_seconds_per_group_in_a_day=CORE_DAY/allgroups,
                 timing='Growth CPU measures worker CPU time. Growth wall measures parallel elapsed time after loading. Setup and exact decisions are separate. Cutoffs apply to growth alone.',
                 caution='Each sample covers one grouped inventory, not all groups with the same V and P. Work on unfinished groups is a lower bound within the sample. The nominal day counts project the measured work across independent groups, not a bound or a completion estimate for the full pass.',
                 pilot64=first,stratified14=strat,stress2=summarize(stress),
                 retests=summarize(retest),
                 after_retesting=dict(pilot64_complete=sum(updated[r['id']]['sewing_exhausted'] for r in pilot),
                                       stratified14_complete=sum(updated[r['id']]['sewing_exhausted'] for r in draws)),
                 by_pentagon_count={str(p):summarize([r for r in pilot if r['group'][1]==p]) for p in range(13)},
                 by_vertex_range={f'{lo}-{hi}':summarize([r for r in pilot if lo<=r['group'][0]<=hi]) for lo,hi in [(4,24),(25,36),(37,48),(49,60)]})
    sections=dict(pilot64=pilot,stratified14=draws,stress2=stress,control=control[:1],retests=retest)
    data=dict(summary=summary,selection=plan,measurements=sections)
    out.mkdir(exist_ok=True,parents=True)
    (out/'scaling-128.json').write_text(json.dumps(data,indent=2)+'\n')
    fields=['id','seconds_limit','roots','started_roots','open_roots','nodes','cpu_seconds','wall_seconds',
            'setup_seconds','geometry_seconds','elapsed','workers','active_workers','cpu_equivalent',
            'job_roots','open_job_roots','rooted','candidate_maps','sewing_exhausted','exhausted']
    with (out/'scaling-128.csv').open('w',newline='') as stream:
        writer=csv.writer(stream)
        writer.writerow(['series','V','P','T','R','U',*fields,'realized','excluded','unknown'])
        for k,rows in sections.items():
            for r in rows:
                decided=r['decisions'] or r['candidate_maps']==0
                writer.writerow([k,*r['group'],*(r.get(f) for f in fields),
                                 *(r['decisions'].get(f,0) if decided else None
                                   for f in ('realized','excluded','unknown'))])
    print(json.dumps({k:summary[k] for k in ('pilot64','stratified14','after_retesting')},indent=2))


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('results', type=Path)
    parser.add_argument('out', type=Path)
    args=parser.parse_args()
    report(args.results,args.out)
