"""Audit a bounded sample of the stopped five-face frontier, never resuming it."""
from collections import Counter
from pathlib import Path
import csv
import gzip
import hashlib
import json
import math
from statistics import mean,median,stdev
import sys
from five_generations import summary


def compare_lengths(folder, rows, jobs):
    def read(name):
        return {s['id']:s for s in csv.DictReader((folder/(name+'.csv')).open())}
    a=read('base512')
    b=read('early512')
    prior={r['id']:r for r in rows}
    ids=[s.split()[0] for s in jobs[:512]]
    assert a.keys()==b.keys()=={k for k in ids if prior[k]['status']!='rejected'}
    assert all(a[k][s]==prior[k][s] for k in a for s in ('nodes','child_survivors','candidates','visits','donated'))
    results={}
    for name,group in [('original',a),('length_checks',b)]:
        d={f:sum(int(s.get(f,0)) for s in group.values()) for f in ('nodes','donated','child_survivors','length_tests','length_rejects','candidates')}
        d.update(Counter(s['status'] for s in group.values()))
        d['cpu_seconds']=sum(int(s['search_us'])+int(s['children_us']) for s in group.values())/1e6
        d['left_work']=sum(int(s['child_survivors'])>0 for s in group.values())
        results[name]=d
    return results


def required_z(line, sample):
    # Each Q in the saved state has seven possible markings. The three
    # low bits stand for R and the two rotations of A. The four high
    # bits stand for Z. Count only those Q already forced to be Z.
    b=bytes.fromhex(line.split()[-1])
    nf=int.from_bytes(b[:2],'little')
    nd=int.from_bytes(b[2:4],'little')
    assert len(b)==14+nf*2+nd*20 and nf==int(sample['nf'])
    words=b[14:14+2*nf:2].decode('ascii')
    masks=b[15:14+2*nf:2]
    assert all(words.count(c)==int(sample[c]) for c in 'TQP')
    assert all((0<m<128) if c=='Q' else m==0 for c,m in zip(words,masks))
    return sum(m!=0 and not (m&7) for m in masks)


def validate_generations(folder, manifest, initial, limit):
    data=json.loads((folder/'generations.json').read_text())
    assert data['limit']==limit
    cut={r['id']:r for r in initial if int(r['child_survivors'])}
    with (folder/'again.csv').open() as f:
        replay=list(csv.DictReader(f))
    assert len(replay)==len(cut) and {r['id'] for r in replay}==cut.keys()
    assert all(all(cut[r['id']][k]==v for k,v in r.items() if not k.endswith('_us')) for r in replay)
    population=manifest['population']
    for i,stats in enumerate(data['stages']):
        if i==0:
            rows=initial
        else:
            with (folder/f'round{i}.csv').open() as f:
                rows=list(csv.DictReader(f))
            assert len(rows)==min(data['size'],data['stages'][i-1]['offspring'])
            assert {int(r['id']) for r in rows}==set(range(1,len(rows)+1))
            assert all(r['filter']=='approved' and int(r['visits'])<=limit for r in rows)
        assert summary(rows,population,i)==stats
        population=stats['next_population']
    assert math.isclose(sum(s['ideal_days'] for s in data['stages']),data['total_ideal_days'],rel_tol=1e-14)
    return data


def validate_repeat(folder, original, limit):
    meta=json.loads((folder/'jobs.json').read_text())
    assert all(meta[k]==original[k] for k in ('identity','population','sample'))
    assert meta['seed']!=original['seed']
    path=folder/'jobs.txt'
    raw=path.read_bytes() if path.exists() else gzip.decompress((folder/'jobs.txt.gz').read_bytes())
    assert hashlib.sha256(raw).hexdigest()==meta['sha256']
    source={line.split()[0]:line.split()[1] for line in raw.decode('ascii').splitlines()}
    with (folder/'sample.csv').open() as f:
        initial=list(csv.DictReader(f))
    assert len(initial)==len(source)==meta['sample']
    assert {r['id']:r['phase'] for r in initial}==source
    return dict(manifest=meta,stages=validate_generations(folder,meta,initial,limit))


def tree_cost(folder):
    # Audit each individual reservoir weight and the two unsampled controls.
    result={}
    for cap in [9,12]:
        native,z,last=(folder/f'tree-control{cap}.txt').read_text().splitlines()
        assert last==f'Z candidate keys agree through {cap} faces'
        assert native.split()[-1]==z.split()[-1]
        result[cap]=dict(Z_candidate_keys=int(z.split()[-1]),
                         native_nodes=int(native.split()[2]),Z_nodes=int(z.split()[2]))
    batches=[('small',4096),('large',4096)]
    for name,width in [('screen8',256),('wide8',2048),('wide4',1024)]:
        if (folder/f'tree-{name}.csv').exists():
            batches.append((name,width))
    modes=[]
    for name,width in batches:
        with (folder/f'tree-{name}.csv').open() as f:
            rows=list(csv.DictReader(f))
        assert len(rows)==len(set(r['seed'] for r in rows))==(2 if name=='small' else 64)
        for r in rows:
            assert int(r['width'])==width and int(r['limit'])==(9 if name=='small' else 92)
            pairs=[tuple(map(int,s.split('/'))) for s in r['levels'].split()]
            assert len(pairs)==int(r['depth']) and pairs[-1][1]==0
            assert sum(a for a,b in pairs)==int(r['visited'])
            assert sum(b>width for a,b in pairs)==int(r['saturated'])
            m=1 if r['mode']=='Z' else 3
            w=1
            total=0
            for a,b in pairs:
                assert m==a
                total+=w*a
                m=min(b,width)
                if m:w*=b/m
            assert math.isclose(total,float(r['nodes']),rel_tol=1e-12)
            if name=='small':
                assert total==result[9][r['mode']+'_nodes'] and int(r['saturated'])==0
        if name=='large':
            modes.extend([('native','native',rows),('Z','Z',rows)])
        if name not in ('small','large'):
            modes.extend([(f'native{width}','native',rows),(name,'screen'+name[-1],rows)])
    for key,mode,rows in modes:
        group=[r for r in rows if r['mode']==mode]
        assert len(group)==32
        nodes=[float(r['nodes']) for r in group]
        days=[float(r['cpu_seconds'])/86400/32 for r in group]
        result[key]=dict(repetitions=len(group),width=int(group[0]['width']),mean_nodes=mean(nodes),
                          median_nodes=median(nodes),min_nodes=min(nodes),max_nodes=max(nodes),
                          relative_se=stdev(nodes)/(mean(nodes)*len(nodes)**.5),
                          mean_ideal_days=mean(days),median_ideal_days=median(days))
    result['scope']='Topology growth starting from empty input. Native uses maximum valence. Z chooses a canonical long base. The screen and wide trials check queue predicates after every four or eight moves and omit the saved disk bank. None resolves final markings in the large sample. These are different workloads from the queue replay.'
    return result


def report(folder, status, limit):
    saved=json.loads(status.read_text())
    assert saved['state']=='stopped'
    left=saved['initial_jobs']+saved['donated_jobs']-saved['search_approved']-saved['search_unchecked']-saved['filter_rejected']
    assert left==saved['queue_entries']
    manifest=json.loads((folder/'jobs.json').read_text())
    assert manifest['population']==left
    path=folder/'jobs.txt'
    raw=path.read_bytes() if path.exists() else gzip.decompress((folder/'jobs.txt.gz').read_bytes())
    assert hashlib.sha256(raw).hexdigest()==manifest['sha256']
    lines=raw.decode('ascii').splitlines()
    source={line.split()[0]:line.split()[1] for line in lines}
    joint={l.split()[0]:tuple(map(int,l.split()[1:3])) for l in (folder/'joint.txt').read_text().splitlines()}
    samples=list(csv.DictReader((folder/'sample.csv').open()))
    assert len(source)==len(samples)==manifest['sample']
    assert {s['id']:s['phase'] for s in samples}==source and joint.keys()==source.keys()
    def total(key,rows=samples):
        return sum(int(r[key]) for r in rows)
    for s in samples:
        assert int(s['T'])+int(s['Q'])+int(s['P'])==int(s['nf'])
        assert int(s['nodes'])+int(s['label_nodes'])==int(s['visits'])<=limit
        assert 0<=int(s['child_survivors'])<=int(s['donated'])
        assert (s['status']=='cut')==(int(s['donated'])>0)
        if s['status']=='cut':assert int(s['visits'])==limit
    cleared=[r for r in samples if not int(r['child_survivors'])]
    def split(rows):
        return dict(n=len(rows),joint_fails=sum(not joint[s['id']][0] for s in rows),
                    narrowed=sum(joint[s['id']][1]>0 for s in rows),
                    removes=sum(joint[s['id']][1] for s in rows),
                    surviving_continuations=total('child_survivors',rows))
    clock={k:total(k+'_us')/1.e6 for k in ('filter','search','children')}
    by_id={r['id']:r for r in samples}
    groups={'0':[],'1':[],'2+':[]}
    for line in lines:
        row=by_id[line.split()[0]]
        n=required_z(line,row)
        groups[str(n) if n<2 else '2+'].append(row)
    waves=validate_generations(folder,manifest,samples,limit) if (folder/'generations.json').exists() else None
    repeat=folder.parent/'replay-b'
    other=validate_repeat(repeat,manifest,limit) if (repeat/'generations.json').exists() else None
    tree=tree_cost(folder) if (folder/'tree-large.csv').exists() else None
    coverage=json.loads((folder/'coverage.json').read_text())
    assert coverage['raw_candidates']==saved['candidates']
    assert len(coverage.pop('missing_ids'))==coverage['missing']
    return dict(lengths_local=compare_lengths(folder,samples,lines),
                forced_Z_at_start={k:split(v) for k,v in groups.items()},
                generations=waves,repeat=other,from_zero=tree,
                saved={k:saved[k] for k in ('version','initial_jobs','nodes','candidates','donated_jobs',
                  'search_approved','filter_rejected','queue_entries','approved_entries','unchecked_entries')},
                manifest=manifest,limit=limit,trial=split(samples),status=Counter(r['status'] for r in samples),
                filters=Counter(r['filter'] for r in samples),cleared=len(cleared),
                pending=split([r for r in samples if int(r['child_survivors'])]),
                passed=split([r for r in samples if r['status']!='rejected']),
                donated=total('donated'),visits=total('visits'),cpu_seconds=clock,
                one_wave_ideal_machine_days=sum(clock.values())*left/len(samples)/32/86400,
                coverage=coverage,
                caution='A fixed node limit approximates one five-second slice. The successor population has another distribution. This does not predict time to exhaustion.')


if __name__=='__main__':
    data=report(Path(sys.argv[1]),Path(sys.argv[2]),int(sys.argv[3]))
    Path(sys.argv[4]).write_text(json.dumps(data,indent=2)+'\n')
    print({k:v for k,v in data.items() if k not in ('coverage','manifest','saved','generations')})
