"""Structural audit of the recorded minimal masks. No enumeration inputs."""
from collections import Counter,defaultdict
import json
from matching import BASE,edges


def read(name):
    path=BASE/'reductions'/name
    return map(json.loads,path.read_text().splitlines())


def category(f,rec):
    groups=rec['local']
    own={v:i for i,g in enumerate(groups) for v in g['vertices']}
    zero=set(map(tuple,rec['zero']))
    strips=set()
    covered=[len(g['vertices'])==2 for g in groups]
    repeated=False
    for vs,w in f:
        z=[e for e in edges(vs) if e in zero]
        if len(z)==len(vs):
            i=own[vs[0]]
            if set(vs)==set(groups[i]['vertices']):
                covered[i]=True
        elif len(z)==2:
            pair=tuple(sorted(own[e[0]] for e in z))
            if pair in strips:
                repeated=True
            strips.add(pair)
    if not all(covered):
        return 'other vertex'
    if repeated:
        return 'several strips'
    return 'single face' if any(len(g['vertices'])>2 for g in groups) else 'edge only'


def run():
    data={r['code']:r['faces'] for r in read('elementary-maps.jsonl')}
    counts=Counter()
    by_child=defaultdict(set)
    for r in read('elementary-steps.jsonl'):
        k=r['child']
        c=category(data[k],r)
        counts[c]+=1
        by_child[k].add(c)
    def best(children):
        return Counter(next(c for c in ['edge only','single face','several strips','other vertex']
                            if c in by_child[k]) for k in children if by_child[k])
    import gzip
    from compare import ARCHIVE,audit
    from reduce_maps import key
    with gzip.open(ARCHIVE,'rt') as stream:
        archive=json.load(stream)['types']
    targets=set()
    for row in archive.values():
        f=row['faces']
        p,u,r=audit(f)
        if r and p+u<=9:
            targets.add(key(f))
    report=dict(masks=counts,best_per_child=best(data),best_per_recorded_target=best(targets))
    print(report)
    (BASE/'terminal-growth/openings/scope.json').write_text(json.dumps(report,indent=2)+'\n')


if __name__=='__main__':
    run()
