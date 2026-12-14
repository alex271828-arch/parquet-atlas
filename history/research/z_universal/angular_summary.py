"""Partition the actual outputs by first face word and shared ancestors."""
import argparse
from collections import Counter,defaultdict
import csv
from pathlib import Path
from angular import CoreTopology,has_z,load_maps,map_code,summary,phase,matrix,feasible


def standards():
    """Two n-cycles with a rectangular or triangular band between them."""
    for n in (3, 4, 5):
        a, b = tuple(range(n)), tuple(range(n, 2*n))
        for kind in ('prism', 'antiprism'):
            faces = [a, b]
            for i in range(n):
                j = (i + 1) % n
                if kind == 'prism':
                    faces.append((a[i], a[j], b[j], b[i]))
                else:
                    faces.extend(((a[i], a[j], b[i]), (a[j], b[j], b[i])))
            yield f'{n}-{kind}', map_code([(f, (len(f),)*len(f)) for f in faces], None)


def check_metric(b):
    columns,slots=matrix(CoreTopology(b))
    return feasible(columns,set(range(len(columns)-len(slots))),set(slots.values()))


def report(folder):
    phase.install()
    maps=[sorted(load_maps(folder/(name+'.json.gz'))) for name in ('bases','cores','types')]
    bases,cores,types=maps
    standard={b:name for name,b in standards()}
    assert len(standard)==6 and set(standard)<=set(types)
    with (folder/'ancestry.tsv').open() as f:
        records=list(csv.DictReader(f,delimiter='\t'))
    assert len(records)==len(types)
    owners=defaultdict(set)
    for i,r in enumerate(records):
        assert int(r['type'])==i
        owners[int(r['core'])].add(int(r['base']))
    assert all(len(v)==1 for v in owners.values()) and len(owners)==len(cores)
    seen={x:[] for x in range(len(bases))}
    for i,r in enumerate(records):
        seen[int(r['base'])].append((i,int(r['core']),r['first_word']))
    assert all(seen.values())
    branches=['Z','5','A','4','3']
    with (folder/'base-families.tsv').open('w') as f:
        rows=csv.writer(f,delimiter='\t',lineterminator='\n')
        rows.writerow(['base','has_Z','uncut_metric','all_cores','all_types','standard','finite_cores',
                       'finite_types',*branches])
        for j,b in enumerate(bases):
            a=seen[j]
            names=[standard[types[i]] for i,c,w in a if types[i] in standard]
            finite=[(i,c,w) for i,c,w in a if types[i] not in standard]
            counts=Counter(w for i,c,w in finite)
            rows.writerow([j,int(has_z(CoreTopology(b))),int(check_metric(b)),len({c for i,c,w in a}),len(a),
                           ','.join(names),len({c for i,c,w in finite}),len(finite),*[counts[k] for k in branches]])
    result={}
    for name,skip in [('all',set()),('finite',set(standard))]:
        keep=[(int(r['base']),int(r['core']),i,r['first_word'])
              for i,r in enumerate(records) if types[i] not in skip]
        data=dict(by_word=Counter(w for _,_,_,w in keep))
        for index,kind in enumerate(['bases','cores','types']):
            families=defaultdict(Counter)
            for line in keep:
                families[line[index]]['Z' if line[-1]=='Z' else 'other']+=1
            data[kind]={'total':len(families)}
            groups=defaultdict(list)
            for j,c in families.items():
                groups['shared' if len(c)>1 else next(iter(c))].append(j)
            for label,ids in groups.items():
                data[kind][label]=dict(families=len(ids),types=dict(sum((families[j] for j in ids),Counter())))
            if name=='finite':
                sub=folder/name
                sub.mkdir(exist_ok=True)
                dump_subset(sub,kind,maps[index],families)
        result[name]=data
    summary(folder/'families.json',result)


def dump_subset(folder,name,codes,ids):
    from angular import dump_maps
    dump_maps(folder/(name+'.json.gz'),{codes[i] for i in ids})


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('folder',type=Path)
    report(p.parse_args().folder)
