"""Group completed families by their least collar in the original order.
This diagnostic runs after the search. The old IDs never affect generation.
"""
import argparse
from pathlib import Path
from collections import Counter
import csv,json
from angular import CoreTopology, load_maps

def collar_head(rings):
    # Reflection reverses the ring and reverses each link around its anchor.
    index={}
    for i,ring in enumerate(rings):
        for v in (ring,[x[:1]+x[:0:-1] for x in ring[::-1]]):
            for j in range(len(v)):
                key=tuple(v[j:]+v[:j])
                assert index.setdefault(key,i)==i
    def head(c):
        t=CoreTopology(c)
        names={}
        for s in t.stars:
            for j,d in enumerate(s):
                names[d]=''.join(str(t.label[x]) for x in s[j:]+s[:j])
        return min(index[tuple(names[d] for d in f)] for f in t.faces)
    return head

def report(out,old):
    rings=json.loads((out/'search/menu.json').read_text())[1]
    earlier=json.loads((old/'search/menu.json').read_text())[1]
    assert earlier==rings
    root=collar_head(rings)
    opened=json.loads((old/'search/coverage.json').read_text())['runs']['ordered']['open_ids']
    keys=['raw','support','bases','cores','types','Z']
    stats={i:Counter() for i in range(len(rings))}
    for column,path in [('raw','search/raw'),('support','search/bases'),('bases','bases')]:
        ids=[root(c) for c in sorted(load_maps(out/(path+'.json.gz')))]
        for i in ids:stats[i][column]+=1
    seen=set()
    with (out/'ancestry.tsv').open() as f:
        for row in csv.DictReader(f,delimiter='\t'):
            b=stats[ids[int(row['base'])]]
            b['types']+=1
            b['Z']+=int(row['first_word']=='Z')
            if row['core'] not in seen:
                seen.add(row['core'])
                b['cores']+=1
    with (out/'original-52.tsv').open('w') as f:
        table=csv.writer(f,delimiter='\t',lineterminator='\n')
        table.writerow(['root','stars',*keys])
        for i in opened:
            table.writerow([i,' '.join(rings[i]),*(stats[i][k] for k in keys)])
    print(len(opened),'former open roots,',sum(bool(stats[i]['bases']) for i in opened),'productive')
    print(sum((stats[i] for i in opened),Counter()))
    print('Bases by root',[(i,stats[i]['bases']) for i in opened if stats[i]['bases']])

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('out',type=Path)
    p.add_argument('old',type=Path)
    a=p.parse_args()
    report(a.out,a.old)
