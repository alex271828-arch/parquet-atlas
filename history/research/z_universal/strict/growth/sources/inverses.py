"""Independently contract every child, recording all elementary P-preserving zero sets."""
from collect import *
from saturate import rows,tag,as_jsonl
from elementary import covers
from reduce_maps import edges
from fastphase import phase
from collections import Counter
import networkx as nx
import multiprocessing as mp

def parents(f):
    m={x for v,w in f if len(v)==5 for x in edges(v)}
    ans=[]
    for zero,g in covers(f):
        if zero & m:continue
        h=nx.Graph()
        h.add_edges_from(zero)
        sizes=sorted([len(t) for t in nx.connected_components(h)],reverse=True)
        ans.append(dict(parent=tag(g),copies=sizes,edges=sorted(zero)))
    return dict(child=tag(f),reductions=ans)

def run(path,workers):
    phase.install()
    out=path/'generation'
    approved={tag(r['faces']) for r in rows(out/'types.jsonl')}
    sources={tag(r['faces']) for r in rows(path/'cores.jsonl')}
    arcs={(r['parent'],c) for r in rows(out/'parents.jsonl') for c in r['proposals'] if c in approved}
    recovered=set()
    roots=set()
    mult=Counter()
    best=Counter()
    with mp.get_context('fork').Pool(workers) as pool,(path/'inverses.jsonl').open('w') as stream:
        for row in pool.imap(parents,(r['faces'] for r in rows(out/'types.jsonl')),chunksize=10):
            child=row['child']
            opts=row['reductions']
            if not opts:roots.add(child)
            else:best[min(c['copies'][0] for c in opts)]+=1
            for r in opts:
                mult[r['copies'][0]]+=1
                recovered.add((r['parent'],child))
            print(json.dumps(row,separators=(',',':')),file=stream)
    require(roots==sources,'source disagreement')
    require(recovered==arcs,('parent mismatch',len(arcs-recovered),len(recovered-arcs)))
    data=dict(sources=len(sources),distinct_pairs=len(arcs),zero_sets=sum(mult.values()),
        by_largest_split=dict(sorted(mult.items())),best_per_child=dict(sorted(best.items())))
    (path/'inverses.json').write_text(json.dumps(data,indent=2)+'\n')
    print(data)
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('path',type=Path)
    p.add_argument('--workers',type=int,default=5)
    a=p.parse_args()
    run(a.path,a.workers)
