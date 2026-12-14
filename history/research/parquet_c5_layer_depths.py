"""Measure face layers grown through all vertices of each marked pentagon.

Run from the project root with python3 research/parquet_c5_layer_depths.py.
"""
from collections import Counter, defaultdict
import gzip
import json
from pathlib import Path


OUT = Path(__file__).resolve().parent.parent / 'output'


def shell_sizes(neighbors, source):
    seen = {source}
    frontier = seen.copy()
    sizes = []
    while frontier:
        sizes.append(len(frontier))
        frontier = set().union(*(neighbors[f] for f in frontier)) - seen
        seen.update(frontier)
    if len(seen) != len(neighbors):
        raise ValueError('disconnected face map')
    return tuple(sizes)


def measure():
    ledger = json.loads((OUT/'parquet-pass-5.json').read_text())
    marks, greatest, least = Counter(), Counter(), Counter()
    h82 = Counter()
    maximum = -1
    extremal = {}
    with gzip.open(OUT/'parquet-pass-5-maps.jsonl.gz', 'rt') as records:
        for line in records:
            body = json.loads(line)
            faces = [face for face, _ in body['faces']]
            at = defaultdict(set)
            for f,face in enumerate(faces):
                for v in face:
                    at[v].add(f)
            neighbors = [set().union(*(at[v] for v in face))-{f} for f,face in enumerate(faces)]
            assert {f for f,_ in body['pentagon_marks']}=={f for f,face in enumerate(faces) if len(face)==5}
            sizes = {f:shell_sizes(neighbors,f) for f,_ in body['pentagon_marks']}
            depths = {f:len(s)-1 for f,s in sizes.items()}
            local = max(depths.values())
            greatest[local] += 1
            least[min(depths.values())] += 1
            marks.update(depths.values())
            h82.update(sizes[f] for f,belt in body['pentagon_marks'] if belt=='H82')
            if local > maximum:
                maximum = local
                extremal.clear()
            if local == maximum:
                key = body['id']
                extremal[key] = {
                    'name':ledger['regular_faced'].get(key),
                    'all_pentagon_depths':dict(Counter(depths.values())),
                    'deepest_pentagons':[
                        {'face':f,'belt':belt,'shell_sizes':sizes[f]}
                        for f,belt in body['pentagon_marks'] if depths[f]==maximum
                    ],
                }
    return {
        'adjacency':'Two distinct faces share at least one vertex. Root pentagon at depth zero.',
        'types':sum(greatest.values()), 'pentagon_marks':sum(marks.values()),
        'depth_by_mark':dict(sorted(marks.items())),
        'largest_depth_per_type':dict(sorted(greatest.items())),
        'smallest_depth_per_type':dict(sorted(least.items())),
        'maximizers':extremal,
        'h82_shell_sizes':[{'sizes':s,'markings':n} for s,n in h82.items()],
    }


if __name__=='__main__':
    result = measure()
    (OUT/'parquet-c5-layer-depths.json').write_text(json.dumps(result,indent=2)+'\n')
    print({k:v for k,v in result.items() if k!='maximizers'})
    print([(r['name'],r['all_pentagon_depths']) for r in result['maximizers'].values()])
