"""Read every B mark on the finite single-quadrivalent belts outside Q9, Q25 and Q27."""
from collections import Counter, defaultdict
from hashlib import sha256
from pathlib import Path
import json

from parquet_sixty_43443_controls import physical_b_layers
from parquet_sixty_trivalent_sweep import DATA, atomic_json, encode_code, facet_code, fingerprint
from parquet_trivalent_survey import move_pattern

BASE = DATA/'parquet-sixty-single-quad'
LARGE = {9,25,27}
OUT = DATA/'parquet-pass-b-union'/'single-finite.json'


def run(on_map=None):
    sources={}
    def load(path):
        data=path.read_bytes()
        sources[str(path.relative_to(BASE))]=sha256(data).hexdigest()
        return json.loads(data)
    summary=load(BASE/'summary.json')
    supplement=load(BASE/'b23-quadrivalent-upper-summary.json')
    expected={r['belt']:r['exact_closed_type_count'] for r in summary['patterns']['acute']['belts']}
    expected[23]=supplement['closed_types_for_belt_23']
    def normalize(s):
        r=tuple(map(tuple,s))
        return min(r,move_pattern(r,0,-1))
    rings={normalize(r['corner_states']):r['belt'] for r in summary['patterns']['acute']['belts']}
    assert len(rings)==27
    indexed=defaultdict(set)
    observed={}
    def add(b,entries):
        for row in entries:
            if row['metric_status']!='realized':continue
            code=encode_code(row['unmarked_code'])
            uid=row['unmarked_map_sha256']
            assert fingerprint(code)==uid
            indexed[b].add(uid)
            if uid in observed:
                assert code==observed[uid][0] and b in observed[uid][1]
                continue
            assert code==facet_code(row['facets'])
            faces=[(tuple(f['vertices']),tuple(f['angles'])) for f in row['facets']]
            marks=list(physical_b_layers(faces))
            allsingle={rings[normalize(m.belt)] for m in marks if m.degrees==(4,3,3,3,3)}
            assert b in allsingle
            degrees={''.join(map(str,m.degrees)) for m in marks}
            observed[uid]=code,allsingle,degrees
            if on_map is not None:on_map(uid,code,faces,marks,rings)

    for b in sorted(set(expected)-LARGE):
        folder=BASE/'acute'/f'belt-{b:03d}'
        if b in (12,26):
            terminal=load(BASE/f'terminal-belt-{b:03d}.json')
            assert terminal['complete']
            add(b,terminal['maps'])
        else:
            for p in sorted(folder.glob('layer-*.json')):
                doc=load(p)
                if b==23 and p.name=='layer-0001.json':continue
                assert doc['result']['complete']
                add(b,doc['result']['maps'])
        if b==23:
            for p in sorted((BASE/'b23-closures').glob('belt-*/layer-*.json')):
                d=load(p)['result']
                assert d['complete']
                add(b,d['maps'])
            flat=load(folder/'caps-0001.json')
            add(b,[r['map'] for r in flat.values() if r['status']=='realized'])
            for r in load(BASE/'b23-symmetric-six-quad.json')['assignments']:add(b,r['result']['maps'])
        assert len(indexed[b])==expected[b],(b,len(indexed[b]),expected[b])

    combinations=Counter();exclusive=[]
    for uid,(code,marks,degrees) in observed.items():
        assert set(indexed).intersection(marks)=={b for b in indexed if uid in indexed[b]}
        old=([0] if '33333' in degrees else [])+sorted(LARGE&marks)
        combinations[tuple(old)]+=1
        if not (marks&LARGE):
            exclusive.append(dict(id=uid,finite_belts=sorted(marks),other_degrees=sorted(degrees-{'43333'})))
    return dict(scope='All Q1..Q27 except the three large belts, with all B marks read on each unmarked map. 0 denotes the trivalent mark.',
                finite_union=len(observed),per_belt={b:len(v) for b,v in indexed.items()},
                outside_three_large=len(exclusive),outside_three_large_and_trivalent=combinations[()],
                membership_histogram={','.join(map(str,k)) or 'none':v for k,v in sorted(combinations.items())},
                rows_outside_large=sorted(exclusive,key=lambda r:r['id']),input_sha256=sources)
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run with assertions enabled')
    d=run()
    atomic_json(OUT,d)
    print({k:v for k,v in d.items() if k not in ('input_sha256','rows_outside_large')})
