"""Index all verified pass-six witnesses, their physical markings, and outstanding belts."""
from collections import Counter, defaultdict
import gzip
import json
from parquet_c6_archive import ALLOWED, BASE, canonical, marks
from parquet_c10_dimer_cycle import verify_partition
from parquet_rim10_search_topology import map_code
from parquet_sixty_trivalent_sweep import fingerprint
from parquet_z_3344_paired_anchors import load,save
from parquet_z_trivalent_totals import OUT


def read(name):
    return load(OUT/f'parquet-c6-{name}')


def reconcile():
    anchored=read('anchored-belts.json')
    quad=read('quad-angular.json.gz')['rings']
    arows=anchored['belts']
    lookup={canonical(tuple(map(tuple,r))):f'A{i}' for i,r in enumerate(arows,1)}
    lookup.update({canonical(tuple(map(tuple,r['ring']))):f"Q{r['number']}"
                   for r in quad if r['status']=='interval'})
    assert len(lookup)==122
    archive=read('archive.json.gz')
    std=archive['standards']
    direct=read('anchored-closures.json.gz')
    assert set(direct['free'])=={'79.1','81.1','81.2','81.3'}
    sources=[('trapezoid catalogue and controls',archive['models']),
             ('direct anchored',direct['models']),('three icosahedral openings',read('belt81-models.json.gz')),
             ('uniform three triangles',read('triple-TTTTTT.json.gz')['models']),
             ('cut triangular cupola',read('cut-cupola.json.gz')['models'])]
    for k in (104,106):
        sources.append((f'mixed fold Q{k}',read(f'mixed-pin-{k}.json.gz')['models']))
    for pin in ('square5','square6','pentagon','pentagon-flank','square-flank'):
        rec=read(f'dimer-pin-{pin}.json.gz')
        assert not rec['free']
        sources.append((f'dimer fold {pin}',rec['models']))
    outside={}
    for src,rows in sources:
        for key,r in rows.items():
            if r.get('status','realized')=='realized':
                fs=r['faces']
                assert all(tuple(w) in ALLOWED for _,w in fs)
                code=map_code(fs,None)
                assert fingerprint(code)==key
                if key not in outside:
                    outside[key]=(code,fs,[])
                else:
                    assert outside[key][0]==code
                outside[key][2].append(src)
    data=[]
    belts=defaultdict(list)
    profiles=Counter()
    standard=set(std)
    for key,(_,fs,origins) in sorted(outside.items()):
        marking=[(i,lookup[r]) for i,r in marks(fs)]
        assert marking
        ids={s for _,s in marking}
        for seat in ids:belts[seat].append(key)
        mixed={min(v[i:]+v[:i] for i in range(len(v))) for _,w in fs if len(set(v:=tuple(w)))>1}
        name=''.join(a for a,b in (('Z',(3,3,6,6)),('A',(3,6,3,6))) if b in mixed) or 'constant'
        if key not in standard:
            assert bool(mixed)==(key not in archive['regular_faced'])
            profiles[name]+=1
        data.append(dict(id=key,faces=fs,hexagon_marks=marking,first_source=origins[0],
                         sources=origins,standard=std.get(key)))
    empty=set()
    for path in OUT.glob('parquet-c6-quad-grown-*.json.gz'):
        for r in load(path):
            verify_partition([*r['excluded'],*((j,r['maximum']) for j in r['undecided'])])
            if not r['undecided']:empty.add(r['number'])
    molecules=read('mixed-molecules.json.gz')
    assert {(r['belt'],r['closed']) for r in molecules}=={(112,0),(141,0)}
    empty.update((112,141))
    end=read('mixed-dimer-endpoint.json')
    assert end['belt']==103 and end['closed']==0 and end['assignments']==sum(end['exclusions'].values())
    assert end['endpoint_cells']==next(r for r in read('quad-grown-65536-4-6-103-107.json.gz') if r['number']==103)['undecided']
    empty.add(103)
    seen_all={r['number'] for r in quad if r['status']=='interval'}
    from parquet_c6_pentagon_reconciliation import run as pentagons
    assert set(pentagons()['types'])==set(belts['Q128'])
    from parquet_c6_square_reconciliation import run as squares
    assert set(squares()['types'])==set(belts['Q102'])
    open_quad=sorted(seen_all-empty-{1,102,104,106,128})
    assert not open_quad
    for i in empty:assert not belts[f'Q{i}']
    def num(k): return (k[0],int(k[1:]))
    listed={}
    for r,seat in sorted(lookup.items(),key=lambda a:num(a[1])):
        unverified=seat.startswith('Q') and int(seat[1:]) in open_quad
        keys=belts[seat]
        listed[seat]=dict(fans=r,exhausted=not unverified,including_standard=len(keys),
                           outside_standard=len(set(keys)-standard),types=keys)
    anchored_keys={k for seat in listed if seat.startswith('A') for k in belts[seat]}
    counts=Counter(item['first_source'] for item in data)
    summary=dict(status='open' if open_quad else 'exhausted',open_quadrivalent_belts=open_quad,
                 allowed_constant=[3,4,5,6],allowed_mixed=[[3,3,6,6],[3,6,3,6]],
                 endpoints=anchored['endpoint']['up_to_dihedral'],adjacent=anchored['local']['up_to_dihedral'],
                 matched_belts=len(lookup),including_standard=len(data),outside_standard=len(data)-len(std),
                 standards=std,regular_faced=archive['regular_faced'],face_profiles_outside_standard=profiles,
                 with_anchored_mark=len(anchored_keys),only_all_quadrivalent=len(data)-len(anchored_keys),
                 source_contributions=counts,belts=listed)
    return summary,data


if __name__=='__main__':
    summary,data=reconcile()
    save(OUT/'parquet-pass-6.json',summary)
    output=OUT/'parquet-pass-6-maps.jsonl.gz'
    blob=b''.join(json.dumps(v,separators=(',',':')).encode()+b'\n' for v in data)
    output.write_bytes(gzip.compress(blob,mtime=0))
    assert gzip.decompress(output.read_bytes())==blob
    print({s:summary[s] for s in ('status','open_quadrivalent_belts','including_standard','outside_standard','with_anchored_mark','only_all_quadrivalent','source_contributions')})
