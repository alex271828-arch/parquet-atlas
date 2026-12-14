"""Independent AFTER-the-fact overlap audit. Never used in search or timing.

The input gzip stream is one hex-encoded code per line from the read-only
marked_maps_v1 table. --compact points to the original v1.5 compact folder.
"""
from argparse import ArgumentParser
from collections import Counter
import gzip
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0,str(ROOT/'research'))
from parquet_small_z_final_catalogue import canonical


def faces(m):
    nxt,twin=m['dnext'],m['twin']
    ids={}
    for i in range(len(twin)):
        if i in ids: continue
        d=i
        while d not in ids:
            ids[d]=i
            d=nxt[twin[d]]
        assert d==i
    assert len(set(ids.values()))==m['V']
    groups=[[] for _ in m['ftype']]
    for d,f in enumerate(m['dface']):groups[f].append(d)
    labels={60:3,90:4,108:5,120:6}
    return [([ids[d] for d in ds],[labels[m['dang'][d]] for d in ds]) for ds in groups]


def audit(args):
    sys.path.insert(0,str(args.compact.resolve()))
    from compact_maps import decode
    catalogue=json.load(gzip.open(ROOT/'output/parquet-small-z-4455-search/pass-z-final/pass-z-catalogue.json.gz'))
    known={tuple(tuple(i for pair in zip(w,v) for i in pair) for v,w in r['faces']):key
           for key,r in catalogue['types'].items()}
    assert len(known)==catalogue['count']
    zcounts=Counter()
    matched=set()
    other=set()
    seen=set()
    with gzip.open(args.stream,'rt') as f:
        for line in f:
            m=decode(bytes.fromhex(line))
            n=m['ftype'].count('Z')
            zcounts[n]+=1
            if not n:continue
            code=canonical(faces(m))
            seen.add(code)
            if code in known:matched.add(known[code])
            else:other.add(code)
    assert len(seen)==len(matched)+len(other)
    missing=sorted(set(known.values())-matched)
    report=dict(raw_candidates=sum(zcounts.values()),by_Z=zcounts,
                distinct_with_Z=len(seen),catalogue=len(known),matched=len(matched),
                extra_candidates=len(other),missing=len(missing),
                missing_by_P=Counter(catalogue['types'][m]['pentagons'] for m in missing),
                missing_ids=missing)
    print({k:v for k,v in report.items() if k!='missing_ids'})
    args.out.write_text(json.dumps(report,indent=2)+'\n')


if __name__=='__main__':
    parser=ArgumentParser(description=__doc__)
    parser.add_argument('stream',type=Path)
    parser.add_argument('--compact',type=Path,required=True)
    parser.add_argument('--out',type=Path,required=True)
    audit(parser.parse_args())
