"""Independently exhaust the B cores with a realizable five-word base.

Reads the Z proof's output and its no-Z boundary, never a B code.
"""
import argparse,json
from pathlib import Path
from multiprocessing import get_context
from census import generate,dump_maps,load_maps,summary,OUT,phase,peel,fuse,bevels,wheels,CoreTopology
from parquet_rim10_search_topology import map_code
import certify_small

def base(c):
    return bevels.suppress(peel(fuse(c)))

def main(a):
    folder=a.out
    folder.mkdir(exist_ok=True,parents=True)
    inputs=set()
    for src in (a.source/'boundary/no-z.jsonl',a.source/'generation/types.jsonl'):
        with src.open() as f:
            for line in f:
                raw=json.loads(line)['faces']
                t=map_code([(tuple(v),tuple(w)) for v,w in raw],None)
                assert t not in inputs
                inputs.add(t)
    # Being reduced is a combinatorial condition on a valid map.
    reduced={c for c in inputs if not wheels.wheels(CoreTopology(c))
             and fuse(c)==c and bevels.suppress(c)==c}
    path=folder/'bases.json.gz'
    dump_maps(path,reduced)
    phase.install()
    with get_context('fork').Pool(a.workers) as pool:
        generate(path,folder,pool)
    a.input=folder/'survivors.json.gz'
    certify_small.run(a)
    report=json.loads((folder/'certified.json').read_text())
    assert set(report['outcomes'])<={'strict','excluded'}
    positive=load_maps(folder/'certified.json.gz')
    with get_context('fork').Pool(a.workers) as pool:
        back=set(pool.imap_unordered(base,positive,chunksize=12))
    assert back<=reduced
    dump_maps(folder/'contributing-bases.json.gz',back)
    summary(folder/'result.json',dict(inputs=len(inputs),reduced=len(reduced),contributing=len(back),
                                       cores=len(positive),excluded=report['outcomes'].get('excluded',0)))

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--source',type=Path,default=OUT.parent/'z-universal/strict/terminal-growth/sources')
    p.add_argument('--out',type=Path,default=OUT/'from-z')
    p.add_argument('--workers',type=int,default=4)
    if not __debug__:raise RuntimeError('enable assertions')
    main(p.parse_args())
