"""II. Develop one base or the full angular list. No generation records are read."""
import argparse
from collections import Counter
from multiprocessing import get_context
from pathlib import Path

from common import OUT, branch, dump_maps, load_maps, paired, phase, summary
from census import bevels, classify, restore
from from_z import base


def children(b):
    """The three inverse choices, then the necessary core tests, up to reflection."""
    assert base(b) == b and not paired(b)
    trial = set()
    for middle in bevels.variants(b):
        trial.update(restore(middle)[1])
    cores = {c for c in trial if classify(c) == 'kept' and base(c) == b}
    assert cores, 'Angular base without a core'
    return cores


def develop(bases, out, workers):
    phase.install()
    direct = {i:b for i,b in bases.items() if paired(b)}
    # A paired base describes its own collection of independent bevel sets.
    # These cores need no 3535 openings. Keep the collection compressed.
    from assemble import featured, CoreTopology
    for b in direct.values():
        assert base(b) == b and featured(CoreTopology(b))
        assert {d for d,e in enumerate(CoreTopology(b).twin)
                if d < e and b[d][0] == b[e][0] == 10} == set(bevels.sites(b))
    ordinary = {i:b for i,b in bases.items() if i not in direct}
    parents = {}
    with get_context('fork').Pool(workers) as pool:
        for i, cs in zip(ordinary, pool.imap(children, ordinary.values()), strict=True):
            assert cs.isdisjoint(parents)
            parents.update(dict.fromkeys(cs, i))
    assert set(parents.values()) == set(ordinary)
    out.mkdir(parents=True, exist_ok=True)
    dump_maps(out/'cores.json.gz', parents)
    dump_maps(out/'paired.json.gz', direct.values())
    with (out/'parent.tsv').open('w') as f:
        print('kind','index','base',sep='\t',file=f)
        for j,c in enumerate(sorted(parents)):
            print('ordinary',j,parents[c],sep='\t',file=f)
        for j,i in enumerate(sorted(direct, key=direct.get)):
            print('paired',j,i,sep='\t',file=f)
    summary(out/'cores.json',dict(bases=len(bases), ordinary=len(parents),
            paired_families=len(direct), by_label=Counter(map(branch,parents))))


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--bases', type=Path, default=OUT/'bases.json.gz')
    p.add_argument('--base', type=int, help='one zero-based row of --bases')
    p.add_argument('--out', type=Path)
    p.add_argument('--workers', type=int, default=6)
    args = p.parse_args()
    if args.workers < 1:
        p.error('Specify a positive worker count')
    bases = dict(enumerate(sorted(load_maps(args.bases))))
    out = args.out or OUT
    if args.base is not None:
        if args.base not in bases:
            p.error('Base index out of range')
        bases = {args.base:bases[args.base]}
        out = args.out or OUT/f'base-{args.base}'
    develop(bases, out, args.workers)
