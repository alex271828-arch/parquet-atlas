"""I. Find angular bases. No core or polyhedron catalogue is used."""
import argparse
from collections import Counter
from multiprocessing import get_context
from pathlib import Path
import subprocess
import sys
from common import LIB, OUT, ROOT, branch, dump_maps, load_maps, phase, summary
from support import viable


def search(out, workers, seven_work):
    """Recompute the two longer searches, stopping at reduced angular maps."""
    seven = ['--work', str(ROOT/'tmp/b-universal/stages/seven')]
    if seven_work:
        seven = ['--mode', 'assemble', '--work', str(seven_work.resolve())]
    for name, options in [('seven/all.py', [*seven, '--screen-only', '--workers', str(workers),
                                           '--out', out/'seven']),
                          ('ten/assemble.py', ['--angular-only', '--out', out/'ten'])]:
        subprocess.run([sys.executable, '-B', LIB/name, *options], check=True, cwd=ROOT)


def short_search(continuous=True):
    from stages import oct, large
    from flint import ctx
    if continuous:
        from eight.continuous import check_all
        e = oct.E
        with ctx.workprec(224):
            check_all(e.quad, e.WORDS, e.tests, e.rim, e.extend)
    eight = oct.reduced()
    big = {}
    with ctx.workprec(192):
        for n,k in [(12,4),(16,4),(20,4),(20,5)]:
            caps = large.reduced_caps(n,k)
            assert caps == large.reduced_caps(n,k,reverse=True)
            big.update(caps)
    return eight, big


def collect(out, workers, eight, big):
    from stages import oct
    from from_z import base
    phase.install()
    groups = [load_maps(out/'seven/screened.json.gz'), eight, set(big),
              load_maps(out/'ten/raw.json.gz'), load_maps(out/'ten/paired.json.gz')]
    candidates = sorted(set().union(*groups))
    assert len(candidates) == sum(map(len, groups))
    assert all(base(b) == b for b in candidates)
    with get_context('fork').Pool(workers) as pool:
        keep = pool.imap(viable, candidates, chunksize=5)
        bases = {b for b, ok in zip(candidates, keep, strict=True) if ok}
    # Independent constructive witnesses on these uncut bases.
    assert bases & eight == set(oct.shells())
    for b in bases & eight:
        oct.sites(b)
    assert bases.intersection(big) == {b for b, flag in big.items() if flag}
    dump_maps(out/'candidates.json.gz', candidates)
    dump_maps(out/'bases.json.gz', bases)
    summary(out/'bases.json', dict(candidates=len(candidates), bases=len(bases),
             before=Counter(map(branch,candidates)), after=Counter(map(branch,bases))))


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--out', type=Path, default=OUT)
    p.add_argument('--workers', type=int, default=6)
    mode = p.add_mutually_exclusive_group()
    mode.add_argument('--seven-work', type=Path, help='audit and use completed vertex worker logs')
    mode.add_argument('--reuse-angular', action='store_true', help='reuse the seven and ten angular searches in --out')
    p.add_argument('--use-continuous-lemma', action='store_true', help='cite the octagon exclusion instead of replaying it')
    args = p.parse_args()
    if args.workers < 1:
        p.error('Specify a positive worker count')
    out = args.out.resolve()
    out.mkdir(parents=True, exist_ok=True)
    if not args.reuse_angular:
        search(out, args.workers, args.seven_work)
    collect(out, args.workers, *short_search(not args.use_continuous_lemma))
