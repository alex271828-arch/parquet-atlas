"""Finish a seven-word angular census using only full canonical dart codes.

Input is a gzip JSON array of distinct maps, each a list of triples
(corner, successor, twin). Keep positive and nonmetric bases alike.
Invert the reduction on all survivors, certify each possible
ordinary core, and check its reduction back to a screened input. All
identifications include reflection. No B or Z catalogue is read.
"""
import argparse
from collections import Counter
import gzip
import json
from multiprocessing import get_context
import os
from pathlib import Path
import shlex
import subprocess
import sys
from tempfile import TemporaryDirectory
from time import monotonic

for var in ('OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS'):
    os.environ[var] = '1'
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from census import (CoreTopology, bevels, classify, count, dump_maps, fuse, load_maps,
                    phase, restore, summary, valid, wheels)
from from_z import base
from length_test import GROWTH
from parquet_sixty_q27_contract_maps import canonical
import certify_small
import replay
from certify_small import StarCache, links
from wheels import fingerprint

only_bh = False


def contains_bh(t):
    return any(len(f) >= 5 and t.label[f[0]] != 5 for f in t.faces)


def possible_b(t):
    # A 3 sector can be clipped by a wheel, a diagonal or a bevel.
    # Treat all such choices as independent, including both diagonals
    # of 3333 and even 355 ends whose second end has not been checked.
    # New P and R faces cannot be B. One old triangular-grid face must
    # lose all but one 3. Thus at most one of its 3s may be uncuttable.
    cuttable = set()
    for star in t.stars:
        w = tuple(t.label[d] for d in star)
        if w in ((3,)*5, (3,)*4, (3,4)*2, (4,3)*2, (3,5)*2, (5,3)*2) or sorted(w)==[3,5,5]:
            cuttable.update(star)
    return any(t.label[f[0]] in (3,6) and len(f)<6
               and sum(t.label[d]==3 and d not in cuttable for d in f) <= 1
               for f in t.faces)


def preliminary(c):
    t = CoreTopology(c)
    assert canonical(*zip(*c)) == c
    # CoreTopology has already checked the angle sum on every face.
    # With labels <=6 the only constant words are T,R,P,H. The
    # remaining 3/6 words satisfy 2*n3+n6=6, giving A,Z or B.
    assert max(t.label) <= 6 and all(3 <= len(s) <= 5 for s in t.stars)
    if only_bh and not contains_bh(t):
        return 'five-word branch omitted by option'
    if wheels.wheels(t) or fuse(c) != c or bevels.suppress(c) != c:
        return 'not reduced'
    if not possible_b(t):
        return 'no possible B'
    if not valid(t):
        return 'local fold conflict'
    return None


def interval(fans, n):
    # The reduction preserves a strict spherical fan even if the
    # reduced map lacks positive lengths. The interval stage returns
    # None only for a proved exclusion. A seed is never a certificate.
    data = f'1 {len(fans)} {n}\n' + ''.join(
        w + ' ' + ' '.join(map(str,q)) + '\n' for w,q in fans)
    row = subprocess.check_output([replay.BIN], input=data, text=True).split()
    assert row[0] == '1'
    if row[1] == '1':
        assert len(row) == 4
        return None
    assert row[1] == '0' and len(row) == 4+n
    return list(map(float, row[4:]))


def screen(c):
    status = preliminary(c)
    if status:
        return status, None
    fans, n = certify_small.fans_of(CoreTopology(c))
    # Only a verified weak link system with at least one zero fold
    # contradicts strictness. Prediction, proposal and the approximate
    # seed are optional. A failure at this stage simply costs more work.
    try:
        guess = cache.predict(fans, n)
        if guess is not None:
            cert, flat = guess
            if flat and links.verify(fans, n, cert):
                return 'flat', cert
    except Exception:
        guess = None
    start = interval(fans, n)
    if start is None:
        return 'interval exclusion', None
    if guess is None and max(start) > 0.999:
        try:
            cert, flat = cache.solve(fans, start)
            if flat and links.verify(fans, n, cert):
                return 'flat', cert
        except Exception:
            pass
    return 'screened', None


def replay_base(task):
    c, cert = task
    status = preliminary(c)
    if cert is not None:
        assert status is None
        fans, n = certify_small.fans_of(CoreTopology(c))
        assert links.verify(fans, n, cert)
        return 'flat'
    if status:
        return status
    return ('interval exclusion' if interval(*certify_small.fans_of(CoreTopology(c))) is None
            else 'screened')


def screening(inputs, out, pool, args):
    path = out/'weak.jsonl.gz'
    if not args.verify_only:
        results = []
        with gzip.open(path, 'wt') as f:
            for i, (status, cert) in enumerate(pool.imap(screen, inputs, chunksize=16)):
                results.append(status)
                if status == 'flat':
                    assert cert is not None
                    print(json.dumps([i, fingerprint(inputs[i]), cert], separators=(',',':')), file=f)
        bases = {c for c,s in zip(inputs, results, strict=True) if s == 'screened'}
        dump_maps(out/'screened.json.gz', bases)
        summary(out/'screen.json', dict(inputs=len(inputs), screening=Counter(results), retained=count(bases)))
    if args.verify_only or args.replay:
        weak = {}
        with gzip.open(path, 'rt') as f:
            for line in f:
                i, digest, cert = json.loads(line)
                assert 0 <= i < len(inputs) and i not in weak and cert is not None
                assert fingerprint(inputs[i]) == digest
                weak[i] = cert
        work = ((c,weak.get(i)) for i,c in enumerate(inputs))
        results = list(pool.imap(replay_base, work, chunksize=16))
        bases = {c for c,s in zip(inputs, results, strict=True) if s == 'screened'}
        assert bases == load_maps(out/'screened.json.gz')
        assert json.loads((out/'screen.json').read_text()) == dict(
            inputs=len(inputs), screening=Counter(results), retained=count(bases))
    return bases, Counter(results)


def confirm_no_metric(t, cert, fans, n):
    # The strict fan is unique by the same Cauchy sign comparison.
    # Check every failed model equality at the isolated real root.
    # A nonzero polynomial remainder alone would not prove inequality
    # if the defining polynomial were reducible.
    assert not certify_small.check_metric(t, cert, fans, n)
    if t.optional:
        h = links.P(cert['polynomial'])
        a,b = (links.Q(int(x), 10**70) for x in cert['interval'])
        c,*y = [links.P(v[:-1])/links.Q(v[-1]) for v in cert['values']]
        assert len(y) == n
        for s, (_, rays) in zip(t.stars, fans, strict=True):
            if s[0] in t.optional:
                for e in rays:
                    delta = (4*y[e] - 2 + c) % h
                    if delta:
                        assert links.interval_sign(delta,a,b) in (-1,1)


def verify_core(task):
    c, line, full = task
    digest, status, cert = json.loads(line)
    assert digest == fingerprint(c)
    if status in ('strict','excluded'):
        if full:
            assert replay.verify((c,line)) == status
    elif status in ('flat','no metric'):
        t = CoreTopology(c)
        fans, n = certify_small.fans_of(t)
        if status == 'flat':
            assert links.verify(fans, n, cert)
        else:
            confirm_no_metric(t, cert, fans, n)
    else:
        raise RuntimeError(f'unresolved core certificate: {status}')
    return status


def expand(bases, pool, folder, verify_only):
    """The census.generate inversion, in batches to bound transient memory.

    For each distinct bevel choice, the other inverse choices are a set of
    complete tuples. Even if two batches overlap, every kept map is entered
    once in the final set. Intermediate verdicts count tests, not types.
    """
    middle = set()
    for c in sorted(bases):
        middle.update(bevels.variants(c))
    trials = 0
    pending = set()
    kept = set()
    stats = Counter()

    def flush():
        ordered = sorted(pending)
        for c, status in zip(ordered, pool.imap(classify, ordered, chunksize=8), strict=True):
            stats[status] += 1
            if status == 'kept':
                kept.add(c)
        pending.clear()

    for n, choices in pool.imap(restore, sorted(middle), chunksize=2):
        trials += n
        pending.update(choices)
        if len(pending) >= 8192:
            flush()
    if pending:
        flush()
    report = dict(bases=count(bases), with_bevels=count(middle), raw_choices=trials,
                  tests=stats, survivors=count(kept))
    if verify_only:
        assert load_maps(folder/'survivors.json.gz') == kept
        assert json.loads((folder/'generate.json').read_text()) == report
    else:
        dump_maps(folder/'survivors.json.gz', kept)
        summary(folder/'generate.json', report)
    return kept


def main(args):
    global cache, only_bh
    cache = StarCache()
    only_bh = args.bh_only
    start = monotonic()
    if args.workers < 1:
        raise ValueError('positive worker count required')
    out = args.out
    out.mkdir(parents=True, exist_ok=True)
    inputs = sorted(load_maps(args.input))
    phase.install()
    with TemporaryDirectory() as tmp:
        replay.BIN = Path(tmp)/'links'
        subprocess.run([*shlex.split(os.environ.get('CXX','c++')), '-std=c++20', '-O3',
                        '-DZ_LINK_DEPTH=200', GROWTH/'link_boxes.cpp', '-o', replay.BIN], check=True)
        with get_context('fork').Pool(args.workers) as pool:
            bases, counts = screening(inputs, out, pool, args)
            if args.screen_only:
                return
            candidates = sorted(expand(bases, pool, out, args.verify_only))
        assert all(max(k for k,_,_ in c)<=6 for c in candidates)
        if not args.verify_only:
            certify_small.run(argparse.Namespace(input=out/'survivors.json.gz', out=out, workers=args.workers))
        report = json.loads((out/'certified.json').read_text())
        outcomes = report['outcomes']
        if set(outcomes) - {'strict', 'excluded', 'flat', 'no metric'}:
            raise RuntimeError(f'unresolved proof status: {outcomes}')
        cores = load_maps(out/'certified.json.gz')
        assert report['input'] == sum(outcomes.values()) == len(candidates)
        assert len(cores) == outcomes.get('strict', 0) and cores.issubset(candidates)
        with get_context('fork').Pool(args.workers) as pool:
            full = args.replay or args.verify_only
            with gzip.open(out/'proofs.jsonl.gz', 'rt') as f:
                tasks = ((c,line,full) for c,line in zip(candidates,f,strict=True))
                checks = list(pool.imap(verify_core, tasks, chunksize=24))
            assert Counter(checks) == outcomes
            assert {c for c,s in zip(candidates,checks,strict=True) if s == 'strict'} == cores
            parents = list(pool.imap(base, sorted(cores), chunksize=10))
        contributing = set(parents)
        assert contributing.issubset(bases)
        # Sorted tuple IDs suffice to reconstruct the full core-to-base map.
        index = {b:i for i,b in enumerate(sorted(contributing))}
        ids = [index[b] for b in parents]
        totals = dict(inputs=len(inputs), screening=counts, candidates=len(candidates),
                      outcomes=outcomes, contributing=count(contributing), cores=count(cores))
        if args.verify_only:
            assert load_maps(out/'contributing-bases.json.gz') == contributing
            assert json.loads((out/'parents.json').read_text()) == ids
            old = json.loads((out/'result.json').read_text())
            assert all(old[k] == v for k,v in totals.items())
            print('Verified', len(inputs), 'inputs and', len(candidates), 'core decisions', flush=True)
        else:
            dump_maps(out/'contributing-bases.json.gz', contributing)
            (out/'parents.json').write_text(json.dumps(ids)+'\n')
            summary(out/'result.json', dict(**totals, replay=full, seconds=round(monotonic()-start, 2)))


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('enable assertions')
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('input', type=Path)
    parser.add_argument('out', type=Path)
    parser.add_argument('--workers', type=int, default=2)
    parser.add_argument('--bh-only',action='store_true',
                        help='restrict to bases containing B or H')
    mode = parser.add_mutually_exclusive_group()
    parser.add_argument('--screen-only', action='store_true', help='stop before inverse expansion')
    mode.add_argument('--replay', action='store_true', help='recheck all final witnesses and exclusions')
    mode.add_argument('--verify-only', action='store_true', help='replay an existing output without recognition')
    main(parser.parse_args())
