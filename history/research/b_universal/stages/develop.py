"""III. Certify and count all openings or write actual unrooted maps from one core."""
import argparse
import json
from collections import Counter
from itertools import combinations, islice
from multiprocessing import get_context
from pathlib import Path

from common import CoreTopology, OUT, branch, dump_maps, fingerprint, label, load_maps, phase, summary
from count import full
from links import solve
from ten.orbits import certify, possible
from census import bevels, marks, unsaturate
from wheels import contract
from from_z import base
from openings import (allowed, big_circulation, dart_actions, inputs, matrix,
                      opening_count, vertex_actions)
from length_test import feasible
import certify_small
from flint import ctx


def geometry(c, certificate):
    """Return the topology, full closure columns and all splittable sites."""
    t = CoreTopology(c)
    k = label(c)
    if k <= 6:
        eligible = allowed(t, certificate)  # rechecks the strict link witness
    elif k == 10:
        folds, pending = solve(t)
        assert not pending and len(folds) == len(c)
        return t, full(t), frozenset(t.optional)
    elif k == 8:
        # The uncut shell was constructed in I. Only independent bevels are used.
        assert 5 not in t.label and not t.optional and marks(t)
        return t, None, frozenset()
    else:
        # I checked the model splits and the wheel on the cap. With a strict
        # fan the last face closes by cancellation of the other face vectors.
        assert k in (12,20) and [len(f) for f in t.faces if len(f) > 6] == [k]
        eligible = frozenset(t.optional)
    return t, matrix(t), eligible


def count_one(task):
    c, cert = task
    with ctx.workprec(192):
        t, equations, eligible = geometry(c, cert)
        if equations is None:
            return dict(types=1, eligible=0)
        routine = big_circulation if len(t.optional)==30 else opening_count
        return routine(t, *equations, eligible)


def bevel_count(c):
    with ctx.workprec(192):
        return certify(c)


def witnesses(folder, ordinary, workers):
    """Obtain link certificates afresh from the supplied core codes."""
    small = {c for c in ordinary if label(c) <= 6}
    if not small:
        return {}
    folder.mkdir(parents=True, exist_ok=True)
    path = folder/'small.json.gz'
    dump_maps(path, small)
    certify_small.run(argparse.Namespace(input=path, out=folder, workers=workers))
    result = dict(inputs(folder))
    assert set(result) == small, 'A core failed the strict realization test'
    return result


def run(folder, workers):
    ordinary = sorted(load_maps(folder/'cores.json.gz'))
    paired = sorted(load_maps(folder/'paired.json.gz'))
    phase.install()
    certs = witnesses(folder/'links', ordinary, workers)
    with get_context('fork').Pool(workers) as pool:
        answers = pool.map(count_one, [(c,certs.get(c)) for c in ordinary], chunksize=6)
        families = pool.map(bevel_count, paired, chunksize=2)
    totals = Counter()
    with (folder/'counts.tsv').open('w') as f:
        print('kind','index','types','sha256',sep='\t',file=f)
        for kind, codes, results in [('ordinary',ordinary,answers),('paired',paired,families)]:
            for i,(c,r) in enumerate(zip(codes,results,strict=True)):
                assert r['types'] > 0
                if 'fixed' in r:
                    assert len(r['fixed']) == r['group']
                    assert sum(q if kind=='ordinary' else q[2] for q in r['fixed']) == r['types']*r['group']
                totals[branch(c)] += r['types']
                print(kind,i,r['types'],fingerprint(c),sep='\t',file=f)
    (folder/'orbits.json').write_text(json.dumps(dict(ordinary=answers, paired=families))+'\n')
    summary(folder/'total.json', dict(ordinary=sum(r['types'] for r in answers),
        decorated=sum(r['types'] for r in families), types=sum(totals.values()), by_label=totals))


def representatives(sites, group, accept):
    """A streaming, deliberately simple alternative to the orbit count."""
    sites = sorted(sites)
    for k in range(len(sites)+1):
        for chosen in combinations(sites,k):
            if all(chosen <= tuple(sorted(g[v] for v in chosen)) for g in group):
                if accept(set(chosen)):
                    yield chosen


def explicit(c, cert):
    """Reconstruct each orbit representative and check its contraction."""
    t, equations, eligible = geometry(c, cert)
    if not eligible:
        assert any(not positive for positive, _ in marks(t))
        yield c
        return
    pairs = {s[0]:tuple(d for d in s if t.label[d]==3) for s in t.stars if s[0] in eligible}
    cols, slots = equations
    old = set(range(len(cols)-len(slots)))
    events = [(set(a),set(b)) for a,b in marks(t)]
    def accept(s):
        if not any(a <= s and not s & b for a,b in events):
            return False
        yes = {slots[v] for v in s}
        return feasible(cols,old|yes,set(slots.values())-yes)
    for chosen in representatives(eligible, list(vertex_actions(t)), accept):
        q = unsaturate(c,[pairs[v] for v in chosen])
        assert contract(q) == (c,len(chosen))
        yield q


def decorated(b):
    t = CoreTopology(b)
    edges = bevels.sites(b)
    ends = {t.vid[h]:d for d in edges for h in (d,t.twin[d])}
    a,q = possible(t,ends)
    def accept(s):
        return any(sum(d in s for d in ids)==goal for ids,goal in a+q)
    group = [{d:ends[t.vid[g[d]]] for d in edges} for g in dart_actions(t)]
    for chosen in representatives(edges,group,accept):
        c = bevels.restore(b,chosen)
        assert contract(c) == (c,0) and base(c) == b
        yield c


def examples(folder, paired, i, limit, workers):
    phase.install()
    name = 'paired' if paired else 'cores'
    codes = sorted(load_maps(folder/(name+'.json.gz')))
    if not 0 <= i < len(codes):
        raise ValueError('Index outside the specified collection')
    c = codes[i]
    work = folder/f'{name}-{i}'
    work.mkdir(exist_ok=True)
    with ctx.workprec(192):
        if paired:
            total = bevel_count(c)['types']
            maps = decorated(c)
        else:
            cert = witnesses(work,[c],workers).get(c)
            total = count_one((c,cert))['types']
            maps = explicit(c,cert)
        result = list(islice(maps,limit))
        assert len(set(result)) == len(result) == min(total,limit)
        assert all(any(not yes for yes, _ in marks(CoreTopology(q))) for q in result)
        dump_maps(work/'types.json.gz', result)
    print('Total',total,'exported',len(result),'to',work/'types.json.gz')


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--dir', type=Path, default=OUT)
    p.add_argument('--workers', type=int, default=6)
    g = p.add_mutually_exclusive_group()
    g.add_argument('--core', type=int, help='export examples from one ordinary core')
    g.add_argument('--paired', type=int, help='export examples from one paired base')
    p.add_argument('--limit', type=int, default=1)
    args = p.parse_args()
    if args.workers < 1 or args.limit < 1:
        p.error('Positive worker and example counts required')
    i = args.paired if args.paired is not None else args.core
    if i is None:
        run(args.dir,args.workers)
    else:
        examples(args.dir,args.paired is not None,i,args.limit,args.workers)
