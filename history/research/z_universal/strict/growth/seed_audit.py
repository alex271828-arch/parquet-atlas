"""Independent post-hoc coverage audit on the recorded elementary contractions.

The archive appears here only. The seed scripts do not import this file.
"""
import argparse
from collections import Counter, defaultdict
from pathlib import Path
import json

from seed_boundary import BASE, OUT, inventory, check, key, write
from opening_scope import category


def read(path):
    return list(map(json.loads, path.read_text().splitlines()))


def run(out, replay=False):
    maps = {r['code']:r['faces'] for r in read(BASE/'reductions/elementary-maps.jsonl')}
    info = {k:inventory(f) for k,f in maps.items()}
    par = defaultdict(dict)
    ranks = ['edge only', 'single face', 'several strips', 'other vertex']
    for r in read(BASE/'reductions/elementary-steps.jsonl'):
        k, j = r['child'], r['parent']
        check(info[k][2] >= info[j][2] and info[k][4] > info[j][4])
        par[k][j] = min(par[k].get(j, 4), ranks.index(category(maps[k], r)))

    # Check that all earlier terminal choices are indeed reachable by
    # elementary steps, and track the least permissive opening rule.
    roots = read(BASE/'reductions/roots.jsonl')
    numbers = {key(r['faces']):r['root'] for r in roots}
    check(set(numbers) == {k for k in maps if not par[k]})
    order = sorted(maps, key=lambda k:info[k][4])
    anc, level, via_boundary = {}, {}, {}
    for k in order:
        anc[k] = {k}.union(*(anc[j] for j in par[k]))
        level[k] = min((max(v,level[j]) for j,v in par[k].items()), default=-1)
        via_boundary[k] = -1 if info[k][0] != 'residual' else min(
            (max(v,via_boundary[j]) for j,v in par[k].items()), default=-1)
    saved = read(BASE/'reductions/assignments.jsonl')
    targets = {k for k,z in info.items() if z[0] in ('residual','d10','d11','d12')}
    check(Counter(tuple(sorted(numbers[j] for j in anc[k] if j in numbers)) for k in targets)
          == Counter(tuple(sorted(c['root'] for c in r['alternatives'])) for r in saved))
    terminals = set(numbers)
    pool = {key(r['faces']): r for r in read(out/'screened.jsonl')}
    boundary = {key(r['faces']): r for r in read(out/'boundary.jsonl')}
    residual = {k for k in targets if info[k][0]=='residual'}
    outside = set(maps)-residual
    check(outside <= boundary.keys())
    check(all(boundary[k]['terminal'] == (k in terminals) for k in outside))

    tested = 0
    for k in residual:
        for j in anc[k] & outside:
            check(j in pool and info[k][1] in pool[j]['target_d'])
            tested += 1

    def groups(X):
        return dict(sorted(Counter(info[x][0] for x in X).items()))

    def coverage(X):
        t = X & terminals
        def summarize(table):
            return {name:sum(table[k] <= i for k in X) for i,name in enumerate(ranks)}
        return dict(targets=len(X), terminals=len(t),
                    requiring_decrease=sum(all(info[p][1]>info[k][1] for p in par[k]) for k in X-t),
                    requiring_increase=sum(all(info[p][1]<info[k][1] for p in par[k]) for k in X-t),
                    requiring_more_pentagons=sum(all(info[p][2]<info[k][2] for p in par[k]) for k in X-t),
                    single_face_one_step=sum(any(v<=1 for v in par[k].values()) for k in X-t),
                    from_terminals=summarize(level),
                    from_all_boundary_maps=summarize(via_boundary))
    predecessors = set.union(*(anc[k] for k in residual)) & outside
    direct = set.union(*(set(par[k]) for k in residual)) & outside
    immediate = set.union(*(set(par[k]) for k in residual if par[k] and not par[k].keys() & residual))
    report = dict(scope='Recorded maps only, no proof of exhaustion.', all_d3_to_12=coverage(targets),
                  residual_d3_to_9=coverage(residual),
                  tested_boundary_ancestor_pairs=tested, excluded_pairs=0,
                  boundary_ancestors=groups(predecessors),
                  boundary_parents=groups(direct), only_boundary_available=groups(immediate),
                  boundary_terminal_ancestors=groups(predecessors & terminals),
                  terminal_ancestors=len(set.union(*(anc[k] for k in residual)) & terminals))
    txt = json.dumps(report,indent=2)+'\n'
    write(out/'scope.json',txt,replay)
    print(txt)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, default=OUT)
    parser.add_argument('--verify', action='store_true')
    args = parser.parse_args()
    run(args.output, args.verify)
