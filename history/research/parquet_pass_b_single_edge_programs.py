"""Generate the ordinary, single-edge pentagon-contact family of pass B.

The program book stores founder maps and sequences of operations with free
sites. No operation specifies its input vertex, face, edge, cycle or cap
alignment. Regeneration reads only that book; verify additionally compares
all surviving canonical core maps and their fibre sizes to the archive.
"""
import argparse
from collections import Counter, defaultdict
from functools import cache
import json
from multiprocessing import Pool
from pathlib import Path

from flint import ctx

from parquet_pass_b_empty_constructions import OUT, build, darts, pack, read_gz
from parquet_pass_b_empty_decagons import B, face_word, fixed_edge_folds, fixed_frames_agree
from parquet_pass_b_small_lengths import positive_lengths
from parquet_pass_b_small_links import dispatch
from parquet_pass_b_small_programs import advance, grow, instruction, topology
from parquet_sixty_trivalent_sweep import fingerprint


PROGRAMS = OUT / 'single-edge-free-programs.json.gz'


def one_edge_targets():
    classes = json.loads((OUT / 'contact-atlas.json').read_bytes())['classes']
    group, = (group for group in classes if group['sites'] == 1)
    return set(group['cores'])


def minimum_founders(rows):
    """Primal and dual binary programs suggest witnesses, checked as finite sets."""
    import numpy as np
    from scipy.optimize import Bounds, LinearConstraint, milp

    forced = {min(row) for row in rows.values() if len(row) == 1}
    remaining = {frozenset(row) for row in rows.values() if row.isdisjoint(forced)}
    minimal = sorted((s for s in remaining if not any(t < s for t in remaining)),
                     key=lambda s: (len(s), sorted(s)))
    choices = sorted(frozenset.union(*minimal))
    incidence = np.array([[int(k in row) for k in choices] for row in minimal])

    def select(matrix, lower, upper, weight):
        n = matrix.shape[1]
        result = milp(c=np.full(n, weight), integrality=np.ones(n),
                      bounds=Bounds(np.zeros(n), np.ones(n)),
                      constraints=LinearConstraint(matrix, lower, upper))
        if not result.success:
            raise ValueError(result.message)
        return [i for i, x in enumerate(result.x) if x > 0.5]

    extra = {choices[i] for i in select(incidence, 1, np.inf, 1)}
    disjoint = [minimal[i] for i in select(incidence.T, -np.inf, 1, -1)]
    selected = extra | forced
    assert all(row & selected for row in rows.values())
    assert all(s.isdisjoint(t) for i, s in enumerate(disjoint) for t in disjoint[:i])
    assert len(disjoint) == len(extra) and all(s.isdisjoint(forced) for s in disjoint)
    return selected, dict(forced=len(forced), additional=len(extra),
                          disjoint_witnesses=len(disjoint))


def compile_programs():
    original = build(one_edge_targets(), cover_solver=minimum_founders)

    @cache
    def path(k):
        if k in original['founders']:
            return k, (), darts(original['founders'][k])
        rule = original['steps'][k]
        root, prefix, c = path(rule['parent'])
        return root, prefix + (instruction(topology(c), rule),), grow(c, rule)

    words = defaultdict(set)
    for k in original['targets']:
        root, word, c = path(k)
        assert fingerprint(c) == k
        words[root].add(word)
    families = {p: dict(map=original['founders'][p], programs=sorted(words[p]))
                for p in sorted(words)}
    topology.cache_clear()
    return dict(families=families, founder_cover=original['cover_certificate'])


def section_states(c):
    """One contact, no remaining contractible edge, and a physical B in the state."""
    t = topology(c)
    if len(t.optional) != 1:
        return ()
    rays = {d for s in t.stars if sorted(t.label[p] for p in s) == [5, 6, 6]
            for d in s if t.label[d] == t.label[t.follow[t.twin[d]]] == 6}
    if any(t.twin[d] in rays for d in rays):
        return ()
    v, = t.optional
    ends = [d for d in t.by_vertex[v] if t.label[d] == 3]
    assert len(ends) == 2
    opened = grow(c, dict(move='split', darts=ends))
    result = []
    for state in (c, opened):
        s = topology(state)
        if (any(face_word(s, f) == B for f in s.faces)
                and fixed_edge_folds(state) and fixed_frames_agree(s)):
            result.append(state)
    return tuple(result)


def free_candidates(entry):
    tree = {}
    for word in entry['programs']:
        node = tree
        for op in word:
            node = node.setdefault(tuple(op), {})
        node[None] = True

    output = {}
    @cache
    def terminal(c):
        return section_states(c)

    def visit(node, states):
        if None in node:
            for c in states:
                permitted = terminal(c)
                if permitted:
                    output[c] = permitted
        for op, child in node.items():
            if op is not None and states:
                visit(child, {new for c in states for new in advance(c, op)})

    with ctx.workprec(128):
        visit(tree, {darts(entry['map'])})
    for fn in (terminal, advance, topology):
        fn.cache_clear()
    return output


@cache
def angular_test():
    return dispatch()


def check_metric(row):
    c, states = row
    outcomes = []
    for state in states:
        verdict = angular_test()(state)
        positive = (verdict in ('all folds determined', 'some free folds')
                    and positive_lengths(topology(state)))
        outcomes.append((state == c, verdict, positive))
    topology.cache_clear()
    return c, outcomes


def generate(book, workers):
    candidates = {}
    final = {}
    angles = Counter()
    state_kinds = Counter()
    angular_cores = angular_states = 0
    with Pool(workers) as pool:
        for group in pool.imap_unordered(free_candidates, book['families'].values()):
            for c, states in group.items():
                assert candidates.setdefault(c, states) == states
        for c, outcomes in pool.imap_unordered(check_metric, candidates.items(), chunksize=4):
            angles.update(verdict for _, verdict, _ in outcomes)
            completed_links = sum(verdict in ('all folds determined', 'some free folds')
                                  for _, verdict, _ in outcomes)
            angular_cores += bool(completed_links)
            angular_states += completed_links
            realized = ['closed' if closed else 'open' for closed, _, keep in outcomes if keep]
            if realized:
                k = fingerprint(c)
                assert k not in final
                final[k] = (c, realized)
                state_kinds[tuple(sorted(realized))] += 1

    return final, dict(provisional_cores=len(candidates),
                       provisional_states=sum(map(len, candidates.values())),
                       angular_cores=angular_cores, angular_states=angular_states,
                       angular_verdicts=dict(angles), cores=len(final),
                       states=sum(len(states) for c, states in final.values()),
                       by_state={'+'.join(key): n for key, n in sorted(state_kinds.items())})


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('action', choices=('build', 'generate', 'verify'))
    parser.add_argument('--book', type=Path, default=PROGRAMS)
    parser.add_argument('--workers', type=int, default=2)
    parser.add_argument('--founder', help='generate from a single founder, identified by a unique prefix')
    parser.add_argument('--program', type=int, help='generate from a one-based word of the selected founder')
    parser.add_argument('--output', type=Path, help='write surviving canonical maps and opening states')
    args = parser.parse_args()
    if not __debug__:
        raise RuntimeError('Enable verification assertions')
    if args.workers < 1:
        parser.error('--workers must be positive')
    if (args.founder or args.program is not None) and args.action != 'generate':
        parser.error('--founder and --program apply to generate')
    if args.program is not None and not args.founder:
        parser.error('--program requires a founder')
    if args.action == 'build':
        book = compile_programs()
        pack(args.book, book)
        words = [tuple(tuple(op) for op in word) for family in book['families'].values()
                 for word in family['programs']]
        print(json.dumps(dict(founders=len(book['families']), programs=len(words),
                              distinct_words=len(set(words)), founder_cover=book['founder_cover'])))
        return

    book = read_gz(args.book)
    if args.founder:
        families = {k: v for k, v in book['families'].items() if k.startswith(args.founder)}
        if len(families) != 1:
            parser.error('The founder prefix must match one map')
        book['families'] = families
        if args.program is not None:
            entry = next(iter(families.values()))
            if not 1 <= args.program <= len(entry['programs']):
                parser.error('Program number outside the range for this founder')
            entry['programs'] = [entry['programs'][args.program-1]]
    final, counts = generate(book, args.workers)
    if args.action == 'verify':
        assert final.keys() == one_edge_targets()
        archived = read_gz(OUT / 'residual-core-codes.json.gz')
        fibres = json.loads((OUT / 'ordinary-core-union.json').read_bytes())['fibers']
        assert all(c == darts(archived[k]) and len(states) == fibres[k]['types']
                   for k, (c, states) in final.items())
        counts['verified_maps_and_fibre_sizes'] = len(final)
    if args.output:
        pack(args.output, dict(sorted(final.items())))
    print(json.dumps(counts, indent=2, sort_keys=True))


if __name__ == '__main__':
    main()
