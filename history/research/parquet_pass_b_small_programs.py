"""Generate small pass-B cores by construction programs with freely chosen sites.

build writes the founder maps and abstract operation words. No target map,
target ID, dart, face number, or cap alignment is stored in the program book.
candidates replays it without reading the census. verify compares output.
"""
import argparse
from collections import Counter, defaultdict
from functools import cache
from itertools import combinations
import json
from pathlib import Path

from flint import ctx

from parquet_pass_b_empty_constructions import OUT, build, darts, pack, read_gz
from parquet_pass_b_empty_decagons import B, face_word, fixed_edge_folds, fixed_frames_agree
from parquet_pass_b_genetics import attach_cap, grow_ridge
from parquet_pass_b_small_founders import category, cohort
from parquet_sixty_q27_core_geometry import CoreTopology
from parquet_sixty_trivalent_sweep import fingerprint

PROGRAMS = OUT / 'empty-small-free-programs.json.gz'


@cache
def topology(code):
    t = CoreTopology(code)
    t.by_vertex = {s[0]: s for s in t.stars}
    t.neighbors = {v: {t.vid[t.twin[d]]: d for d in s} for v, s in t.by_vertex.items()}
    return t


def grow(code, recipe):
    return (attach_cap if recipe['move'] == 'cap' else grow_ridge)(code, recipe)


def instruction(t, r):
    op = r['move']
    if op == 'clip':
        degrees = {len(t.by_vertex[v]) for v in r['tips']}
        assert len(degrees) == 1
        return (op, degrees.pop(), len(r['tips']), len(r['contacts']))
    if op == 'cap':
        return (op, r['cap'], r['k'])
    if op == 'band':
        return (op, len(r['darts']))
    return (op,)


def compile_programs():
    original = build(cohort())
    founders = {k: darts(v) for k, v in original['founders'].items()}
    words = defaultdict(set)

    @cache
    def ancestor(k):
        if k in founders:
            return k, (), founders[k]
        rule = original['steps'][k]
        base, path, parent = ancestor(rule['parent'])
        op = instruction(topology(parent), rule)
        return base, path + (op,), grow(parent, rule)

    for k in original['targets']:
        base, path, code = ancestor(k)
        assert fingerprint(code) == k
        words[base].add(path)
    output = {k: dict(map=code, family=category(topology(code)), programs=sorted(words[k]))
              for k, code in founders.items()}
    topology.cache_clear()
    return output


def cycles(t, size):
    """Enumerate every simple unoriented edge cycle of the prescribed length."""
    def extend(path):
        last = path[-1]
        if len(path) == size:
            if path[0] in t.neighbors[last] and path[1] < path[-1]:
                yield tuple(t.neighbors[v][w] for v, w in zip(path, path[1:]+path[:1]))
        else:
            for v in t.neighbors[last]:
                if v > path[0] and v not in path:
                    yield from extend(path+[v])

    for v in t.by_vertex:
        yield from extend([v])


def placements(t, command):
    op = command[0]
    if op == 'clip':
        _, degree, number, contacts = command
        tips = [v for v, s in t.by_vertex.items() if len(s) == degree and all(t.label[d] == 3 for d in s)]
        ends = []
        for v, star in t.by_vertex.items():
            if len(star) == 3 and sum(t.label[d] == 6 for d in star) == 2:
                ray, = (d for d in star if t.label[d] == t.label[t.follow[t.twin[d]]] == 6)
                ends.append((v, t.vid[t.twin[ray]]))
        for selected in combinations(tips, number):
            chosen = set(selected)
            edges = [(p, q) for p in selected for q in t.neighbors[p] if p < q and q in chosen]
            edges.extend(tuple(sorted((p, q))) for p, q in ends if q in chosen)
            for meeting in combinations(edges, contacts):
                yield dict(move=op, tips=selected, contacts=meeting)
    elif op == 'cap':
        _, kind, k = command
        size = k if kind == 'pyramid' else 2*k
        for i, f in enumerate(t.faces):
            if len(f) == size and all(t.label[d] == size for d in f):
                for phase in range(1 if kind == 'pyramid' else 2):
                    yield dict(move=op, cap=kind, k=k, face=i, offset=phase, direction=1)
    elif op == 'split':
        for star in t.stars:
            if len(star) == 4:
                for i in (0, 1):
                    p, q = star[i], star[i+2]
                    if t.label[p] == t.label[q] == 3:
                        yield dict(move=op, darts=(p, q))
    elif op == 'diagonal':
        for f in t.faces:
            obtuse = [i for i, d in enumerate(f) if t.label[d] == 6]
            for i, j in combinations(obtuse, 2):
                if 1 < j-i < len(f)-1:
                    yield dict(move=op, darts=(f[i], f[j]))
    elif op == 'bevel':
        for d, e in enumerate(t.twin):
            if d < e and len(t.by_vertex[t.vid[d]]) == len(t.by_vertex[t.vid[e]]) == 3:
                ends = (t.follow[t.twin[t.follow[p]]] for p in (d, e))
                if all(t.label[x] == 3 for x in ends):
                    yield dict(move=op, darts=(d,))
    elif op == 'band':
        for cycle in cycles(t, command[1]):
            yield dict(move=op, darts=cycle)
    else:
        raise ValueError(command)


def regular_map(t):
    # Use angles in units of pi/30 for all intermediate labels.
    assert set(t.label) <= {3, 4, 5, 6, 10}
    for f in t.faces:
        if len(f) < 3 or sum(60//t.label[d] for d in f) != 60:
            return False
        if len({t.vid[d] for d in f}) != len(f) or len({t.fid[t.twin[d]] for d in f}) != len(f):
            return False
    for star in t.stars:
        if not 3 <= len(star) <= 5 or sum(30-60//t.label[d] for d in star) >= 60:
            return False
        if len(t.neighbors[star[0]]) != len(star):
            return False
    return True


@cache
def advance(code, command):
    choices = set()
    for rule in placements(topology(code), command):
        try:
            child = grow(code, rule)
            if regular_map(topology(child)):
                choices.add(child)
        except (ValueError, KeyError, AssertionError):
            # A set of simultaneous contacts or a cycle can collapse a face,
            # identify neighbors, or produce an invalid pairing of darts.
            continue
    return choices


@cache
def terminal_candidate(code):
    t = topology(code)
    if t.optional or max(map(len, t.faces)) > 6 or all(face_word(t, f) != B for f in t.faces):
        return False
    rays = {d for s in t.stars if sorted(t.label[p] for p in s) == [5, 6, 6] for d in s
            if t.label[d] == t.label[t.follow[t.twin[d]]] == 6}
    return (not any(t.twin[d] in rays for d in rays)
            and fixed_edge_folds(code) and fixed_frames_agree(t))


def generate(entry):
    tree = {}
    for path in entry['programs']:
        node = tree
        for command in path:
            node = node.setdefault(tuple(command), {})
        node[None] = True
    output = set()

    def visit(node, states):
        if node.get(None):
            output.update(c for c in states if terminal_candidate(c))
        if states:
            for command, children in node.items():
                if command is not None:
                    visit(children, set().union(*(advance(c, command) for c in states)))

    with ctx.workprec(128):
        visit(tree, {darts(entry['map'])})
    for f in (advance, topology, terminal_candidate):
        f.cache_clear()
    return output


def collect(book):
    maps = {}
    for entry in book.values():
        for c in generate(entry):
            key = fingerprint(c)
            assert maps.setdefault(key, c) == c
    return maps


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('action', choices=('build', 'list', 'candidates', 'generate', 'verify'))
    parser.add_argument('--founder', help='select a founder by its ID prefix')
    parser.add_argument('--program', type=int, help='select a one-based program number for one founder')
    parser.add_argument('--output', type=Path, help='write canonical output maps as gzip JSON')
    args = parser.parse_args()
    if not __debug__:
        raise RuntimeError('Enable certificate assertions')
    if args.action == 'build':
        pack(PROGRAMS, compile_programs())
    book = read_gz(PROGRAMS)
    if args.founder:
        book = {k: row for k, row in book.items() if k.startswith(args.founder)}
        if len(book) != 1:
            parser.error('The founder prefix must match one map')
    if args.program is not None:
        if not args.founder or args.action == 'list':
            parser.error('Select one founder and a generation action to run a program')
        entry = next(iter(book.values()))
        if not 1 <= args.program <= len(entry['programs']):
            parser.error('Program number outside the range for this founder')
        entry['programs'] = [entry['programs'][args.program-1]]
    counts = Counter()
    for row in book.values():
        counts[row['family']] += len(row['programs'])
    print(f'{len(book)} starting maps, {sum(counts.values())} programs', dict(counts))
    if args.action == 'list':
        for k, row in book.items():
            print(k, row['family'], len(row['programs']))
            if args.founder:
                for index, program in enumerate(row['programs'], 1):
                    print(index, json.dumps(program))
    if args.action in ('candidates', 'generate', 'verify'):
        maps = collect(book)
        print(f'{len(maps)} candidates after elementary angular tests')
        if args.action in ('generate', 'verify'):
            from parquet_pass_b_small_verdict import survivors
            maps = survivors(maps)
        if args.action == 'verify':
            stored = read_gz(OUT / 'residual-core-codes.json.gz')
            assert all(c == darts(stored[k]) for k, c in maps.items())
            if not args.founder:
                assert maps.keys() == cohort()
            print(f'Verified {len(maps)} complete canonical maps')
        if args.output:
            pack(args.output, maps)


if __name__ == '__main__':
    main()
