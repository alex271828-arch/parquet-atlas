"""Generate the ordinary pass-B cores with one pentagon contact from parent maps.

Default replay reads only the 291 pentagon-restored maps. --build-parents
extracts them from the census. --audit independently compares the generated
canonical core maps, B-bearing state maps and fiber sizes with the census.
"""
import argparse
from collections import Counter
from functools import cache
import json
from multiprocessing import Pool

from parquet_pass_b_empty_decagons import B, face_word, fixed_frames_agree, tip_choices
from parquet_pass_b_genetics import darts, pack, read_gz
from parquet_pass_b_pentagon_contacts import fixed_edge_folds
from parquet_pass_b_small_lengths import positive_lengths
from parquet_pass_b_small_links import dispatch
from parquet_pass_b_vertex_parents import OUT, candidates, simple_pass
from parquet_rim10_search_topology import map_code
from parquet_sixty_q27_core_geometry import CoreTopology
from parquet_sixty_q27_two_core_audit import expand
from parquet_sixty_trivalent_sweep import fingerprint


PARENTS = OUT / 'single-edge-pentagon-parents.json.gz'


def single_edge_census():
    atlas = json.loads((OUT / 'contact-atlas.json').read_bytes())
    single, = (r['cores'] for r in atlas['classes'] if r['sites'] == 1)
    codes = read_gz(OUT / 'residual-core-codes.json.gz')
    return {darts(codes[k]) for k in single}


def b_states(core):
    t = CoreTopology(core)
    for name, state in (('contracted', core), ('opened', map_code(expand(t, set(t.optional)), None))):
        u = CoreTopology(state)
        if any(face_word(u, face) == B for face in u.faces):
            yield name, state


@cache
def link_test():
    return dispatch()


def test_geometry(core):
    links = link_test()
    stages = {}
    for name, state in b_states(core):
        t = CoreTopology(state)
        depth = 1
        if fixed_edge_folds(state) and fixed_frames_agree(t):
            depth = 2
            if links(state) in ('all folds determined', 'some free folds'):
                depth = 3
                if positive_lengths(t):
                    depth = 4
        stages[name] = depth
    return core, stages


def generate(parents, workers):
    owners = {}
    attempts = 0
    for p in parents:
        for c in tip_choices(p, max_adjacent=1):
            attempts += 1
            if len(CoreTopology(c).optional) == 1:
                # Parent families may only overlap before restricting to genuine cores.
                owners.setdefault(c, set()).add(p)
    with Pool(workers) as pool:
        results = dict(pool.imap_unordered(test_geometry, owners, chunksize=6))
    for i, stage in enumerate(('B present', 'trivalent dihedrals and frame cycles',
                               'spherical links', 'positive common edge lengths'), 1):
        counts = [sum(d >= i for d in states.values()) for states in results.values()]
        print(f'{stage}: {sum(v > 0 for v in counts)} cores, {sum(counts)} states')
    passed = {c: {n for n, d in st.items() if d == 4} for c, st in results.items() if 4 in st.values()}
    print('Parent maps, indexed tip choices, distinct one-contact maps:',
          len(parents), attempts, len(owners))
    print('State distribution:', Counter(tuple(sorted(st)) for st in passed.values()))
    for c in passed:
        p, _ = simple_pass(c, (5,))
        assert owners[c] == {p}
    return passed


def audit(passed):
    expected = single_edge_census()
    assert expected == passed.keys()
    weights = json.loads((OUT / 'ordinary-core-union.json').read_bytes())['fibers']
    pp_maps = set()
    eligibility = Counter()
    for c in expected:
        states = dict(b_states(c))
        assert states.keys() == passed[c] and len(states) == weights[fingerprint(c)]['types']
        assert not (set(states.values()) & pp_maps)
        pp_maps.update(states.values())
        t = CoreTopology(c)
        site, = t.optional
        ends = {p for _, p in t.optional[site]}
        eligibility[len(ends.intersection(candidates(t, {5})))] += 1
    print('Reversible contact endpoints:', sorted(eligibility.items()))
    print('Full canonical core maps and state counts agree with census:', len(expected), len(pp_maps))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--build-parents', action='store_true')
    parser.add_argument('--audit', action='store_true')
    parser.add_argument('--workers', type=int, default=4)
    args = parser.parse_args()
    if args.build_parents:
        pack(PARENTS, sorted({simple_pass(c, (5,))[0] for c in single_edge_census()}))
    results = generate([darts(p) for p in read_gz(PARENTS)], args.workers)
    if args.audit:
        audit(results)
