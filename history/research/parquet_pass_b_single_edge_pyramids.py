"""Generate the single-contact pyramid/frustum families from 62 base maps.

Default replay tests both cap forms on every square and equiangular pentagon,
then repeats on every new map until the queue is exhausted. --build-seeds
uses inverse cap recognition within the census to reconstruct the seed file.
--audit checks all canonical maps and both opening states against the census.
"""
import argparse
from collections import Counter, defaultdict, deque
from functools import cache
import json

from parquet_pass_b_empty_decagons import face_word
from parquet_pass_b_genetics import OUT, darts, pack, read_gz
from parquet_pass_b_single_edge_tips import b_states, single_edge_census
from parquet_pass_b_small_caps import attach, parents
from parquet_pass_b_small_lengths import positive_lengths
from parquet_pass_b_small_links import dispatch
from parquet_sixty_q27_core_geometry import CoreTopology
from parquet_sixty_trivalent_sweep import fingerprint


SEEDS = OUT / "single-edge-pyramid-parents.json.gz"


def recognised_chapter():
    cores = single_edge_census()
    diminished = {code: parents(code) & cores for code in cores}
    descendants = {code for code, ps in diminished.items() if ps}
    seeds = set.union(*diminished.values()) - descendants
    return seeds, descendants


def generate(seeds):
    check_links = dispatch()

    @cache
    def accepted(code):
        t = CoreTopology(code)
        if len(t.optional) != 1:
            return frozenset()
        return frozenset(name for name, state in b_states(code)
                         if check_links(state) in ("all folds determined", "some free folds")
                         and positive_lengths(CoreTopology(state)))

    depths = {seed: 0 for seed in seeds}
    pending = deque(sorted(seeds))
    children = defaultdict(set)
    while pending:
        code = pending.popleft()
        t = CoreTopology(code)
        for j, f in enumerate(t.faces):
            k = len(f)
            if k not in (4, 5) or face_word(t, f) != (k,) * k:
                continue
            for move in ("pyramid", "frustum"):
                try:
                    child = attach(code, t, j, move, k, 0)
                    states = accepted(child)
                except ValueError as exc:
                    if str(exc) != "Expected a genuine positive-curvature vertex":
                        raise
                    continue
                if states:
                    children[move, k].add(child)
                    if child not in depths:
                        pending.append(child)
                        depths[child] = depths[code] + 1
    sizes = {move: len(group) for move, group in children.items()}
    assert sizes == {("pyramid", 4): 11, ("frustum", 4): 12,
                     ("pyramid", 5): 40, ("frustum", 5): 77}
    descendants = set.union(*children.values())
    assert len(seeds) == 62 and len(descendants) == 129 and seeds.isdisjoint(descendants)
    return {code: accepted(code) for code in depths}, depths


def audit(results, depths):
    seeds, descendants = recognised_chapter()
    assert {c for c, d in depths.items() if d == 0} == seeds
    assert {c for c, d in depths.items() if d > 0} == descendants
    fibers = json.loads((OUT / "ordinary-core-union.json").read_bytes())["fibers"]
    for c, states in results.items():
        assert states == dict(b_states(c)).keys() and len(states) == fibers[fingerprint(c)]["types"]


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--build-seeds", action="store_true")
    parser.add_argument("--audit", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    if args.build_seeds:
        pack(SEEDS, sorted(recognised_chapter()[0]))
    results, depths = generate({darts(code) for code in read_gz(SEEDS)})
    if args.audit:
        audit(results, depths)
    print("Cores by minimum attachment count:", sorted(Counter(depths.values()).items()))
    print("PP types on starting maps and descendants:",
          sum(len(st) for c, st in results.items() if depths[c] == 0),
          sum(len(st) for c, st in results.items() if depths[c] > 0))
