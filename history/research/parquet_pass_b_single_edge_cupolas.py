"""Generate the flat decagon, cut cupola and whole cupola single-contact families.

Only the pentagon-restored starting maps are used in generation. --audit
additionally verifies full canonical maps and PP fiber sizes against the census.
"""
import argparse
from collections import Counter
import json

from flint import ctx

from parquet_pass_b_cap_parents import grow, matches
from parquet_pass_b_empty_decagons import R, Z, alternating, attach, fixed_frames_agree, ring, tip_choices
from parquet_pass_b_genetics import OUT, darts, read_gz
from parquet_pass_b_pentagon_contacts import fixed_edge_folds
from parquet_pass_b_single_edge_tips import PARENTS, b_states, single_edge_census
from parquet_pass_b_small_lengths import positive_lengths
from parquet_sixty_q27_core_geometry import CoreTopology
from parquet_sixty_trivalent_sweep import fingerprint


def bare_decagon(t):
    return [f for f in t.faces if len(f) == 10 and not alternating(ring(t, f), R, Z)]


def admitted_states(code, check_folds):
    good = set()
    for name, state in b_states(code):
        t = CoreTopology(state)
        if check_folds and not (fixed_edge_folds(state) and fixed_frames_agree(t)):
            continue
        if positive_lengths(t):
            good.add(name)
    return frozenset(good)


def flat_bases():
    proposals = {}
    for raw in read_gz(PARENTS):
        if not any(row[0] == 10 for row in raw):
            continue
        parent = darts(raw)
        for code in tip_choices(parent, max_adjacent=1):
            t = CoreTopology(code)
            if len(t.optional) == 1 and bare_decagon(t):
                proposals.setdefault(code, set()).add(parent)
    bases = {}
    owners = set()
    for code, parents in proposals.items():
        states = admitted_states(code, check_folds=True)
        if states:
            parent, = parents
            owners.add(parent)
            bases[code] = states
    assert (len(proposals), len(owners), len(bases)) == (95, 23, 40)
    return bases


def generate():
    flats = flat_bases()
    cut, whole = {}, {}
    states_by_phase = Counter()
    phase_counts = Counter()
    for code, flat_states in flats.items():
        t = CoreTopology(code)
        f, = bare_decagon(t)
        accepted = 0
        for phase in (0, 1):
            truncated = attach(t, f, phase)
            assert truncated not in cut
            assert admitted_states(truncated, check_folds=False) == flat_states
            cut[truncated] = flat_states
            cupola = grow(code, dict(face=t.fid[f[0]], cap="cupola", k=5,
                                     offset=phase, direction=1))
            states = admitted_states(cupola, check_folds=False)
            states_by_phase[tuple(sorted(states))] += 1
            if states:
                assert cupola not in whole
                whole[cupola] = states
                accepted += 1
        phase_counts[accepted] += 1
    assert set(flats).isdisjoint(cut) and set(flats).isdisjoint(whole) and set(cut).isdisjoint(whole)
    assert (len(flats), len(cut), len(whole)) == (40, 80, 59)
    assert phase_counts == {0: 2, 1: 17, 2: 21}
    assert states_by_phase == {(): 21, ("opened",): 8, ("contracted",): 1, ("contracted", "opened"): 50}
    return {"bare": flats, "cut": cut, "whole": whole}


def audit(families):
    expected = set()
    for code in single_edge_census():
        t = CoreTopology(code)
        if any(len(f) == 10 for f in t.faces) or any(matches(t, "cupola", 5)):
            expected.add(code)
    found = {code: states for group in families.values() for code, states in group.items()}
    assert expected == found.keys()
    fibers = json.loads((OUT / "ordinary-core-union.json").read_bytes())["fibers"]
    assert all(len(states) == fibers[fingerprint(code)]["types"] for code, states in found.items())


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--audit", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    with ctx.workprec(128):
        families = generate()
    if args.audit:
        audit(families)
    print({name: {"cores": len(group), "PP_types": sum(map(len, group.values()))}
           for name, group in families.items()})
