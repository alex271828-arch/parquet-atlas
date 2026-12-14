"""Geometric tests for terminal maps of the 49-founder small-core programs."""
from collections import Counter

from parquet_pass_b_empty_box_corners import assignments, initial_domains, obligations, find_supports, verify
from parquet_pass_b_small_lengths import positive_lengths
from parquet_pass_b_small_links import dispatch
from parquet_sixty_q27_core_geometry import CoreTopology


def old_box(t):
    domains = initial_domains(t)
    if domains is None:
        return False
    normals = next(assignments(domains, obligations(t)), None)
    if normals is None:
        return False
    # In this cohort the first possible assignment always admits an integer
    # support witness. Rebuild the polyhedron before retiring it.
    heights = find_supports(t, normals)
    verify(t, normals, heights)
    return True


def survivors(candidates):
    link_test = dispatch()
    counts = Counter()
    accepted = {}
    for key, code in sorted(candidates.items()):
        verdict = link_test(code)
        if verdict not in ('all folds determined', 'some free folds'):
            counts['spherical links'] += 1
            continue
        t = CoreTopology(code)
        if not positive_lengths(t):
            counts['shared side lengths'] += 1
        elif old_box(t):
            counts['previous box family'] += 1
        else:
            accepted[key] = code
    print(dict(counts), 'retained', len(accepted))
    return accepted
