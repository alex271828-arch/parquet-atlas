"""FM: finite rigid extensions with the existing realization held fixed.

Belts supply search regions, never a restriction on completeness. The region
expands to the whole target. A full belt is tried first because its dense
constraints often simplify elimination; then subsets are tried by face count.
Empty extensions exclude the parent; finite extensions keep
every compatible placement. Nonfinite and undecided trials never discard it.
"""
from itertools import combinations, chain
from collections import Counter
import time

from .polynomial import solve_fragment, chord_squared
from .result_contracts import require_complete


def boundary_vertices(faces, indices):
    edges = Counter(tuple(sorted((a, b))) for i in indices
                    for a, b in zip(faces[i], faces[i][1:]+faces[i][:1]))
    return {v for edge, count in edges.items() if count == 1 for v in edge}


def belt_regions(faces, current):
    """Nested prescribed star belts, ending with all of C if necessary."""
    region = set(current)
    all_faces = set(range(len(faces)))
    while region != all_faces:
        boundary = boundary_vertices(faces, region)
        enlarged = region | {i for i, f in enumerate(faces) if set(f) & boundary}
        if enlarged == region:
            enlarged = all_faces
        region = enlarged
        yield sorted(region)


def _connected_to_fixed(faces, chosen, fixed_vertices):
    reached = set(fixed_vertices)
    remaining = set(chosen)
    while remaining:
        attachable = {i for i in remaining if reached & set(faces[i])}
        if not attachable:
            return False
        for i in attachable:
            reached.update(faces[i])
        remaining -= attachable
    return True


def _movable_face(faces, chosen, fixed_vertices):
    """A nonempty realization cannot be relatively rigid with a free leaf.

    All coordinates of fixed vertices count as joints. A polygon with at most
    two joints has a genuine rigid rotation or translation of its remaining
    vertices. Distinctness is open and survives a sufficiently small motion.
    This skips only candidates for *nonempty rigidity*, not parent branches.
    """
    fixed_vertices = set(fixed_vertices)
    for i in chosen:
        vertices = set(faces[i])
        if vertices <= fixed_vertices:
            continue
        other = fixed_vertices | {v for j in chosen if j != i for v in faces[j]}
        if len(vertices & other) <= 2:
            return i
    return None


def _remove_metric_redundancy(faces, chosen, current):
    """Delete added faces when every chord equation is still explicitly present.

    This preserves the *entire* anchored metric solution set. It is a cheap
    inclusion reduction, not a claim to minimum rigidity among all face sets.
    """
    constraints = {}
    for fi in chosen:
        f = faces[fi]
        n = len(f)
        constraints[fi] = {(tuple(sorted((f[i], f[j]))), chord_squared(n, min(j-i, n-j+i)))
                           for i, j in combinations(range(n), 2)}
    keep = list(chosen)
    dropped = []
    for fi in sorted(set(chosen)-set(current)):
        other = [i for i in keep if i != fi]
        if set(other) == set(current):
            continue
        available = set().union(*(constraints[i] for i in other))
        if constraints[fi] <= available:
            keep = other
            dropped.append(fi)
    assert {v for i in keep for v in faces[i]} == {v for i in chosen for v in faces[i]}
    return keep, dropped


def extend(faces, current_face_indices, fixed_points, progress=None, options=None):
    """Search a finite relative extension without changing a fixed coordinate.

    Options: ``max_seconds`` (whole FM search), ``per_attempt_seconds`` (one
    algebraic solve), and ``max_candidates``. Omission means no such limit.
    Limits return pending/undecided work. Minimum face count is an ordering
    heuristic: a belt or a previously undecided smaller subset may prevent a
    global minimum proof, and the result states that explicitly.
    """
    options = dict(options or {})
    current = tuple(dict.fromkeys(current_face_indices))
    fixed_vertices = set(fixed_points)
    expected = {v for i in current for v in faces[i]}
    if fixed_vertices != expected:
        raise ValueError('FM must fix exactly the vertices of the current fragment')
    start = time.monotonic()
    tested = set()
    trials = []
    structural_skips = Counter()
    undecided = []
    full_nonfinite = None

    def elapsed(): return time.monotonic()-start

    def finish(status, **fields):
        return dict(status=status, face_indices=list(current), poses=[], complete=False,
                    fm=dict(relative_to_fixed_fragment=True, belt_search=True,
                            attempts=len(trials), structural_skips=dict(structural_skips),
                            trials=trials, undecided_trials=undecided,
                            elapsed_seconds=elapsed()), **fields)

    for belt_number, region in enumerate(belt_regions(faces, current), 1):
        added = sorted(set(region)-set(current))
        if progress:
            progress('fm_belt', dict(belt=belt_number, candidate_faces=len(added)))
        if options.get('max_seconds') is not None and elapsed() >= options['max_seconds']:
            return finish('undecided', reason='FM time allowance exhausted; current branch remains pending')
        # A complete moving family for every introduced vertex proves that
        # neither this region nor any nonempty added-face subset is finite.
        # Skip these extension choices only; the parent branch is unchanged.
        from .belt_precheck import even_regular_triangle_belt
        flexible_belt = even_regular_triangle_belt(faces,current,region,fixed_points)
        if flexible_belt is not None:
            trial = dict(belt=belt_number,face_indices=list(region),added_faces=added,
                         status='nonfinite',proof=flexible_belt['proof'],
                         every_nonempty_added_subset_nonfinite=True)
            trials.append(trial)
            structural_skips['proved_flexible_belt_subsets'] += (1 << len(added))-1
            if progress:
                progress('fm_belt_flexible',dict(belt=belt_number,
                    added_faces=len(added),new_vertices=len(flexible_belt['new_cycle']),
                    subsets_skipped=(1 << len(added))-1,
                    reason='Exact moving family; every introduced vertex varies'))
            if len(region) == len(faces):
                full_nonfinite = trial
            continue
        proposals = chain([tuple(added)],
                          chain.from_iterable(combinations(added, size) for size in range(1, len(added))))
        for extra in proposals:
                if options.get('max_seconds') is not None and elapsed() >= options['max_seconds']:
                    return finish('undecided', reason='FM time allowance exhausted; current branch remains pending')
                chosen = tuple(sorted(set(current) | set(extra)))
                if chosen in tested:
                    continue
                tested.add(chosen)
                if not _connected_to_fixed(faces, extra, fixed_vertices):
                    structural_skips['unanchored_component'] += 1
                    continue
                if _movable_face(faces, chosen, fixed_vertices) is not None:
                    structural_skips['movable_face'] += 1
                    continue
                remaining = None
                if options.get('max_seconds') is not None:
                    remaining = options['max_seconds']-elapsed()
                    if remaining <= 0:
                        return finish('undecided', reason='FM time allowance exhausted; current branch remains pending')
                if options.get('max_candidates') is not None and len(trials) >= options['max_candidates']:
                    return finish('undecided', reason='FM candidate allowance exhausted; current branch remains pending')
                allowance = options.get('per_attempt_seconds')
                if remaining is not None:
                    allowance = remaining if allowance is None else min(remaining, allowance)
                if progress:
                    progress('fm_solve', dict(belt=belt_number, added_faces=list(extra), attempt=len(trials)+1))
                result = solve_fragment(faces, chosen, fixed_points=fixed_points, max_seconds=allowance)
                trial = dict(belt=belt_number, face_indices=list(chosen), added_faces=list(extra),
                             status=result['status'], proof=result.get('proof'),
                             elapsed_seconds=result.get('elapsed_seconds'))
                trials.append(trial)
                if result['status'] in ('finite', 'empty'):
                    require_complete(result, 'FM algebraic extension')
                if result['status'] == 'empty':
                    answer = finish('empty', reason='A prescribed extension has no compatible real realization')
                    answer.update(face_indices=list(chosen), proof=result['proof'], complete=True)
                    return answer
                if result['status'] == 'finite':
                    reduced, dropped = _remove_metric_redundancy(faces, chosen, current)
                    answer = finish('finite')
                    answer.update(face_indices=reduced, poses=result['poses'], complete=True,
                                  proof=result['proof'], minimum_proved=False,
                                  metric_equivalent_face_reduction=dict(original=list(chosen), removed=dropped,
                                      justification='Every chord equation of each removed face remains explicitly imposed by retained faces; all vertex labels remain present'),
                                  selection='Whole belt first for tractable elimination, then added-face subsets by size; remove metric-redundant faces; global minimum not required or asserted')
                    return answer
                if result['status'] == 'undecided':
                    undecided.append(trial)
                if len(chosen) == len(faces) and result['status'] == 'nonfinite':
                    full_nonfinite = trial
    if undecided:
        return finish('undecided', reason='No finite extension found; algebraic trials remain unresolved')
    if full_nonfinite is not None:
        return finish('positive_dimensional', reason='The complete anchored metric realization set has a non-isolated real point; a finite-list SRP conclusion is not justified',
                      proof=full_nonfinite['proof'])
    return finish('undecided', reason='No nontrivial finite extension established')
