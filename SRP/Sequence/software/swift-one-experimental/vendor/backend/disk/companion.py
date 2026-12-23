"""Compare complete constructions on the same two labeled hinge edges."""
import numpy as np

from compile import register, Unsupported
from plans import complete_plans, signature


def compatible(lib, program, base_axes, other_axes, rows, depth, workers, screen):
    """Return a source-row mask. Every surviving source sign remains eligible."""
    if len(base_axes) != 2 or len(other_axes) != 2 or len(set(base_axes)) != 2 or set(base_axes) != set(other_axes):
        raise ValueError('Companion needs the same two distinct physical hinges')
    a, b = (base_axes.index(edge) for edge in other_axes)
    kept = np.zeros(len(rows), dtype=bool)
    # Reflecting an untracked companion placement reverses BOTH sines,
    # fixes its pinned base panel, and preserves every labeled distance.
    # Fix the first sine and test the two possible relative signs.
    for reverse_second in (False, True):
        indices = np.flatnonzero(~kept)
        if not len(indices):
            break
        # Cosine is the dot product of the coherently oriented face normals.
        # Either signed half-angle is allowed. t -> -t maps a closed dyadic
        # cell exactly to index 2**depth-1-k, including chart seams.
        target = np.ascontiguousarray(rows[indices][:, [a, b, a+2, b+2, 4]])
        target[:, 4] = 1
        if reverse_second:
            target[:, 3] = (1 << depth) - 1 - target[:, 3]
        screen(lib, program, target, depth, workers)
        kept[indices] = target[:, 4] != 0
    return kept


def choose(faces, base_plan, lib, rows, depth, workers, screen):
    """Sample for scheduling only; re-screen all original rows before exclusion."""
    if faces != base_plan['whole_body_faces']:
        raise ValueError('Companion belongs to a different face list')
    axes = signature(base_plan)
    limit = min(64, len(rows))
    sample = rows[np.random.default_rng(55211).choice(len(rows), limit, replace=False)]
    summary = dict(sample_depth=depth, sample_cells=limit, compiled=0, best_remaining=limit)
    best, best_program = None, None
    if limit:
        for other, _, _ in complete_plans(faces, max_faces=25, max_spheres=12):
            other_axes = signature(other)
            if set(other_axes) != set(axes):
                continue
            if (base_plan['face_ids'] == other['face_ids'] and base_plan['schedule'] == other['schedule']):
                continue
            try:
                program, _ = register(lib, other, tracked=0)
            except Unsupported:
                continue
            summary['compiled'] += 1
            survivors = int(compatible(lib, program, axes, other_axes, sample, depth, workers, screen).sum())
            if survivors < summary['best_remaining']:
                best, best_program = other, program
                summary['best_remaining'] = survivors
            if not survivors:
                break
    # A nearly uninformative pilot should leave the ordinary evaluator alone.
    # This threshold chooses work only and cannot remove a rectangle.
    minimum_gain = (limit+7)//8
    summary['minimum_exclusions'] = minimum_gain
    if limit-summary['best_remaining'] < minimum_gain:
        return None, None, summary
    return best, best_program, summary
