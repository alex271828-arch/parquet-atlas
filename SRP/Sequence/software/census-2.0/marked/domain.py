"""Generate the complete local word menu at the given maximum from first principles."""

from itertools import product
from math import lcm

from flint import ctx

from corona import Corona
from face_cycle import canonical, reduce_links


def audit_domain(n):
    if n not in range(7, 12):
        raise ValueError('expected a maximum from 7 through 11')
    sizes = tuple(range(3, n + 1))
    scale = lcm(*sizes)
    angles = {k: scale - 2 * (scale // k) for k in sizes}
    words = set()
    for degree in (3, 4, 5):
        for word in product(sizes, repeat=degree):
            sectors = [angles[k] for k in word]
            if 2 * max(sectors) < sum(sectors) < 2 * scale:
                words.add(canonical(word))

    excluded, results = set(), []
    # Every trivalent corner at an odd marked face determines the initial
    # fold up to reflection. Keep both signs at every subsequent step.
    # A failure to decide a corner is not evidence against that corner.
    previous_precision = ctx.prec
    try:
        for marked in range(7, n + 1, 2):
            local = sorted(w for w in words if marked in w)
            solver = Corona(local, marked, bits=512)
            for sig in local:
                if len(sig) != 3:
                    continue
                i = sig.index(marked)
                row = solver.run(sig[(i+1) % 3], sig[(i+2) % 3])
                row.pop('elapsed_seconds', None)
                results.append(row)
                if row['status'] == 'EXCLUDED' and row['stats']['possible_closures'] == 0:
                    excluded.add(sig)
    finally:
        ctx.prec = previous_precision
    retained, rounds = reduce_links(words - excluded)
    return dict(allowed_face_sizes=sizes, degrees=[3, 4, 5], initial_count=len(words),
                corona_excluded=sorted(excluded), corona_results=results, walk_rounds=rounds,
                retained=retained, retained_count=len(retained),
                degree_five=[x for x in retained if len(x) == 5])
