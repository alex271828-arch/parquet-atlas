"""Replay the 21-vertex obstructions and compare independent growth modes.

Only this regression test reads a previous output. The search in
shared_growth.py generates its input from the requested face counts.
"""
import argparse
import json
from pathlib import Path
from tempfile import TemporaryDirectory

import shared_growth as growth
import metric


def require(ok, reason):
    if not ok:
        raise RuntimeError(reason)


def flat_edge(row):
    """Recover the last unknown cosine by a separate rank-three identity."""
    hinges, z3 = metric.geometry._backend()
    from hinge_forced import propagate
    from hinge_decision import COS, SIN

    stars = hinges.rings(metric.face_records(row['faces']))
    result = propagate(stars)
    require(result['state'] == 'contradiction', 'forced links did not contradict')
    vertex = result['vertex']
    edges, angles = stars[vertex]
    known = result['known']
    require(len(edges) == 5, 'expected a five-ray link')
    i, = [j for j, edge in enumerate(edges) if edge not in known]
    edges = list(edges[i:]) + list(edges[:i])
    angles = list(angles[i:]) + list(angles[:i])

    # Rotate the missing fold to ray 0. All Gram entries are known except
    # the scalar product of rays 1 and 4. The known ends supply four folds.
    simplify = z3.simplify
    gram = [[z3.RealVal(int(j == k)) for k in range(5)] for j in range(5)]
    for j, a in enumerate(angles):
        gram[j][(j+1)%5] = gram[(j+1)%5][j] = COS[a]
        if j:
            p, q = j-1, (j+1)%5
            b = angles[p]
            gram[p][q] = gram[q][p] = simplify(COS[b]*COS[a] + SIN[b]*SIN[a]*known[edges[j]])

    # Rays 0, 2, 3 span space. The Schur complement of their Gram matrix
    # must vanish. Starting from zero in slots (1,4) and (4,1) thus gives
    # minus the required entry after these three eliminations.
    active = set(range(5))
    for p in (0, 2, 3):
        pivot = gram[p][p]
        require(z3.is_true(simplify(pivot > 0)), 'singular reference rays')
        active.remove(p)
        for j in active:
            for k in active:
                gram[j][k] = simplify(gram[j][k] - gram[j][p]*gram[p][k]/pivot)
    dot = simplify(-gram[1][4])
    a, b = angles[0], angles[-1]
    cosine = simplify((dot-COS[a]*COS[b])/(SIN[a]*SIN[b]))
    require(z3.is_true(simplify(cosine == -1)), 'expected a flat crease')
    return dict(id=row['id'], vertex=vertex, edge=edges[0], angles=angles,
                flanking_ray_dot=dot.sexpr(), dihedral_cosine=cosine.sexpr())


def compare(expected):
    # Each switch changes only how the search is performed. No cutoff.
    with TemporaryDirectory() as tmp:
        folder = Path(tmp)
        binary = growth.compile_worker(folder, 128)
        out = []
        for grid in (0, 128):
            ids = None
            for batch in (1, 64):
                result = growth.census(folder, binary, [((9,1,7,2,3), True)],
                                       bins=128, grid=grid, batch_size=batch,
                                       menu_cache=folder/'menu', angular_only=True)
                require(result['sewing_exhausted'], 'unfinished root')
                found = {row['canonical_code'] for row in result['maps']}
                if ids is not None:
                    require(found == ids, 'different angular maps in this regression')
                if grid:
                    require(found == expected, 'replay differs from the saved maps')
                ids = found
                out.append({k:v for k,v in result.items() if k not in ('histograms','maps')})
        return out


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('result', type=Path)
    parser.add_argument('--compare', action='store_true', help='rerun all four search modes')
    args = parser.parse_args()
    data = json.loads(args.result.read_text())
    require(data['exhausted'] and len(data['maps']) == 2, 'need both closed maps')
    require(data['job_roots'] == 960 and not data['open_roots'], 'incomplete coverage')
    verified = dict(flat_edges=[flat_edge(row) for row in data['maps']])
    if args.compare:
        verified['comparison'] = compare({row['canonical_code'] for row in data['maps']})
    print(json.dumps(verified, indent=2))
