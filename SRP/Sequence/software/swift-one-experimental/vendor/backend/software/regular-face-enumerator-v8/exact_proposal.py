"""Turn a numerical placement into an exact admissible body when local solving succeeds."""
import argparse
from fractions import Fraction
import json
import math
from pathlib import Path
from time import monotonic

import numpy as np

from exact import z, Problem, approximate, atomic_json
from universal_exact.geometry import geometry, separate


def canonical_coordinates(problem, proposal):
    """Anchor the longest face and select the numerically outward orientation."""
    rows = proposal.get('coordinates', proposal.get('coordinates_approx', proposal))
    labels = sorted(problem.points)
    if isinstance(rows, dict):
        points = {v: np.asarray(rows[str(v)] if str(v) in rows else rows[v], dtype=float)
                  for v in labels}
    else:
        if len(rows) != len(labels):
            raise ValueError('Wrong number of proposed vertices')
        order = proposal.get('labels', labels) if isinstance(proposal, dict) else labels
        if len(order) != len(labels) or set(order) != set(labels):
            raise ValueError('Proposal labels do not match the input surface')
        points = {v: np.asarray(row, dtype=float) for v, row in zip(order, rows)}
    if any(p.shape != (3,) or not np.all(np.isfinite(p)) for p in points.values()):
        raise ValueError('Every proposed vertex needs three finite coordinates')
    a, b, c = max(problem.faces, key=len)[:3]
    origin = points[a]
    edge = points[b] - origin
    normal = np.cross(edge, points[c]-origin)
    if np.linalg.norm(edge) == 0 or np.linalg.norm(normal) == 0:
        raise ValueError('Degenerate proposed anchor face')
    axis = edge/np.linalg.norm(edge)
    normal /= np.linalg.norm(normal)
    frame = np.stack([axis, np.cross(normal, axis), normal])
    result = {v: frame @ (p-origin) for v, p in points.items()}
    volume6 = sum(np.dot(result[f[0]], np.cross(result[f[j]], result[f[j+1]]))
                  for f in problem.faces for j in range(1, len(f)-1))
    if volume6 < 0:
        for point in result.values():
            point[2] *= -1
    return result


def certify_proposal(data, proposal, out_dir, seconds=30, radius=1e-5,
                     positive_defect=False):
    if not math.isfinite(seconds) or seconds < 0 or not math.isfinite(radius) or radius <= 0:
        raise ValueError('Invalid local search limits')
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=False)
    began = monotonic()
    problem = Problem(data['faces'], positive_defect)
    points = canonical_coordinates(problem, proposal)
    solver = z.Tactic('qfnra-nlsat').solver()
    solver.add(*problem.metric)
    r = Fraction(str(radius))
    delta = z.RealVal(r.numerator)/r.denominator
    for v, row in points.items():
        for expression, number in zip(problem.points[v], row):
            n, d = float(number).as_integer_ratio()
            center = z.RealVal(n)/d
            solver.add(expression >= center-delta, expression <= center+delta)
    atomic_json(out / 'proposal.json', dict(coordinates={str(v): p.tolist() for v, p in points.items()},
                                          radius=str(r), positive_defect=positive_defect))
    (out / 'metric-local.smt2').write_text(solver.to_smt2())
    result = dict(status='unproved', global_search_complete=False, positive_certified=False,
                  independent_certificate_replay=False, classification_status='provisional',
                  solver='Z3 '+z.get_version_string())
    left = seconds - (monotonic()-began)
    if seconds and left <= 0:
        result['reason'] = 'time_limit_during_encoding'
    else:
        solver.set(timeout=max(1, int(left*1000)) if seconds else 0)
        answer = solver.check()
        result['metric_answer'] = str(answer)
        if answer == z.sat:
            model = solver.model()
            if any(not z.is_true(model.eval(a, model_completion=True)) for a in solver.assertions()):
                raise ArithmeticError('Local exact model fails an assertion')
            concrete = {v: [model.eval(t, model_completion=True) for t in row]
                        for v, row in problem.points.items()}
            witnesses = {}
            for name, rows in geometry(concrete, problem.faces):
                verdict, witness = separate(rows)
                if not verdict:
                    result.update(status='inadmissible_exact_point', failed_group=name,
                                  obstruction=witness)
                    break
                witnesses[name] = witness
            else:
                result.update(status='admissible', positive_certified=True,
                              coordinates_exact={str(v): [x.sexpr() for x in row]
                                                 for v, row in concrete.items()},
                              coordinates_approx={str(v): [approximate(x) for x in row]
                                                  for v, row in concrete.items()},
                              certificate_file='geometry.json',
                              equivalence='fixed labels modulo Euclidean isometries including reflection')
                atomic_json(out / 'geometry.json', witnesses)
        elif answer == z.unknown:
            result['reason'] = solver.reason_unknown()
        else:
            result['reason'] = 'no_metric_root_in_proposal_box'
    result['seconds'] = monotonic()-began
    atomic_json(out / 'result.json', result)
    return result


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('input', type=Path)
    parser.add_argument('proposal', type=Path)
    parser.add_argument('output', type=Path)
    parser.add_argument('--seconds', type=float, default=30)
    parser.add_argument('--radius', type=float, default=1e-5)
    parser.add_argument('--positive-defect', action='store_true')
    args = parser.parse_args()
    result = certify_proposal(json.loads(args.input.read_text()), json.loads(args.proposal.read_text()),
                              args.output, args.seconds, args.radius, args.positive_defect)
    print(result['status'])
    raise SystemExit(0 if result['positive_certified'] else 3)
