"""Bounded proposal acceleration by exact algebraic Gram recognition.

The worker is part of the solver, not a certificate replay. Discovery coordinates
are used only to propose a number field and its elements; the accepted body is
defined by exact identities and rigorously enclosed strict geometric predicates.
"""
from fractions import Fraction
import json
import math
from pathlib import Path
import subprocess
import sys
from time import monotonic

HERE = Path(__file__).resolve().parent


def worker(data, proposal, out):
    from exact import atomic_json
    from gram_pose import certify_gram_pose
    from metric_isolation import isolate_metric_box
    from recognition import recognize
    out = Path(out)
    out.mkdir(parents=True, exist_ok=False)
    began = monotonic()
    result = dict(status='unproved', positive_certified=False,
                  global_search_complete=False)
    try:
        recognition = recognize(data['faces'], proposal)
        atomic_json(out/'recognition.json', recognition)
        if recognition['metric_existence_proved']:
            result = certify_gram_pose(data['faces'], recognition, out/'geometry')
            # Preserve the complete positive body before optional isolation.
            result['seconds'] = monotonic()-began
            atomic_json(out/'result.json', result)
            if result['positive_certified']:
                isolation = isolate_metric_box(data['faces'], result)
                atomic_json(out/'metric-isolation.json', isolation)
                if isolation['unique_root_proved'] and isolation['root_contained']:
                    result['metric_isolation'] = isolation
                else:
                    result['isolation_reason'] = isolation.get('reason', 'uniqueness_not_proved')
        else:
            result['reason'] = recognition['reason']
    except (ArithmeticError, ValueError, TypeError, NotImplementedError) as error:
        result['reason'] = f'{type(error).__name__}: {error}'
    result['seconds'] = monotonic()-began
    atomic_json(out/'result.json', result)
    return result


def certify_candidate(data, proposal, out, seconds, positive_defect=False):
    """Return an accepted exact pose or an explicitly unresolved proposal.

    The optional accelerator runs in its own process so field recognition cannot
    consume an unbounded local allowance. The full exact solver remains the
    fallback for arbitrary regular face sizes and singular proposals.
    """
    from exact import atomic_json
    from exact_proposal import certify_proposal
    out = Path(out)
    out.mkdir(parents=True, exist_ok=False)
    began = monotonic()
    allowance = seconds if seconds else math.inf
    atomic_json(out/'input.json', data)
    atomic_json(out/'proposal.json', proposal)
    vertices = {v for face in data['faces'] for v in face}
    result = dict(status='unproved', positive_certified=False,
                  global_search_complete=False)
    if positive_defect:
        angles = {v: Fraction(0) for v in vertices}
        for face in data['faces']:
            for v in face:
                angles[v] += Fraction(len(face)-2, len(face))
        if any(angle >= 2 for angle in angles.values()):
            result['reason'] = 'input_has_nonpositive_defect'
            atomic_json(out/'result.json', result)
            return result
    # This is only a scheduling heuristic. An unpromising numerical endpoint
    # is left entirely in the exact residual domain, not certified impossible.
    import numpy as np
    from scipy.spatial import ConvexHull, QhullError
    rows = np.asarray(proposal['coordinates'], dtype=float)
    try:
        exposed = set(map(int, ConvexHull(rows).vertices))
    except QhullError:
        exposed = set(range(len(rows)))
    if len(exposed) < len(rows):
        result.update(status='deferred_numerical_nonexposure',
                      reason='Numerically unexposed vertices; exact complement retains this proposal',
                      numerical_unexposed_labels=[proposal['labels'][i] for i in range(len(rows))
                                                 if i not in exposed],
                      globally_excluded=False, seconds=monotonic()-began)
        atomic_json(out/'result.json', result)
        return result
    if len(vertices) >= 10 and all(len(face) in (3,4,5,6) for face in data['faces']):
        command = [sys.executable, str(Path(__file__).resolve()),
                   str(out/'input.json'), str(out/'proposal.json'), str(out/'algebraic')]
        with (out/'algebraic.stdout.log').open('w') as stdout, (out/'algebraic.stderr.log').open('w') as stderr:
            try:
                completed = subprocess.run(command, stdout=stdout, stderr=stderr,
                                           timeout=None if math.isinf(allowance) else allowance)
                path = out/'algebraic/result.json'
                if completed.returncode == 0 and path.exists():
                    result = json.loads(path.read_text())
                    result['method'] = 'exact_algebraic_gram_recognition'
                else:
                    result['reason'] = f'algebraic_worker_exit_{completed.returncode}'
            except subprocess.TimeoutExpired:
                result['reason'] = 'algebraic_proposal_time_limit'
                saved = out/'algebraic/result.json'
                if saved.exists():
                    completed_positive = json.loads(saved.read_text())
                    if completed_positive.get('positive_certified') is True:
                        result = dict(completed_positive,
                                      method='exact_algebraic_gram_recognition',
                                      optional_acceleration_interrupted=True)
    left = allowance-(monotonic()-began)
    if not result['positive_certified'] and left > 0:
        previous = result
        result = certify_proposal(data, proposal, out/'localized',
                                  seconds=0 if math.isinf(left) else left,
                                  positive_defect=positive_defect)
        result['algebraic_attempt'] = {k: previous[k] for k in ('status','reason','method') if k in previous}
        result['method'] = 'localized_exact_real_arithmetic'
    result['seconds'] = monotonic()-began
    atomic_json(out/'result.json', result)
    return result


if __name__ == '__main__':
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('input', type=Path)
    parser.add_argument('proposal', type=Path)
    parser.add_argument('out', type=Path)
    args = parser.parse_args()
    worker(json.loads(args.input.read_text()), json.loads(args.proposal.read_text()), args.out)
