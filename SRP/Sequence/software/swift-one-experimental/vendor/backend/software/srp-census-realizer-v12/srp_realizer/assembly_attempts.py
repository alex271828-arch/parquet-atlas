"""Transient reuse of unsuccessful exact component-join attempts.

This is scheduling evidence, never a cache of realization banks or exclusions.
The caller owns the ledger and its lifetime. An unchanged problem may retain
its unresolved result under an equal or smaller allowance; more resources or
different exact inputs always permit another attempt.
"""
from copy import deepcopy
import json

from .arithmetic import encode_points


def join_key(faces, components, constraints, anchor, max_variables):
    """Describe actual labelled algebraic input, without numerical rounding."""
    relations = []
    for constraint in constraints:
        left, right = sorted((tuple(constraint['a']), tuple(constraint['b'])))
        row = dict(kind=constraint['kind'], a=left, b=right)
        if constraint['kind'] == 'distance':
            row['squared'] = encode_points({0:(constraint['squared'], 0, 0)})
        relations.append(row)
    relations.sort(key=lambda row: json.dumps(row, sort_keys=True, separators=(',', ':')))
    problem = dict(format='assembly-unsuccessful-attempt-v1',
        faces=[list(face) for face in faces],
        components=[dict(id=cid, points=encode_points(points))
                    for cid, points in sorted(components.items())],
        constraints=relations, anchor=anchor, max_variables=max_variables)
    return json.dumps(problem, sort_keys=True, separators=(',', ':'), allow_nan=False)


def recalled(ledger, key, allowance):
    if ledger is None or key is None or key not in ledger:
        return None
    entry = ledger[key]
    previous = entry['allowance']
    # None means unbounded. A finite allowance never subsumes an unbounded one.
    if previous is not None and (allowance is None or allowance > previous):
        return None
    return deepcopy(entry['result'])


def remember(ledger, key, allowance, result):
    if ledger is None or key is None or result.get('status') not in ('undecided', 'nonfinite'):
        return
    # Partial placements must never become reusable banks. Keep the exact
    # relation and diagnostic proof, but expose no sampled or partial poses.
    diagnostic = deepcopy({k:v for k,v in result.items() if k != 'poses'})
    diagnostic.update(complete=False, poses=[])
    ledger[key] = dict(allowance=allowance, result=diagnostic)
