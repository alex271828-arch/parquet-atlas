"""Completeness contracts at exact enumeration boundaries."""
from .arithmetic import Undecided


def require_complete(result, context, *, flag='complete'):
    """Reject partial or malformed finite banks before any branch is consumed.

    Constructive private charts may use an implicit local contract. Public
    enumerators and component banks must explicitly certify their whole bank.
    A missing or false marker is unresolved work, never an empty solution set.
    """
    if (not isinstance(result, dict) or
            result.get('status') not in ('finite', 'empty') or
            result.get(flag) is not True or
            not isinstance(result.get('poses'), list) or
            (result.get('status') == 'empty' and result['poses'])):
        raise Undecided(f'{context}: incomplete or malformed realization bank')
    return result
