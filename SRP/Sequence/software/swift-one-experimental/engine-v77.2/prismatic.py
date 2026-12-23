"""Finite covers recognized solely by cyclic face incidence."""
import antiprism
import prism


def recognize(faces):
    if antiprism._rings(faces) is not None:
        return 'antiprism'
    if prism._match(faces) is not None:
        return 'prism'
    return None


def cover(faces):
    kind = recognize(faces)
    if kind is None:
        return None, None
    poses = (antiprism if kind == 'antiprism' else prism).poses(faces)
    expected = 1 if kind == 'antiprism' else 2**len(prism._match(faces)[2])
    if not poses or len(poses) != expected:
        raise ValueError('Incomplete prismatic construction')
    return dict(kind=kind, complete=True, steps=[], placements=expected), poses


def accounted(state):
    """One settled leaf per placement. A partial ledger cannot certify absence."""
    plan = state['plan']
    if plan.get('kind') not in ('prism','antiprism'):
        return True
    ledger = state['placement_ledger']
    ids = {body['id'] for body in state['bank']}
    return (plan['placements'] == state['nodes'] == len(ledger)
            and [r['placement'] for r in ledger] == list(range(len(ledger)))
            and state['excluded'] == sum(r['verdict']=='excluded' for r in ledger)
            and all(r['verdict'] in ('admissible', 'excluded') for r in ledger)
            and ids == {r['body'] for r in ledger if r['verdict']=='admissible'})
