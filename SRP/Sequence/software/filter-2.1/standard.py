"""Standard necessary-condition filter on a canonical, oriented SRP face list.

Geometry assumes proper intersections, unit regular faces, and a nonempty closed visibility kernel.
A retained result has undecided realizability. See standard_support/METHOD.md.
"""

from collections import Counter, defaultdict
from functools import wraps

from standard_support import local_gram, native_gram
from standard_support.folds import FoldCover

COARSE = FoldCover(256)
FINE = FoldCover(1024)
PROPAGATION_OPTIONS = dict(seconds=None, max_nodes=2048, global_affine=True,
                           forced=True, embedding=True, enhanced=True, star=True)


def prewarm():
    """Prepare the shared C++17 local contractor once before worker launch."""
    from standard_support import native_distance
    native_distance.native()
    return native_gram.native() is not None


def _gram(faces):
    result = native_gram.check(faces)
    return result if result is not None else _gram_reference(faces)


def _gram_reference(faces):
    arcs = defaultdict(list)
    for face in faces:
        n = len(face)
        for i,v in enumerate(face):
            arcs[v].append((face[i-1],face[(i+1)%n],n))
    return local_gram.check({'arcs':arcs},max_rounds=32)


def _proposal_route(check):
    @wraps(check)
    def guarded(faces):
        import numpy as np
        try:
            # Some BLAS implementations set warning flags even on a finite
            # product. Explicit finite checks protect quantization. Only the
            # interval verifiers can reject a candidate.
            with np.errstate(over='ignore', divide='ignore', invalid='ignore'):
                return check(faces)
        except (ArithmeticError, np.linalg.LinAlgError) as exc:
            return dict(excluded=False, reason='arithmetic_inconclusive',
                        detail=str(exc), filtering_complete=False)
    return guarded


@_proposal_route
def _linear(faces):
    from standard_support.linear_filter import check
    return check(faces)


@_proposal_route
def _psd(faces):
    from standard_support.psd_filter import check
    return check(faces,max_iterations=100)


@_proposal_route
def _metric(faces):
    from standard_support.metric_filter import check
    return check(faces,exhaustive=False,max_cliques=1000,max_subset_vertices=8)


@_proposal_route
def _propagate(faces):
    from standard_support.propagation_filter import check
    seed = max(range(len(faces)),key=lambda i: len(faces[i]))
    return dict(check(faces,seed_index=seed,seed_mode='large',**PROPAGATION_OPTIONS),
                seed_face=seed)


@_proposal_route
def _stars(faces):
    from standard_support import trihedral
    from standard_support.certificates import fingerprint
    from standard_support.propagation_filter import check
    attempts = Counter()
    distance_cache = []
    for v in sorted(trihedral.fans(faces)):
        seed = trihedral.construct(faces,v)
        if seed['status'] == 'impossible':
            return dict(excluded=True,reason=seed['reason'],seed_vertex=v)
        if seed['status'] != 'ready':
            attempts['unavailable_seed'] += 1
            continue
        result = check(faces,_initial_positions=seed['positions'],
                       _distance_cache=distance_cache,**PROPAGATION_OPTIONS)
        if result['excluded']:
            return dict(result, seed_vertex=v, certificate=dict(
                format='trihedral-standard-1', input_sha256=fingerprint(faces),
                seed_vertex=v, seed_faces=seed['seed_faces'], max_nodes=2048))
        attempts[result.get('reason','undecided')] += 1
    return dict(excluded=False,reason='no_trihedral_contradiction',attempts=dict(attempts))


STAGES = (('gram',_gram), ('bins256',COARSE.check), ('linear',_linear), ('psd',_psd),
          ('rank',_metric), ('propagation',_propagate), ('stars',_stars), ('bins1024',FINE.check))


def evaluate(faces, order=None):
    """Return a JSON-serializable decision on a dense canonical Census face list."""
    if not faces or any(not 3 <= len(face) <= 11 for face in faces):
        raise ValueError('Standard filtering requires a face list with face sizes from 3 to 11')
    checks = STAGES
    if order is not None:
        by_name = dict(STAGES)
        if len(order) != len(by_name) or set(order) != set(by_name):
            raise ValueError('F order must be a permutation of the standard checks')
        checks = [(name, by_name[name]) for name in order]
    stages = {}
    for name,check in checks:
        try:
            result = check(faces)
        except ModuleNotFoundError as exc:
            # The normal launcher preflights dependencies. Direct library callers
            # still get usable geometry and an explicit record of omitted routes.
            if exc.name not in ('numpy','scipy','clarabel'):
                raise
            result = dict(excluded=False,reason='dependency_unavailable',
                          dependency=exc.name,filtering_complete=False)
        except ArithmeticError as exc:
            result = dict(excluded=False,reason='arithmetic_inconclusive',
                          detail=str(exc),filtering_complete=False)
        stages[name] = {k: v for k,v in result.items() if k not in ('seconds','cached_components')}
        if result['excluded']:
            return dict(excluded=True,reason=result.get('kind') or result.get('reason') or name,
                        stage=name,stages=stages)
    return dict(excluded=False,reason='undecided',stages=stages)
