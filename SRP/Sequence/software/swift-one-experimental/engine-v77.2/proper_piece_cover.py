"""Persistent necessary cover for an arbitrary proper regular-face fragment.

The queue domains are parameter charts AND prescribed ordinary-sphere signs.
Unknown signs/ranks retain all possible completions. Certified metric root
neighborhoods may absorb a covering coordinate box; supplied hints alone never
resolve a domain. Properness, labeling equivalence and whole-body admissibility
of surviving roots are separate obligations.
"""
from collections import Counter
from itertools import product
from pathlib import Path
import argparse
import hashlib
import heapq
import inspect
import json
import math
import signal
import sys
import time

import numpy as np
from flint import arb, arb_mat, ctx
# The research closure currently provides the shared engine import binding.
from lifted_closure import Closure
from proper_piece_interval import ProperPiece
from proper_piece_derivatives import AnalyticPiece
from closure_root_proposals import RootProposals
from fixed_triangle_circle import FixedTriangleCircle
import reflection_recovery


class SignedPiece(ProperPiece):
    """Restrict explicit sphere children while retaining every 'both' child."""
    def evaluate_domain(self, domain, **kwargs):
        self._domain_signs = dict(domain['signs'])
        try:
            return self.evaluate(domain['charts'], domain['bounds'], **kwargs)
        finally:
            self._domain_signs = {}

    def _action(self, points, step):
        children = super()._action(points, step)
        stage = next(i for i, candidate in enumerate(self.steps) if candidate is step)
        wanted = getattr(self, '_domain_signs', {}).get(stage)
        if wanted is None or step['kind'] != 'sphere':
            return children
        return [row for row in children if row[1] not in (-1, 1) or row[1] == wanted]


def encode_ball(value):
    """Store the exact dyadic midpoint/radius, not a rounded printed decimal."""
    if not value.is_finite():
        raise ValueError('Only finite root-neighborhood balls can be persisted')
    item = dict(mid=[str(int(value.mid().man_exp()[0])), int(value.mid().man_exp()[1])],
                rad=[str(int(value.rad().man_exp()[0])), int(value.rad().man_exp()[1])])
    restored = decode_ball(item)
    if not value.contains(restored) or not restored.contains(value):
        raise ValueError('Root-neighborhood ball did not round-trip exactly')
    return item


def decode_ball(item):
    midpoint = tuple(map(int, item['mid']))
    radius = tuple(map(int, item['rad']))
    # Arb's public constructor rounds a positive radius upward even when the
    # input radius is already representable. Approach that exact dyadic radius
    # from below, then REQUIRE equality of the resulting stored midpoint and
    # radius. If a future library changes rounding, fail rather than enlarge a
    # previously certified root neighborhood silently.
    argument = (radius[0]*(1 << 64)-1, radius[1]-64) if radius[0] else (0, 0)
    value = arb(midpoint, argument)
    if tuple(map(int, value.mid().man_exp())) != midpoint or tuple(map(int, value.rad().man_exp())) != radius:
        raise ValueError('Arb dyadic root neighborhood could not be restored exactly')
    return value


def root_box_key(box):
    """Exact dyadic identity, never approximate root identification."""
    return tuple((tuple(map(int, v.mid().man_exp())), tuple(map(int, v.rad().man_exp())))
                 for v in box)


def certify_metric_root(model, *, center=None, radius=None, box=None):
    """Cheap existence and uniqueness check for a square original metric system."""
    if len(model.rows) != model.n:
        return None
    if box is None:
        if center is None or radius is None or len(center) != model.n:
            return None
        box = [arb(float(v))+arb(0, radius) for v in center]
    if len(box) != model.n or any(not x.is_finite() for x in box):
        return None
    midpoint = [v.mid() for v in box]
    J = model.jacobian(box)
    numeric = np.asarray([[float(v.mid()) for v in row] for row in J])
    try:
        inverse = np.linalg.inv(numeric)
    except (np.linalg.LinAlgError, ValueError):
        return None
    if not np.isfinite(inverse).all():
        return None
    C = arb_mat([[arb(float(v)) for v in row] for row in inverse])
    error = arb_mat(np.eye(model.n, dtype=int).tolist())-C*arb_mat(J)
    K = arb_mat([[v] for v in midpoint])-C*arb_mat([[v] for v in model.values(midpoint)])
    K += error*arb_mat([[v-m] for v, m in zip(box, midpoint)])
    if any(not K[i, 0].is_finite() for i in range(model.n)):
        return None
    inside = all(box[i].lower() < K[i, 0].lower() and K[i, 0].upper() < box[i].upper()
                 for i in range(model.n))
    norms = [sum((error[i, j].abs_upper() for j in range(model.n)), arb(0))
             for i in range(model.n)]
    if not inside or not all(v < 1 for v in norms):
        return None
    return dict(box=list(box), contraction=max(float(v.upper()) for v in norms),
                metric_existence_unique=True, admissibility_complete=False)


def overlaps_root_neighborhood(coordinate_box, roots):
    """Scheduling hint only: overlap never resolves or discards a domain."""
    return any(all(a.overlaps(b) for a, b in zip(root['box'], coordinate_box))
               for root in roots)


def contraction_bounds(parent, derivatives):
    """Hull ALL surviving path parameter boxes, then intersect with the parent.

    Missing parameter coverage retains the complete parent. A genuinely
    unknown parameter path contributes the full parent to a complete cover.
The resulting float endpoints are rounded outward and clipped to the original
exact-dyadic parent. No sampled derivative or midpoint decides contraction.
"""
    if not derivatives:
        return list(parent)
    boxes = []
    for result in derivatives:
        if result is None or result.get('excluded'):
            return list(parent)
        rows = result.get('parameter_boxes', [])
        complete = result.get('parameter_cover_complete')
        if complete is None:
            # Legacy results without an explicit cover guarantee must be
            # entirely smooth. A modern complete parameter cover can remain
            # valid when a later coordinate reconstruction has unknown rank.
            complete = (result.get('unknown_paths', 1) == 0 and
                        result.get('smooth_paths', 0) > 0 and
                        len(rows) == result.get('smooth_paths'))
        if not complete or not rows:
            return list(parent)
        boxes.extend(row['box'] for row in rows)
    result = list(parent)
    for axis in range(2):
        hull = boxes[0][axis]
        for box in boxes[1:]:
            hull = hull.union(box[axis])
        if not hull.is_finite():
            return list(parent)
        lo = math.nextafter(float(hull.lower()), -math.inf)
        hi = math.nextafter(float(hull.upper()), math.inf)
        result[2*axis] = max(parent[2*axis], lo)
        result[2*axis+1] = min(parent[2*axis+1], hi)
        if result[2*axis] > result[2*axis+1]:
            # The analytic contractor normally catches this; do not infer an
            # exclusion from the float serialization layer.
            return list(parent)
    return result


def _source_identity():
    # Bind every loaded local Python dependency, including the exact engine
    # modules and the shared AD arithmetic; exclude third-party libraries.
    folder = Path(__file__).resolve().parent
    project = folder.parents[2]
    sources = {}
    for module in list(sys.modules.values()):
        name = getattr(module, '__file__', None)
        if not name:
            continue
        path = Path(name).resolve()
        if path.suffix != '.py' or not path.is_relative_to(project):
            continue
        sources[str(path.relative_to(project))] = hashlib.sha256(path.read_bytes()).hexdigest()
    own = Path(__file__).resolve()
    sources[str(own.relative_to(project))] = hashlib.sha256(own.read_bytes()).hexdigest()
    return sources


def _width(domain):
    b = domain['bounds']
    return max(b[1]-b[0], b[3]-b[2])


def _measure(domain):
    b = domain['bounds']
    return (b[1]-b[0])*(b[3]-b[2])


def _compatible(domain, branch):
    wanted = dict(domain['signs'])
    for item in branch.get('signs', []):
        value = item['sign']
        if value in (-1, 1) and item['stage'] in wanted and value != wanted[item['stage']]:
            return False
    return True


def run(faces, output, *, seconds=90., base_face=None, precision=128,
        resume=False, root_proposals=(), certified_neighborhood_hints=(),
        maxdepth=40, cell_limit=None, analytic_width=.0625,
        lifted_radius=.25, progress_seconds=20., checkpoint_seconds=30.,
        extension_faces=None, reflection_normalization=True, workers=1):
    """One cell evaluator and transactional frontier for every worker count.

The scheduler is imported for workers=1 as well, before source binding. Worker
count is operational metadata and may change on an otherwise identical resume.
Certified root hints are checked only by the parent, never replayed per worker.
"""
    from proper_piece_parallel import run as shared_run
    return shared_run(faces, output, workers=workers, seconds=seconds,
        base_face=base_face, precision=precision, resume=resume,
        root_proposals=root_proposals,
        certified_neighborhood_hints=certified_neighborhood_hints,
        maxdepth=maxdepth, cell_limit=cell_limit, analytic_width=analytic_width,
        lifted_radius=lifted_radius, progress_seconds=progress_seconds,
        checkpoint_seconds=checkpoint_seconds, extension_faces=extension_faces,
        reflection_normalization=reflection_normalization)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('input', type=Path, help='JSON face list or object with faces')
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--seconds', type=float, default=90.)
    parser.add_argument('--workers', type=int, default=1)
    parser.add_argument('--base-face', type=int)
    parser.add_argument('--precision', type=int, default=128)
    parser.add_argument('--maxdepth', type=int, default=40)
    parser.add_argument('--resume', action='store_true')
    parser.add_argument('--root-proposals', type=Path)
    parser.add_argument('--extension-faces', type=Path, help='Optional original component face list; changes coverage scope to extendable fragments')
    parser.add_argument('--neighborhood-hints', type=Path)
    parser.add_argument('--progress-seconds', type=float, default=20.)
    parser.add_argument('--no-reflection-normalization', action='store_true',
                        help='Search both reflected halves explicitly')
    args = parser.parse_args()
    data = json.loads(args.input.read_text())
    extensions = json.loads(args.extension_faces.read_text()) if args.extension_faces else None
    if isinstance(extensions, dict): extensions = extensions['faces']
    proposals = json.loads(args.root_proposals.read_text()) if args.root_proposals else []
    hints = json.loads(args.neighborhood_hints.read_text()) if args.neighborhood_hints else []
    result = run(data.get('faces') if isinstance(data, dict) else data, args.output,
        seconds=args.seconds, base_face=args.base_face, precision=args.precision, workers=args.workers,
        maxdepth=args.maxdepth, resume=args.resume, extension_faces=extensions,
        reflection_normalization=not args.no_reflection_normalization,
        progress_seconds=args.progress_seconds,
        root_proposals=proposals.get('roots', proposals.get('proposals', [])) if isinstance(proposals, dict) else proposals,
        certified_neighborhood_hints=hints.get('root_neighborhoods', hints) if isinstance(hints, dict) else hints)
    print(json.dumps({k: result[k] for k in ('status', 'coverage_complete', 'root_neighborhood_count',
        'counts', 'sign_chart_resolved_fraction', 'seconds', 'stop_reason')}, indent=2), flush=True)
    return 0 if result['coverage_complete'] else 2


if __name__ == '__main__':
    raise SystemExit(main())
