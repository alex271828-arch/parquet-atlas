"""Exact finite-construction primitives for the separate PDE engine.

The development adapter reads the preserved 2.3.10 arithmetic/geometry backend.
It does not dispatch its search or replay certificates. Every finite hinge sign
is evaluated independently; completion is the caller's coverage obligation.
"""
from functools import lru_cache
from hashlib import sha256
from importlib.util import module_from_spec, spec_from_file_location
from itertools import combinations
import json
import os
from pathlib import Path
import sys

sys.dont_write_bytecode = True
ROOT = Path(__file__).resolve().parent
VENDOR = Path(os.environ.get('PDE_ENGINE_VENDOR', str(
    ROOT.parent / 'vendor'))).resolve()
if not (VENDOR / 'backend/trivalent_metric.py').is_file():
    raise ImportError('Preserved exact backend is missing: ' + str(VENDOR))
sys.path.insert(0, str(VENDOR))
sys.path.insert(0, str(VENDOR / 'backend'))
sys.path.insert(0, str(VENDOR / 'backend/batch'))

# The inherited backend imports a module literally named runtime. This adapter
# deliberately provides that API without choosing an ambient Z3 installation.
@lru_cache(None)
def _z3_runtime():
    path = VENDOR / 'backend/software/regular-face-enumerator-v8/runtime.py'
    spec = spec_from_file_location('_pde_preserved_z3_runtime', path)
    mod = module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def load_z3():
    return _z3_runtime().load_z3()

from reference import normalized as normalize
from trivalent_metric import A, Excluded, Unresolved, panel, anchored_face, hinged_face
from one_parameter.exact import requirements, check, sphere_children
from one_parameter.roots_exact import parse
from trivalent_geometry import classify_pose
from proper_orbits import automorphisms, proper_orbits

EQUIVALENCE = 'Unlabelled prescribed-face bodies up to rotations and translations; distinct mirror images separate.'
LABELED_EQUIVALENCE = 'Fixed vertex labels up to Euclidean isometry, including reflection.'
SCOPE = 'Unit regular faces, proper embedding and a nonempty closed visibility kernel.'


@lru_cache(maxsize=256)
def _requirements(faces):
    return requirements([list(f) for f in faces])


def _req(faces):
    return _requirements(tuple(map(tuple, faces)))


def _check(faces, points):
    bad = check(points, _req(faces))
    if bad is not None:
        raise Excluded(json.dumps(bad, sort_keys=True))


def initial(faces, base):
    """Fix one regular face; no spatial reflection quotient is assumed here."""
    points = {v: (x, y, A()) for v, (x, y) in zip(faces[base], panel(len(faces[base])))}
    _check(faces, points)
    return points


def pack(points):
    """Data-only exact point encoding; labels remain normalized integers."""
    return [[v, [x.text() for x in points[v]]] for v in sorted(points)]


def unpack(encoded):
    points = {}
    for v, xyz in encoded:
        if type(v) is not int or v in points or not isinstance(xyz, list) or len(xyz) != 3:
            raise ValueError('Invalid exact point checkpoint')
        points[v] = tuple(parse(s) for s in xyz)
    return points


def children(faces, points, step):
    """Return every finite child, including both hinge signs.

    [] is proved exclusion. Unresolved means the proposed operation has an
    unrepresented family, so the caller must preserve the entire pending branch.
    No currently supported operation mixes a finite and unresolved result.
    """
    _check(faces, points)
    kind = step['kind']
    if kind == 'hinge':
        alternatives = []
        for sign in (-1, 1):
            try:
                alternatives.append(hinged_face(faces, points, step, sign))
            except Excluded:
                continue
    elif kind == 'panel':
        alternatives = [anchored_face(faces[step['face']], step['anchors'], points)]
    elif kind == 'sphere':
        v = step['vertex']
        if v in points or any(a not in points for a in step['anchors']):
            raise ValueError('Sphere step has invalid known/unknown labels')
        values, why = sphere_children(points, v, step['anchors'], _req(faces))
        if values is None:
            # A checked noncollinearity theorem applies only to proper
            # completions. An inconsistent prefix can still put its three
            # centers on a line. Reprove the theorem from the input and
            # test that exact degeneracy before discarding such a prefix.
            import structural
            from one_parameter.exact import sub, cross, norm
            anchors = step['anchors']
            if len(anchors) == len(set(anchors)) == 3:
                data = structural.prepare(faces)
                if (not data['conflicts'] and set(anchors) <= data['chords'][v]
                        and structural.sphere_certificate(v, anchors, data['face_sets'], data['metric'])):
                    a, b, c = (points[k] for k in anchors)
                    if not norm(cross(sub(b,a), sub(c,a))):
                        return []
            raise Unresolved(json.dumps(why, sort_keys=True))
        alternatives = [{v: q} for q in values]
    else:
        raise ValueError('Unsupported finite construction kind: ' + str(kind))
    out, seen = [], set()
    for placed in alternatives:
        if any(v in points and points[v] != q for v, q in placed.items()):
            continue
        child = dict(points)
        child.update(placed)
        try:
            _check(faces, child)
        except Excluded:
            continue
        # Only identical coordinates are collapsed here. Reflected coordinates
        # survive until the complete labeled metric bank is formed.
        key = tuple((v, tuple(x.text() for x in child[v])) for v in sorted(child))
        if key not in seen:
            seen.add(key)
            out.append(child)
    return out


def classify(faces, points, deadline):
    """Full proper embedding and closed-kernel decision; unknown stays open."""
    import geometry_witness
    return geometry_witness.classify_pose(faces,points,deadline)


def publish(faces, bank):
    """Convert a complete labeled metric bank to the requested equivalence.

    The caller asserts that the bank is complete. The inherited quotient checks
    exact closure under every face automorphism before producing public classes.
    IDs and normalized vertex labels must be retained in the source bank.
    """
    if isinstance(bank, dict):
        if bank.get('count_is_complete') is not True:
            raise ValueError('Cannot publish an incomplete realization bank')
        rows = bank['realizations']
    else:
        rows = bank
    # Absence needs no symmetry computation.
    orbits = proper_orbits(faces, rows, automorphisms(faces), representatives_only=True) if rows else []
    classes = []
    for orbit in orbits:
        for item in orbit['classes']:
            transform = ([[-1, 0, 0], [0, 1, 0], [0, 0, 1]]
                         if item['representative_pose'] == 'mirror'
                         else [[1, 0, 0], [0, 1, 0], [0, 0, 1]])
            classes.append(dict(item, coordinate_transform=transform))
    return dict(equivalence=EQUIVALENCE, count_is_complete=True,
                count=len(classes), labeled_metric_count=len(rows),
                representation='Apply coordinate_transform to the coordinates of representative_solver_id in the normalized labeled bank.',
                realizations=classes, orbits=orbits)


@lru_cache(None)
def source_manifest():
    """Bind all reusable backend code, not merely modules loaded so far."""
    suffixes = {'.py', '.c', '.cpp', '.hpp', '.h', '.in', '.wl', '.dylib', '.so'}
    files = {}
    for folder in ('backend', 'one_parameter'):
        for path in sorted((VENDOR / folder).rglob('*')):
            # Bind shipped native libraries, but never generated cache entries.
            # Test relative components so an installation under an unrelated
            # ancestor named "tests" still binds all of its backend sources.
            if path.is_file() and path.suffix in suffixes and not {'__pycache__', 'tests', 'native-cache', 'shared-cache', 'compiled_cache'} & set(path.relative_to(VENDOR).parts):
                files[str(path.relative_to(VENDOR))] = sha256(path.read_bytes()).hexdigest()
    return files


@lru_cache(None)
def identity():
    import flint
    import algebraic
    import sympy_runtime
    data = json.dumps(source_manifest(), sort_keys=True, separators=(',', ':')).encode()
    return dict(adapter_sha256=sha256(Path(__file__).read_bytes()).hexdigest(),
                vendor_source_sha256=sha256(data).hexdigest(),
                vendor_source_count=len(source_manifest()),
                vendor_root=str(VENDOR), python=sys.version,
                flint_version=flint.__version__, sympy=sympy_runtime.identity(),
                flint_library_sha256=sha256(Path(algebraic.libs[0]).read_bytes()).hexdigest())
