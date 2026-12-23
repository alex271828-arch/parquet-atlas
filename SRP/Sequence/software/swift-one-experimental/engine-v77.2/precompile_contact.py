"""Necessary rational completion of a proper alternating four-face vertex.

No runtime, field, solver, or body classifier is imported. The caller binds its
actual exact/interval arithmetic and this source. A returned point is the only
possible proper completion under the checked original incidence, not existence
or admissibility. Existing coordinates are never changed.
"""
from hashlib import sha256
import json

SCHEMA = 'proper-alternating-contact-v1'


def detect(faces):
    """Return complete checked cyclic stars; unsupported stars are omitted."""
    if (not faces or any(len(f) < 3 or len(set(f)) != len(f)
                         or any(type(v) is not int for v in f) for f in faces)):
        raise ValueError('Normalized simple face cycles required')
    incident = {}
    for fi, f in enumerate(faces):
        for j, v in enumerate(f):
            incident.setdefault(v, []).append((f[j-1], f[(j+1) % len(f)], fi))
    stars = []
    for center, rows in sorted(incident.items()):
        if len(rows) != 4:
            continue
        link = {}
        for a, b, fi in rows:
            link.setdefault(a, []).append((b, fi))
            link.setdefault(b, []).append((a, fi))
        if len(link) != 4 or center in link or any(len(q) != 2 for q in link.values()):
            continue
        rays, ids, previous = [min(link)], [], None
        valid = True
        for k in range(4):
            options = [(b, fi) for b, fi in link[rays[-1]] if b != previous]
            if not options:
                valid = False
                break
            b, fi = min(options)
            ids.append(fi)
            previous = rays[-1]
            if k < 3:
                rays.append(b)
            elif b != rays[0]:
                valid = False
        if not valid or len(set(rays)) != 4 or len(set(ids)) != 4:
            continue
        sizes = [len(faces[i]) for i in ids]
        if sizes[:2] != sizes[2:] or sizes[0]*sizes[1] == 2*(sizes[0]+sizes[1]):
            continue
        if any(set(faces[ids[i]]) & set(faces[ids[i+2]]) != {center} for i in range(2)):
            continue
        stars.append(dict(center=center, rays=rays, faces=ids, sizes=sizes))
    return stars


def orient(faces, center, given_faces, known):
    """Bind two fully known adjacent panels to ordered rays a,b,c,d."""
    if type(center) is not int:
        raise ValueError('Normalized center required')
    known = set(known)
    if len(given_faces) != 2 or any(type(i) is not int for i in given_faces):
        return None
    given = set(given_faces)
    if len(given) != 2 or center not in known:
        return None
    star = next((s for s in detect(faces) if s['center'] == center), None)
    if star is None:
        return None
    j = next((j for j in range(4)
              if {star['faces'][j], star['faces'][(j+1) % 4]} == given), None)
    if j is None or any(not set(faces[fi]) <= known for fi in given):
        return None
    rays = [star['rays'][(j+k) % 4] for k in range(4)]
    ids = [star['faces'][(j+k) % 4] for k in range(4)]
    return dict(schema=SCHEMA, center=center, rays=rays, faces=ids,
                sizes=[len(faces[i]) for i in ids], given_faces=ids[:2],
                faces_sha256=sha256(json.dumps(faces, separators=(',', ':')).encode()).hexdigest())


def prepare(faces, center, given_faces, known, *, chord, scalar_type, sign,
            sqrt, check_deadline=None):
    """Prepare exact constants using the selected caller's squared-chord API.

    chord(n,2) must be the original regular n-gon's squared chord. Exact scalar
    implementation/source selection is the caller's binding obligation. Unknown
    signs or unsupported incidence return None; errors/timeouts propagate.
    """
    if check_deadline is not None:
        check_deadline()
    if scalar_type in (int, bool, float, complex):
        raise TypeError('Selected exact field scalar required')
    witness = orient(faces, center, given_faces, known)
    if witness is None:
        return None
    one, two = scalar_type(1), scalar_type(2)
    cosines = []
    for n in witness['sizes'][:2]:
        value = chord(n, 2)
        if type(value) is not scalar_type:
            raise TypeError('Foreign or inexact chord scalar')
        cosines.append(one-value/two)
    a, b = cosines

    def sg(x):
        if check_deadline is not None:
            check_deadline()
        answer = sign(x)
        if answer is not None and (type(answer) is not int or answer not in (-1, 0, 1)):
            raise ValueError('Invalid exact sign result')
        return answer

    def positive(x):
        return sg(x) == 1

    aa, bb = one-a*a, one-b*b
    if not positive(aa) or not positive(bb):
        return None
    swing = sqrt(aa*bb)
    if type(swing) is not scalar_type:
        raise TypeError('Foreign square-root scalar')
    if not positive(swing) or sg(swing*swing-aa*bb) != 0:
        return None
    lower, upper = two+two*(a*b-swing), two+two*(a*b+swing)
    if not positive(lower):
        return None
    if check_deadline is not None:
        check_deadline()
    return dict(witness=witness, numerator=two*(a+b),
                denominator_lower=lower, denominator_upper=upper)


def evaluate(points, prepared, *, intersect, restrict, positive,
             square=lambda x: x*x, check_deadline=None):
    """Return point/excluded/pending using exact or outward caller operations.

    Convert the three prepared constants into the evaluation scalar once.
    intersect(x,y) and restrict(x,lo,hi) return None ONLY for proved disjointness;
    positive(x) is True ONLY when its entire represented range is positive.
    square must be an outward square for interval scalars. A timeout/error
    propagates: the caller retains the complete incoming branch.
    """
    if check_deadline is not None:
        check_deadline()
    witness = prepared['witness']
    if witness['schema'] != SCHEMA:
        raise ValueError('Changed contact schema')
    center = witness['center']
    a, b, c, target = witness['rays']
    if len({center, a, b, c, target}) != 5 or not {center, a, b, c} <= points.keys():
        raise ValueError('Invalid contact point association')
    o = points[center]
    if any(len(points[v]) != 3 for v in (center, a, b, c)):
        raise ValueError('Three-dimensional coordinates required')
    u, v, w = [tuple(x-y for x, y in zip(points[k], o)) for k in (a, b, c)]
    axis = tuple(x+y for x, y in zip(u, w))
    den = intersect(sum(square(x) for x in axis), 2+2*sum(x*y for x, y in zip(u, w)))
    if den is not None:
        den = restrict(den, prepared['denominator_lower'], prepared['denominator_upper'])
    if den is None:
        return dict(status='excluded', reason='Inconsistent original contact metric', target=target)
    if not positive(den):
        return dict(status='pending', reason='Unresolved positive contact denominator', target=target)
    scale = prepared['numerator']/den
    point = tuple(x+scale*y-z for x, y, z in zip(o, axis, v))
    if check_deadline is not None:
        check_deadline()
    return dict(status='point', target=target, point=point)
