"""Rigorous contact and visibility certificates for a finite regular-face patch.

Input coordinates are outward Arb enclosures of exact coordinates. The caller
must establish exact face metrics, planarity and shared-vertex identities.
Floating linear programming only proposes rational witnesses. All acceptance
decisions use strict outward interval inequalities; failure is unresolved.
No whole-body coordinates or Atlas data are read.
"""
from itertools import combinations
from fractions import Fraction
from functools import wraps

from .caching import BoundedCache

import numpy as np
from scipy.optimize import linprog
from flint import arb

def dot(a,b):return sum((x*y for x,y in zip(a,b)),arb(0))

def sub(a,b):return [x-y for x,y in zip(a,b)]

def cross(a,b):return [a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]]

def norm(a):return dot(a,a)

def show(x):return x.str(60)

def rat_float(x):return str(Fraction(float(x)).limit_denominator(10**9))

def rat(s):
    q=Fraction(s);return arb(q.numerator)/q.denominator

def _optional_proposal(function):
    """Numeric proposal failure must reach the exact geometric fallback."""
    @wraps(function)
    def wrapped(*args, **kwargs):
        try:
            return function(*args, **kwargs)
        except (ValueError, OverflowError, FloatingPointError, ZeroDivisionError):
            return None
    return wrapped


@_optional_proposal
def separator(p,fa,fb):
    common=sorted(set(fa)&set(fb));mid={v:np.array([float(x.mid()) for x in p[v]]) for v in set(fa+fb)};eq=None
    if common:
        origin=mid[common[0]];rows=[-(mid[v]-origin) for v in fa if v not in common]+[mid[v]-origin for v in fb if v not in common];dim=3
        if len(common)==2:
            assert all(any(set((f[j],f[(j+1)%len(f)]))==set(common) for j in range(len(f))) for f in [fa,fb]);eq=np.array([mid[common[1]]-origin])
    else:rows=[np.r_[-mid[v],1.] for v in fa]+[np.r_[mid[v],-1.] for v in fb];dim=4
    proposal=linprog(np.zeros(dim),A_ub=np.array(rows),b_ub=-np.ones(len(rows)),A_eq=eq,b_eq=None if eq is None else [0.],bounds=[(None,None)]*dim,method='highs')
    if not proposal.success:return None
    if len(common)==2:
        e=mid[common[1]]-mid[common[0]];r=np.cross(proposal.x[:3],e)/np.dot(e,e);numbers=[rat_float(x) for x in r]
        normal=cross(sub(p[common[1]],p[common[0]]),[rat(x) for x in numbers]);construction='common_edge cross rational_vector'
    else:numbers=[rat_float(x) for x in proposal.x[:3]];normal=[rat(x) for x in numbers];construction='rational_normal'
    if common:offset=dot(normal,p[common[0]]);offset_record=None
    else:offset_record=rat_float(proposal.x[3]);offset=rat(offset_record)
    margins=[dot(normal,p[v])-offset for v in fa if v not in common]+[offset-dot(normal,p[v]) for v in fb if v not in common]
    if not all(x>0 for x in margins):return None
    return dict(common=common,construction=construction,rational_vector=numbers,rational_offset=offset_record,strict_slacks=list(map(show,margins)))

def interior_intersection(p,fa,fb):
    common=sorted(set(fa)&set(fb))
    if len(common)!=1:return None
    origin=p[common[0]];na=cross(sub(p[fa[1]],p[fa[0]]),sub(p[fa[2]],p[fa[0]]));nb=cross(sub(p[fb[1]],p[fb[0]]),sub(p[fb[2]],p[fb[0]]));direction=cross(na,nb)
    if not norm(direction)>0:return None
    for sign in [-1,1]:
      for denominator in [4,16,64,256,1024]:
        factor=Fraction(sign,denominator);x=[a+rat(str(factor))*v for a,v in zip(origin,direction)];margins=[]
        for f,n in [(fa,na),(fb,nb)]:
          for k,v in enumerate(f):margins.append(dot(cross(n,sub(p[f[(k+1)%len(f)]],p[v])),sub(x,p[v])))
        if all(v>0 for v in margins):return dict(common_vertex=common[0],point_construction='shared_vertex + rational_factor * cross(normal_face_a, normal_face_b)',rational_factor=str(factor),plane_incidence='exact cross-product identities',direction_norm2=show(norm(direction)),point_enclosures=list(map(show,x)),relative_interior_strict_slacks=list(map(show,margins)))
    return None

_contact_cache = BoundedCache(8192)
_radial_cache = BoundedCache(4096)


@_optional_proposal
def generic_interior_intersection(points, fa, fb):
    """Positive crossing witness on the exact line of two nonparallel planes.

    Works without a shared vertex. Coplanar/uncertain cases remain unresolved.
    The point's plane incidences follow from algebraic cross-product identities,
    not from intervals containing zero.
    """
    na = cross(sub(points[fa[1]], points[fa[0]]), sub(points[fa[2]], points[fa[0]]))
    nb = cross(sub(points[fb[1]], points[fb[0]]), sub(points[fb[2]], points[fb[0]]))
    direction = cross(na, nb)
    den = norm(direction)
    if not den > 0:
        return None
    da, db = dot(na, points[fa[0]]), dot(nb, points[fb[0]])
    ca, cb = cross(nb, direction), cross(direction, na)
    origin = [(da*a + db*b)/den for a, b in zip(ca, cb)]
    constraints = []
    for f, n in [(fa, na), (fb, nb)]:
        for k, v in enumerate(f):
            edge_normal = cross(n, sub(points[f[(k+1) % len(f)]], points[v]))
            constraints.append((dot(edge_normal, direction),
                                dot(edge_normal, sub(origin, points[v]))))
    rows = [[-float(a.mid()), 1.] for a, b in constraints]
    bounds = [float(b.mid()) for a, b in constraints]
    proposal = linprog([0., -1.], A_ub=np.array(rows), b_ub=np.array(bounds),
                       bounds=[(None, None), (0., 1.)], method='highs')
    if not proposal.success or not proposal.x[1] > 0:
        return None
    factor = rat_float(proposal.x[0])
    x = [o + rat(factor)*d for o, d in zip(origin, direction)]
    margins = []
    for f, n in [(fa, na), (fb, nb)]:
        for k, v in enumerate(f):
            margins.append(dot(cross(n, sub(points[f[(k+1) % len(f)]], points[v])),
                               sub(x, points[v])))
    if not all(m > 0 for m in margins):
        return None
    return dict(point_construction='plane-line origin plus rational multiple of cross(normal_a,normal_b)',
                plane_line_origin='(offset_a*cross(normal_b,direction)+offset_b*cross(direction,normal_a))/norm(direction)',
                rational_factor=factor,
                plane_incidence='exact cross-product and scalar-triple-product identities',
                direction_norm2=show(den), point_enclosures=list(map(show, x)),
                relative_interior_strict_slacks=list(map(show, margins)))


def _key(points, fa, fb, center=None):
    # Exact dyadic midpoint and radius, not rounded display strings.
    # A cached strict certificate remains valid for every exact point inside
    # these same enclosures. Exact shared incidence is guaranteed by the caller.
    p = tuple((v, tuple((str(x.mid().fmpq()), str(x.rad().fmpq()))
                        for x in points[v])) for v in sorted(set(fa + fb)))
    return (tuple(fa), tuple(fb), p,
            None if center is None else tuple(center))


@_optional_proposal
def radial_separator(points, center, fa, fb):
    """Separate the two cones of face rays except their prescribed common rays.

    Incidence with common rays is exact by cross-product identities, including
    when the rays have irrational coordinates. None means unresolved only.
    """
    common = sorted(set(fa) & set(fb))
    vectors = {v: sub(points[v], center) for v in set(fa + fb)}
    if len(common) == 2:
        normal = cross(vectors[common[0]], vectors[common[1]])
        sample = next(v for v in fa if v not in common)
        sign = 1
        if dot(normal, vectors[sample]) < 0:
            normal = [-x for x in normal]
            sign = -1
        numbers = None
        construction = 'orientation * cross(common_ray_1, common_ray_2)'
    else:
        if len(common) > 2:
            return None
        mids = {v: np.array([float(z.mid()) for z in vec])
                for v, vec in vectors.items()}
        rows = [-mids[v] for v in fa if v not in common]
        rows += [mids[v] for v in fb if v not in common]
        eq = [mids[v] for v in common]
        proposal = linprog(np.zeros(3), A_ub=np.array(rows), b_ub=-np.ones(len(rows)),
                           A_eq=np.array(eq) if eq else None,
                           b_eq=np.zeros(len(eq)) if eq else None,
                           bounds=[(None, None)] * 3, method='highs')
        if not proposal.success:
            return None
        if len(common) == 1:
            e = mids[common[0]]
            if np.dot(e, e) == 0:
                return None
            r = np.cross(proposal.x, e) / np.dot(e, e)
            numbers = [rat_float(x) for x in r]
            normal = cross(vectors[common[0]], list(map(rat, numbers)))
            construction = 'cross(common_ray, rational_vector)'
        else:
            numbers = [rat_float(x) for x in proposal.x]
            normal = list(map(rat, numbers))
            construction = 'rational_vector'
        sign = 1
    slacks = [dot(normal, vectors[v]) for v in fa if v not in common]
    slacks += [-dot(normal, vectors[v]) for v in fb if v not in common]
    if not all(s > 0 for s in slacks):
        return None
    return dict(common_vertices=common, construction=construction,
                orientation=sign, rational_vector=numbers,
                strict_slacks=list(map(show, slacks)))


def _centre_proposals(points, target, ids, proposed_center, preferred_orientation):
    """Yield rational centres; no bbox assumption for an open fragment.

    A strict face-halfspace point need not see the entire open patch. If the
    first LP point fails radial separation, explore other strict points by
    optimizing coordinate directions over expanding boxes about that point.
    The boxes bound this proposal heuristic only: exhaustion never proves
    impossibility, and acceptance still requires every strict Arb inequality.
    """
    signs = [preferred_orientation, -preferred_orientation]
    feasible_regions = []
    if proposed_center is not None:
        for sign in signs:
            yield tuple(str(x) for x in proposed_center), sign, 'inherited proposal'
    for sign in signs:
        normals = []
        offsets = []
        for i in ids:
            f = target[i]
            n = cross(sub(points[f[1]], points[f[0]]), sub(points[f[2]], points[f[0]]))
            nm = np.array([float(x.mid()) for x in n])
            length = np.linalg.norm(nm)
            if not length > 0:
                return
            nm *= sign / length
            p = np.array([float(x.mid()) for x in points[f[0]]])
            normals.append(nm)
            offsets.append(float(np.dot(nm, p)))
        # Maximise a common slack, with a harmless upper cap on that slack.
        # Coordinates of the centre remain unrestricted, also for open patches.
        rows = np.c_[-np.array(normals), np.ones(len(ids))]
        proposal = linprog([0., 0., 0., -1.], A_ub=rows,
                           b_ub=-np.array(offsets),
                           bounds=[(None, None)] * 3 + [(0., 1.)], method='highs')
        if proposal.success and proposal.x[3] > 0:
            yield tuple(rat_float(x) for x in proposal.x[:3]), sign, 'rationalized LP proposal'
            feasible_regions.append((np.array(normals), np.array(offsets),
                                     proposal.x[:3], float(proposal.x[3]), sign))
    if not feasible_regions:
        return
    cloud = np.array([[float(x.mid()) for x in points[v]] for v in sorted(points)])
    # Face edges have unit length, so this is also well scaled for a tiny
    # fragment; larger patches determine their own characteristic length.
    diameter = max(float(np.linalg.norm(np.ptp(cloud, axis=0))), 1.)
    directions = [sg*np.eye(3)[k] for k in range(3) for sg in (-1., 1.)]
    # The bounded, deterministic exploration is deliberately a heuristic.
    # Its failure remains unresolved; open fragments may need distant centres.
    for scale in (1., 2., 4., 8.):
        for normals, offsets, base, margin, sign in feasible_regions:
            radius = scale*diameter
            bounds = [(float(x-radius), float(x+radius)) for x in base]
            for fraction in (.5, .125):
                floor = margin*fraction
                for direction in directions:
                    proposal = linprog(direction, A_ub=-normals,
                                       b_ub=-offsets-floor,
                                       bounds=bounds, method='highs')
                    if proposal.success:
                        yield tuple(rat_float(x) for x in proposal.x), sign, \
                              'directional LP in expanding proposal box'


def certify_embedding(points, target, ids, exact_contact=None):
    """Certify only vertex distinction and proper intersections of faces.

    The input encloses exact convex planar faces whose metrics and shared
    labels have already been established. No centre is proposed and no
    star-shapedness decision is made, even for a closed selected face set.
    """
    ids = list(ids)
    expected_vertices = {v for i in ids for v in target[i]}
    assert set(points) == expected_vertices
    unresolved_vertices = []
    for a, b in combinations(sorted(points), 2):
        if not norm(sub(points[a], points[b])) > 0:
            unresolved_vertices.append([a, b])
    contacts = []
    unresolved_contacts = []
    for i, j in combinations(ids, 2):
        fa, fb = target[i], target[j]
        key = _key(points, fa, fb)
        cert = _contact_cache.get(key)
        if cert is None:
            cert = separator(points, fa, fb)
            if cert is not None:
                _contact_cache[key] = cert
        if cert is not None:
            contacts.append(dict(face_indices_zero_based=[i, j], **cert))
            continue
        witness = interior_intersection(points, fa, fb)
        if witness is None:
            witness = generic_interior_intersection(points, fa, fb)
        if witness is not None:
            return dict(status='excluded', reason='strict face-interior crossing',
                        face_indices_zero_based=[i, j], crossing_witness=witness)
        unresolved_contacts.append([i, j])
    # Complete the cheap scan before exact algebra: another face pair can
    # strictly exclude this whole patch while an earlier pair needs an
    # expensive algebraic equality. Only surviving patches pay that cost.
    if exact_contact is not None and unresolved_contacts:
        pending_contacts = unresolved_contacts
        unresolved_contacts = []
        for i, j in pending_contacts:
            fa, fb = target[i], target[j]
            exact = exact_contact(fa, fb)
            if exact['status'] == 'excluded':
                return dict(status='excluded', reason=exact['reason'],
                            face_indices_zero_based=[i, j], contact_witness=exact)
            if exact['status'] == 'proper':
                # This certificate can depend on exact equalities. It must
                # not enter the interval-enclosure cache used by separator.
                contacts.append(dict(face_indices_zero_based=[i,j], **exact))
                continue
            unresolved_contacts.append([i, j])
    if unresolved_vertices or unresolved_contacts:
        return dict(status='unresolved', reason='contact or vertex distinction unresolved',
                    unresolved_vertex_pairs=unresolved_vertices,
                    unresolved_face_pairs=unresolved_contacts,
                    certified_contact_count=len(contacts),
                    contact_certificates=contacts,
                    check_scope='embedding')
    return dict(status='certified', proper_embedding=True, vertices_distinct=True,
                distinct_vertex_pairs=len(points) * (len(points) - 1) // 2,
                contact_pair_count=len(contacts), contact_certificates=contacts,
                check_scope='embedding')


def certify(points, target, ids, proposed_center=('1/2', '3/10', '3/2'),
            preferred_orientation=-1, exact_contact=None):
    """Legacy open-patch embedding and visibility certification.

    Version 5 growth calls certify_embedding instead. This retained API still
    tries centre proposals and strict radial separation for callers which
    explicitly request an open-patch visibility certificate.
    """
    ids = list(ids)
    assert preferred_orientation in (-1, 1)
    embedding = certify_embedding(points, target, ids, exact_contact=exact_contact)
    if embedding['status'] != 'certified':
        return embedding
    contacts = embedding['contact_certificates']
    tried = set()
    failures = []
    for strings, sign, method in _centre_proposals(points, target, ids, proposed_center,
                                                  preferred_orientation):
        if (strings, sign) in tried:
            continue
        tried.add((strings, sign))
        centre = list(map(rat, strings))
        slacks = []
        for i in ids:
            f = target[i]
            n = cross(sub(points[f[1]], points[f[0]]), sub(points[f[2]], points[f[0]]))
            slack = sign * dot(n, sub(centre, points[f[0]]))
            if not slack > 0:
                break
            slacks.append(dict(face_index_zero_based=i, strict_slack=show(slack)))
        if len(slacks) != len(ids):
            failures.append(dict(center_rational=strings, orientation=sign,
                                 reason='strict face halfspace unresolved'))
            continue
        radial = []
        for i, j in combinations(ids, 2):
            fa, fb = target[i], target[j]
            key = _key(points, fa, fb, strings)
            cert = _radial_cache.get(key)
            if cert is None:
                cert = radial_separator(points, centre, fa, fb)
                if cert is not None:
                    _radial_cache[key] = cert
            if cert is None:
                failures.append(dict(center_rational=strings, orientation=sign,
                                     reason='radial separation unresolved',
                                     face_indices_zero_based=[i, j]))
                break
            radial.append(dict(face_indices_zero_based=[i, j], **cert))
        if len(radial) == len(ids) * (len(ids) - 1) // 2:
            return dict(status='certified', proper_embedding=True, vertices_distinct=True,
                        all_patch_points_visible=True, center_rational=list(strings),
                        orientation=sign, center_proposal=method,
                        distinct_vertex_pairs=len(points) * (len(points) - 1) // 2,
                        contact_pair_count=len(contacts), radial_pair_count=len(radial),
                        strict_face_slacks=slacks, contact_certificates=contacts,
                        radial_certificates=radial)
    return dict(status='unresolved', reason='common visibility centre unresolved',
                proper_embedding=True, vertices_distinct=True,
                contact_pair_count=len(contacts), center_attempts=failures)
