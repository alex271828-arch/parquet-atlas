"""Exact infeasibility and strict visibility, with conservative unknowns."""
import numpy as np
from scipy.optimize import linprog
import sympy as S
from . import geometry
from .caching import BoundedCache
from .arithmetic import Undecided, encode_points, encode_scalar


_exact_contact_cache = BoundedCache(4096)


def exact_contact(points, fa, fb, arithmetic):
    """Exact intersection of two ordinary convex polygonal faces.

    The caller has established planarity, convex regularity and exact vertex
    identities. Coplanar faces are clipped by exact closed halfplanes; other
    faces are clipped onto their common plane-intersection line. A proper
    intersection is precisely empty, a prescribed vertex, or a subset of a
    common edge. Nonprescribed boundary contact is excluded as well as area
    overlap. No assertion of equality comes from an interval containing zero.
    """
    a = arithmetic
    fa,fb = tuple(fa),tuple(fb)
    key = (fa,fb,tuple((v,tuple(points[v])) for v in sorted(set(fa)|set(fb))))
    if key in _exact_contact_cache:
        return _exact_contact_cache[key]
    pa,pb = [points[v] for v in fa],[points[v] for v in fb]
    na = a.cross(a.sub(pa[1],pa[0]),a.sub(pa[2],pa[0]))
    nb = a.cross(a.sub(pb[1],pb[0]),a.sub(pb[2],pb[0]))

    def same(p,q):
        return all(a.equal(x,y) for x,y in zip(p,q))

    def tidy(poly):
        answer = []
        for p in poly:
            if not any(same(p,q) for q in answer):
                answer.append(p)
        return answer

    def interpolate(p,q,t):
        return tuple(a.simplify(x+t*(y-x)) for x,y in zip(p,q))

    def section(poly,normal,origin):
        signed = [a.dot(normal,a.sub(p,origin)) for p in poly]
        signs = [a.sign(x) for x in signed]
        answer = [p for p,s in zip(poly,signs) if s == 0]
        for i,p in enumerate(poly):
            j = (i+1)%len(poly)
            if signs[i]*signs[j] < 0:
                answer.append(interpolate(p,poly[j],a.simplify(signed[i]/(signed[i]-signed[j]))))
        return tidy(answer)

    def clip(poly,normal,origin):
        if not poly:
            return []
        signed = [a.dot(normal,a.sub(p,origin)) for p in poly]
        signs = [a.sign(x) for x in signed]
        result = []
        for i,p in enumerate(poly):
            j = (i+1)%len(poly)
            if signs[i] >= 0:
                result.append(p)
            if signs[i]*signs[j] < 0:
                result.append(interpolate(p,poly[j],a.simplify(signed[i]/(signed[i]-signed[j]))))
        return tidy(result)

    direction = a.cross(na,nb)
    parallel = all(a.equal(x,0) for x in direction)
    if parallel:
        if not a.equal(a.dot(na,a.sub(pb[0],pa[0])),0):
            result = dict(status='proper',construction='exactly distinct parallel face planes',
                          intersection_dimension=-1)
            _exact_contact_cache[key] = result
            return result
        intersection = list(pa)
        for i,p in enumerate(pb):
            inward = a.cross(nb,a.sub(pb[(i+1)%len(pb)],p))
            intersection = clip(intersection,inward,p)
            if not intersection:
                break
        method = 'exact coplanar closed-halfplane clipping'
    else:
        sa,sb = section(pa,nb,pb[0]),section(pb,na,pa[0])
        if not sa or not sb:
            intersection = []
        else:
            coordinate = next(k for k,x in enumerate(direction) if not a.equal(x,0))
            def extremes(poly):
                lo = hi = poly[0]
                for p in poly[1:]:
                    if a.sign(p[coordinate]-lo[coordinate]) < 0:
                        lo = p
                    if a.sign(p[coordinate]-hi[coordinate]) > 0:
                        hi = p
                return lo,hi
            la,ha = extremes(sa)
            lb,hb = extremes(sb)
            lo = la if a.sign(la[coordinate]-lb[coordinate]) >= 0 else lb
            hi = ha if a.sign(ha[coordinate]-hb[coordinate]) <= 0 else hb
            compare = a.sign(hi[coordinate]-lo[coordinate])
            intersection = [] if compare < 0 else [lo] if compare == 0 else [lo,hi]
        method = 'exact clipping to the two face planes and interval intersection'
    intersection = tidy(intersection)
    if not intersection:
        result = dict(status='proper',construction=method,intersection_dimension=-1)
        _exact_contact_cache[key] = result
        return result

    common = sorted(set(fa)&set(fb))
    ea = {tuple(sorted((u,v))) for u,v in zip(fa,fa[1:]+fa[:1])}
    eb = {tuple(sorted((u,v))) for u,v in zip(fb,fb[1:]+fb[:1])}
    shared_edges = sorted(ea&eb)

    def on_segment(p,u,v):
        e = a.sub(v,u)
        d = a.sub(p,u)
        if any(not a.equal(x,0) for x in a.cross(e,d)):
            return False
        return a.sign(a.dot(d,e)) >= 0 and a.sign(a.dot(d,e)-a.dot(e,e)) <= 0

    def allowed_point(p):
        return any(same(p,points[v]) for v in common) or any(
            on_segment(p,points[u],points[v]) for u,v in shared_edges)

    dimension = 0
    if len(intersection) > 1:
        dimension = 1
        line = a.sub(intersection[1],intersection[0])
        if any(any(not a.equal(x,0) for x in a.cross(line,a.sub(p,intersection[0])))
               for p in intersection[2:]):
            dimension = 2
    if dimension == 0 and allowed_point(intersection[0]):
        result = dict(status='proper',construction=method,intersection_dimension=0,
                      prescribed_common_vertices=common)
    elif dimension == 1 and any(all(on_segment(p,points[u],points[v]) for p in intersection)
                                for u,v in shared_edges):
        result = dict(status='proper',construction=method,intersection_dimension=1,
                      prescribed_common_edges=shared_edges)
    else:
        witness = next((p for p in intersection if not allowed_point(p)),None)
        if witness is None:
            # Positive-area intersection has a relative-interior centroid.
            # For a nonprescribed segment, regular convex face boundaries
            # cannot cover that segment by several different collinear edges.
            if dimension == 2:
                witness = tuple(a.simplify(sum(p[k] for p in intersection)/len(intersection)) for k in range(3))
            else:
                for denominator in range(2,len(common)+2*len(shared_edges)+4):
                    for numerator in range(1,denominator):
                        candidate = interpolate(intersection[0],intersection[-1],S.Rational(numerator,denominator))
                        if not allowed_point(candidate):
                            witness = candidate
                            break
                    if witness is not None:
                        break
        if witness is None or allowed_point(witness):
            raise Undecided('Exact intersection found but no nonprescribed contact witness isolated')
        # Establish point membership independently from the clipping history.
        for poly,normal in [(pa,na),(pb,nb)]:
            if not a.equal(a.dot(normal,a.sub(witness,poly[0])),0) or not all(
                    a.sign(a.dot(a.cross(normal,a.sub(poly[(i+1)%len(poly)],p)),
                                 a.sub(witness,p))) >= 0 for i,p in enumerate(poly)):
                raise Undecided('Exact contact witness membership not established')
        result = dict(status='excluded',reason='nonprescribed face intersection',
                      construction=method,intersection_dimension=dimension,
                      witness_exact=encode_points({0:witness}),
                      prescribed_common_vertices=common,prescribed_common_edges=shared_edges,
                      membership='Exact plane incidence and all closed polygon edge halfspaces',
                      nonprescribed='Witness belongs to neither a prescribed common vertex nor a common edge')
    _exact_contact_cache[key] = result
    return result


def _solve(rows, rhs, arithmetic):
    a = arithmetic
    matrix = [list(row)+[value] for row, value in zip(rows, rhs)]
    n = len(rows[0])
    pivots = []
    for column in range(n):
        selected = next((i for i in range(len(pivots),len(matrix))
                         if not a.equal(matrix[i][column], 0)), None)
        if selected is None:
            continue
        row = len(pivots)
        matrix[row], matrix[selected] = matrix[selected], matrix[row]
        z = matrix[row][column]
        matrix[row] = [a.simplify(x/z) for x in matrix[row]]
        for i in range(len(matrix)):
            if i != row:
                z = matrix[i][column]
                matrix[i] = [a.simplify(x-z*y) for x,y in zip(matrix[i],matrix[row])]
        pivots.append(column)
    if len(pivots) != n:
        return None
    if any(all(a.equal(x,0) for x in row[:-1]) and not a.equal(row[-1],0) for row in matrix):
        return None
    result = [S.Integer(0)]*n
    for i,j in enumerate(pivots):
        result[j] = matrix[i][-1]
    return result


def infeasible_halfspaces(points, faces, ids, arithmetic):
    a = arithmetic
    normals = [a.cross(a.sub(points[faces[i][1]],points[faces[i][0]]),
                       a.sub(points[faces[i][2]],points[faces[i][0]])) for i in ids]
    offsets = [a.dot(n,points[faces[i][0]]) for i,n in zip(ids,normals)]
    certificates = []
    for orientation in [-1,1]:
        ns = [tuple(orientation*x for x in n) for n in normals]
        bs = [orientation*x for x in offsets]
        eq = np.array([[float(a.ball(n[k]).mid()) for n in ns] for k in range(3)]
                      + [[1.]*len(ids)])
        costs = -np.array([float(a.ball(x).mid()) for x in bs])
        proposal = linprog(costs,A_eq=eq,b_eq=[0.,0.,0.,1.],
                           bounds=[(0.,None)]*len(ids),method='highs')
        if not proposal.success or not proposal.fun < 0:
            return None
        support = [i for i,x in enumerate(proposal.x) if x > 1e-9]
        if not support:
            return None
        weights = _solve([[ns[i][k] for i in support] for k in range(3)]
                         + [[S.Integer(1)]*len(support)],
                         [S.Integer(0)]*3+[S.Integer(1)],a)
        if weights is None or any(a.sign(w) < 0 for w in weights):
            return None
        if any(not a.equal(sum(w*ns[i][k] for i,w in zip(support,weights)),0) for k in range(3)):
            return None
        gap = a.simplify(sum(w*bs[i] for i,w in zip(support,weights)))
        if a.sign(gap) <= 0:
            return None
        certificates.append(dict(orientation=orientation,
            face_indices=[ids[i] for i in support], weights_exact=[encode_scalar(w) for w in weights],
            weighted_normal_exact=['0']*3, positive_offset_exact=encode_scalar(gap)))
    return dict(status='excluded',reason='no weak visibility kernel in either orientation',
                certificates=certificates)


def certify_embedding(points, faces, ids, arithmetic):
    """Check proper embedding without attempting a star-centre search.

    ``certified`` concerns this requested check only. In particular the
    returned certificate does not claim ``all_patch_points_visible``.
    """
    balls = arithmetic.points_ball(points)

    def contact(fa, fb):
        try:
            return exact_contact(points, fa, fb, arithmetic)
        except Undecided as error:
            return dict(status='unresolved', reason=str(error))

    result = geometry.certify_embedding(balls, faces, ids, exact_contact=contact)
    if result['status'] != 'unresolved':
        return result
    # Overlapping coordinate enclosures alone cannot establish a collision.
    # Conversely, an exact nonzero coordinate difference establishes distinct
    # vertices even when this initial interval precision was insufficient.
    exact_distinctions = []
    for u, v in result.get('unresolved_vertex_pairs', []):
        try:
            identical = all(arithmetic.equal(x, y) for x, y in zip(points[u], points[v]))
        except Undecided as error:
            return dict(result, reason='Exact vertex distinction unresolved: ' + str(error))
        if identical:
            return dict(status='excluded', reason='distinct combinatorial vertices coincide',
                        vertices=[u, v], check_scope='embedding')
        exact_distinctions.append([u, v])
    if result.get('unresolved_face_pairs'):
        return dict(result, unresolved_vertex_pairs=[], exact_vertex_distinctions=exact_distinctions)
    return dict(status='certified', proper_embedding=True, vertices_distinct=True,
                distinct_vertex_pairs=len(points) * (len(points) - 1) // 2,
                contact_pair_count=result['certified_contact_count'],
                contact_certificates=result['contact_certificates'],
                exact_vertex_distinctions=exact_distinctions, check_scope='embedding')


def certify_closed(points, faces, arithmetic, progress=None):
    """Certify a closed body's embedding and exact strict star kernel.

    Face metrics/convexity are the caller's responsibility, as for the other
    geometry APIs. Closed coherent spherical topology is checked here before
    the closed-body kernel theorem is applied. No radial-pair search is used.
    """
    from .congruence import topology_certificate
    from .kernel import certify_closed_kernel

    topology = topology_certificate(faces)
    embedding = certify_embedding(points, faces, range(len(faces)), arithmetic)
    if embedding['status'] != 'certified':
        return embedding
    kernel = certify_closed_kernel(points, faces, arithmetic, progress=progress)
    result = dict(embedding)
    result.update(kernel)
    result.update(topology=topology, check_scope='closed_srp_geometry')
    return result


def certify(points, faces, ids, arithmetic, proposed_center=None):
    """Legacy explicit request for open-patch embedding AND visibility."""
    balls = arithmetic.points_ball(points)
    def contact(fa,fb):
        try:
            return exact_contact(points,fa,fb,arithmetic)
        except Undecided as error:
            return dict(status='unresolved',reason=str(error))
    result = geometry.certify(balls,faces,ids,proposed_center=proposed_center,exact_contact=contact)
    if result['status'] != 'unresolved':
        return result
    for u,v in result.get('unresolved_vertex_pairs',[]):
        if all(arithmetic.equal(x,y) for x,y in zip(points[u],points[v])):
            return dict(status='excluded',reason='distinct combinatorial vertices coincide',vertices=[u,v])
    if result.get('reason') == 'common visibility centre unresolved':
        exclusion = infeasible_halfspaces(points,faces,ids,arithmetic)
        if exclusion is not None:
            return exclusion
    return result


def compact(certificate):
    """Retain decisions and witnesses without repeating every successful pair."""
    return {k:v for k,v in certificate.items()
            if k not in ('contact_certificates','radial_certificates','strict_face_slacks')}
