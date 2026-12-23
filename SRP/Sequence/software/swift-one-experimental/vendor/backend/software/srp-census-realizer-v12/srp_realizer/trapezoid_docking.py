"""Complete docking of two matching unit isosceles trapezoid interfaces.

This is a metric pattern, independent of face labels or polygon types. In a
fixed orthonormal chart let A=(-1/2,0,0), B=(1/2,0,0), C=(-L/2,h,0),
D=(L/2,h,0), with 0<k<1, k!=1/2, h^2=1-k^2 and L=1+2k. The moving
interface U,V,W,X has UV=UW=1, (V-U).(W-U)=-k and X=W+L(V-U).
The seven prescribed unit joins are AU, BU, AV, CV, BW, DW, CX.

Coverage proof. U=(0,y,z), y^2+z^2=3/4. Put Q=(-W_x,W_y,W_z).
V and Q are intersections of the unit spheres around A,C,U. Their centers
are noncollinear since k!=1/2. Either Q=V or they are the two distinct
intersections. In the first case V_x^2=K=(1+k)/2 and
-k*V_x+h*V_y=K; U is then a line/circle intersection. That line cannot
vanish since K!=k^2 for 0<k<1. In the second case t=(U-A).(C-A)
satisfies 4*t^2+4*t+6*k-5=0, as follows from the rational identity

 V0_x^2+r^2-n_x^2-K =
 -(2*k+1)*(6*k+4*t^2+4*t-5)/(16*(t-1)*(t+1)).

Here V0 is the common sphere chord midpoint, n its half chord and -1<t<1.
Thus both cases are finite; zero square roots are retained. Finally CX=1
is exactly W_x+h*y=K. A proper orthonormal-frame map places the entire
moving rigid piece. Extra joins are checked separately. Unsupported metric
hypotheses return None, never emptiness.
"""
from collections import defaultdict
from fractions import Fraction

import sympy as S

from .arithmetic import ExactArithmetic, Undecided


def _equal_vectors(a, left, right):
    return all(a.equal(x, y) for x, y in zip(left, right))


def _three_spheres(centres, a):
    """Complete unit-sphere intersection, retaining a shared exact formula.

    Subtracting equal-radius equations fixes the two in-plane coordinates.
    The remaining normal coordinate has both square-root signs (one at zero).
    This is the same noncollinear constructor as the island implementation;
    it does not invoke general elimination or eager radical simplification.
    """
    p, q, r = centres
    u, v = a.sub(q, p), a.sub(r, p)
    uu, vv, uv = a.dot(u, u), a.dot(v, v), a.dot(u, v)
    determinant = a.linear_combination((uu, vv), (-1, a.multiply(uv, uv)))
    sign = a.sign(determinant)
    if sign == 0:
        return None
    if sign < 0:
        raise ArithmeticError('A Euclidean Gram determinant cannot be negative')
    hu, hv = a.divide(uu, 2), a.divide(vv, 2)
    alpha = a.divide(a.linear_combination((hu, vv), (-1, a.multiply(hv, uv))), determinant)
    beta = a.divide(a.linear_combination((hv, uu), (-1, a.multiply(hu, uv))), determinant)
    planar = tuple(a.linear_combination((alpha, x), (beta, y)) for x, y in zip(u, v))
    centre = tuple(a.linear_combination((1, x), (1, y)) for x, y in zip(p, planar))
    height_squared = a.divide(a.linear_combination((1, 1), (-1, a.dot(planar, planar))), determinant)
    sign = a.sign(height_squared)
    if sign < 0:
        return ()
    if sign == 0:
        return (centre,)
    normal = a.cross(u, v)
    height = a.simplify(S.Pow(a.simplify(height_squared), S.Rational(1, 2), evaluate=False))
    return tuple(tuple(a.linear_combination((1, x), (orientation, a.multiply(height, n)))
                       for x, n in zip(centre, normal)) for orientation in (1, -1))


def _paths(graph):
    """Alternating unit-join paths D,W,B,U,A,V,C,X; no label assumptions."""
    for start in sorted(v for v in graph if v[0] == 0):
        todo = [(start,)]
        while todo:
            path = todo.pop()
            if len(path) == 8:
                yield path
            else:
                todo.extend(path+(v,) for v in sorted(graph[path[-1]], reverse=True) if v not in path)


def recognize(fixed, moving, distances, arithmetic=None):
    a = arithmetic if arithmetic is not None else ExactArithmetic()
    if set(fixed) & set(moving):
        return None
    graph = defaultdict(set)
    unit = set()
    for u, v, squared in distances:
        if a.equal(squared, 1):
            graph[(0, u)].add((1, v))
            graph[(1, v)].add((0, u))
            unit.add((u, v))
    for count, path in enumerate(_paths(graph)):
        if count >= 4096:
            return None  # A proposal allowance, never an exclusion.
        d, w, b, u, aa, v, c, x = (node[1] for node in path)
        e = a.sub(fixed[b], fixed[aa])
        side = a.sub(fixed[c], fixed[aa])
        if not a.equal(a.dot(e, e), 1) or not a.equal(a.dot(side, side), 1):
            continue
        k = -a.dot(e, side)
        if a.sign(k) <= 0 or a.sign(1-k) <= 0 or a.equal(k, Fraction(1, 2)):
            continue
        length = 1+2*k
        if not _equal_vectors(a, fixed[d], tuple(fixed[c][j]+length*e[j] for j in range(3))):
            continue
        em = a.sub(moving[v], moving[u])
        sm = a.sub(moving[w], moving[u])
        if (not a.equal(a.dot(em, em), 1) or not a.equal(a.dot(sm, sm), 1)
                or not a.equal(a.dot(em, sm), -k)
                or not _equal_vectors(a, moving[x], tuple(moving[w][j]+length*em[j] for j in range(3)))):
            continue
        return dict(fixed_labels=(aa, b, c, d), moving_labels=(u, v, w, x), k=k,
                    primary_joins={(aa,u),(b,u),(aa,v),(c,v),(b,w),(d,w),(c,x)})
    return None


def _square_roots(a, square):
    sign = a.sign(square)
    if sign < 0:
        return ()
    if sign == 0:
        return (S.Integer(0),)
    root = a.simplify(S.Pow(a.simplify(square), S.Rational(1, 2), evaluate=False))
    return (-root, root)


def _anchors(a, k):
    half, quarter = S.sympify(Fraction(1, 2)), S.sympify(Fraction(1, 4))
    k = a.simplify(k)
    h = a.simplify(S.Pow(a.simplify(1-k*k), S.Rational(1, 2), evaluate=False))
    length, threshold = a.simplify(1+2*k), a.simplify((1+k)/2)
    aa, c = (-half,S.Integer(0),S.Integer(0)), (-length/2,h,S.Integer(0))
    poses = []

    def append(u, v, w, case):
        x = tuple(a.linear_combination((1, w[j]), (length, v[j]), (-length, u[j])) for j in range(3))
        if not a.equal(a.linear_combination((1, w[0]), (h, u[1])), threshold):
            return
        if any(all(_equal_vectors(a, new, old) for new, old in zip((u,v,w,x), pose['points']))
               for pose in poses):
            return
        poses.append(dict(case=case, points=(u,v,w,x)))

    # Q=V includes tangent sphere and line/circle intersections.
    for vx in _square_roots(a, threshold):
        vy = a.divide(a.linear_combination((1, threshold), (k, vx)), h)
        offset_x = a.linear_combination((1, vx), (1, half))
        for vz in _square_roots(a, a.linear_combination((1, 1),
                (-1, a.multiply(offset_x, offset_x)), (-1, a.multiply(vy, vy)))):
            v, w = (vx,vy,vz), (-vx,vy,vz)
            norm = a.dot((vy, vz), (vy, vz))
            if a.sign(norm) <= 0:
                raise ArithmeticError('Matched-trapezoid nonvanishing-line hypothesis failed')
            offset = a.linear_combination((1, quarter), (-half, vx))
            cy, cz = a.divide(a.multiply(offset, vy), norm), a.divide(a.multiply(offset, vz), norm)
            for shift in _square_roots(a, a.divide(a.linear_combination((3, quarter),
                    (-1, a.divide(a.multiply(offset, offset), norm))), norm)):
                append((S.Integer(0), a.linear_combination((1, cy), (-shift, vz)),
                        a.linear_combination((1, cz), (shift, vy))), v, w, 'coincident sphere points')
    # Q!=V contains only two distinct sphere intersections.
    for sign in (-1, 1):
        radical = a.simplify(S.Pow(a.simplify(6-6*k), S.Rational(1, 2), evaluate=False))
        t = a.linear_combination((-1, half), (sign*half, radical))
        if a.sign(t+1) <= 0 or a.sign(1-t) <= 0:
            continue
        y = a.divide(a.linear_combination((1, t), (half, k)), h)
        for z in _square_roots(a, a.linear_combination((3, quarter), (-1, a.multiply(y, y)))):
            u = (S.Integer(0),y,z)
            options = _three_spheres((aa,c,u), a)
            if options is None:
                raise ArithmeticError('Matched-trapezoid sphere centers unexpectedly became collinear')
            if len(options) != 2:
                continue  # Empty, or the tangent case already covered above.
            for index in (0,1):
                v, q = options[index], options[1-index]
                append(u,v,(-q[0],q[1],q[2]),'distinct sphere points')
    return poses


def try_pair(fixed_points, moving_points, distances, coincidences=(), *, arithmetic=None, progress=None):
    """Return a complete metric pose bank, or None if hypotheses are unsupported."""
    if coincidences:
        return None
    try:
        a = arithmetic if arithmetic is not None else ExactArithmetic()
        interface = recognize(fixed_points, moving_points, distances, a)
        if interface is None:
            return None
        fixed = {v: tuple(S.sympify(x) for x in xyz) for v, xyz in fixed_points.items()}
        moving = {v: tuple(S.sympify(x) for x in xyz) for v, xyz in moving_points.items()}
        k = S.sympify(interface['k'])
        k = a.simplify(k)
        h = a.simplify(S.Pow(a.simplify(1-k*k), S.Rational(1, 2), evaluate=False))
        aa,b,c,d = interface['fixed_labels']
        u,v,w,x = interface['moving_labels']
        e = a.sub(fixed[b],fixed[aa])
        mid = tuple((fixed[aa][j]+fixed[b][j])/2 for j in range(3))
        n = tuple(a.divide(a.linear_combination((1, fixed[c][j]),
                      (-1, fixed[aa][j]), (k, e[j])), h) for j in range(3))
        z = a.cross(e,n)
        em = a.sub(moving[v],moving[u])
        nm = tuple(a.divide(a.linear_combination((1, moving[w][j]),
                       (-1, moving[u][j]), (k, em[j])), h) for j in range(3))
        zm = a.cross(em,nm)
        local = {label: tuple(a.dot(a.sub(p,moving[u]), basis) for basis in (em,nm,zm))
                 for label,p in moving.items()}
        anchors = _anchors(a,k)
        poses = []
        for anchor in anchors:
            world = [tuple(a.linear_combination((1, mid[j]), (p[0], e[j]),
                              (p[1], n[j]), (p[2], z[j])) for j in range(3))
                     for p in anchor['points']]
            tu,tv,tw,tx = world
            te = a.sub(tv,tu)
            tn = tuple(a.divide(a.linear_combination((1, tw[j]), (-1, tu[j]),
                               (k, te[j])), h) for j in range(3))
            tz = a.cross(te,tn)
            placed = {label: tuple(a.linear_combination((1, tu[j]), (p[0], te[j]),
                                  (p[1], tn[j]), (p[2], tz[j])) for j in range(3))
                      for label,p in local.items()}
            valid = True
            for left,right,squared in distances:
                if (left,right) in interface['primary_joins'] and a.equal(squared,1):
                    continue  # Established by the exhaustive construction identities above.
                delta = a.sub(fixed[left],placed[right])
                if not a.equal(a.dot(delta,delta),squared):
                    valid = False
                    break
            if valid:
                poses.append(dict(id=f'trapezoid-{len(poses)}',
                                  component_points={0:fixed,1:placed}, case=anchor['case']))
        if progress is not None:
            progress('matched trapezoid docking', dict(
                fixed_labels=list(interface['fixed_labels']), moving_labels=list(interface['moving_labels']),
                finite_anchor_placements=len(anchors), metric_placements=len(poses)))
        return dict(status='finite' if poses else 'empty', complete=True, poses=poses,
                    proof=dict(method='Matched unit trapezoids; exhaustive coincident/distinct three-sphere cases',
                               fixed_labels=list(interface['fixed_labels']), moving_labels=list(interface['moving_labels']),
                               intrinsic_mirrors='Caller enumerates every intrinsic moving-island pose',
                               singular_cases='Zero radicands retained; k=1/2 unsupported; noncollinear centers proved',
                               coordinates='Shared exact radicals; native algebraic equality outside the prepared field',
                               finite_anchor_placements=len(anchors)))
    except Undecided:
        return None
