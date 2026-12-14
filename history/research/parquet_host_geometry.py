"""Exact strict-convex realizability for an angle-labeled spherical facet map.

Angles are in degrees. Positive certificates are vertex coordinates as exact
SMT-LIB rational expressions or real-algebraic root objects. No metric
equality beyond those implied by the prescribed geometric faces is assumed.
Requires the Python package z3-solver.
"""
from collections import defaultdict, deque
from itertools import combinations

import z3


def _edge(a, b):
    return tuple(sorted((a, b)))


def _facets_and_adjacencies(facets):
    """Orient the caller's simple sphere map consistently, preserving angles."""
    faces = [(tuple(face), tuple(angles)) for face, angles in facets]
    by_edge = defaultdict(list)
    adjacency = defaultdict(set)
    for index, (face, angles) in enumerate(faces):
        if len(face) != len(set(face)) or len(face) != len(angles):
            raise ValueError("A facet needs a simple cycle and one angle per vertex")
        if sorted(angles) not in ([60]*3, [90]*4, [108]*5, [60,60,120,120]):
            raise ValueError("Unsupported face angle word")
        for a, b in zip(face, face[1:] + face[:1]):
            by_edge[_edge(a,b)].append((index, a < b))
            adjacency[a].add(b)
            adjacency[b].add(a)
    if (not faces or len(adjacency) - len(by_edge) + len(faces) != 2 or
            any(len(entries) != 2 for entries in by_edge.values())):
        raise ValueError("Expected a closed sphere map")
    dual = defaultdict(list)
    for ((i, sign1), (j, sign2)) in by_edge.values():
        dual[i].append((j, sign1 == sign2))
        dual[j].append((i, sign1 == sign2))
    flip = {0: False}
    queue = deque([0])
    while queue:
        i = queue.popleft()
        for j, reverse in dual[i]:
            orientation = flip[i] ^ reverse
            if j not in flip:
                flip[j] = orientation
                queue.append(j)
            elif flip[j] != orientation:
                raise ValueError("Facet orientations disagree")
    if len(flip) != len(faces):
        raise ValueError("Disconnected facet map")
    return [(ring[::-1], angles[::-1]) if flip[i] else (ring, angles)
            for i, (ring, angles) in enumerate(faces)], adjacency


def _sub(a, b):
    return tuple(x-y for x,y in zip(a,b))


def _dot(a, b):
    return sum(x*y for x,y in zip(a,b))


def _cross(a, b):
    return (a[1]*b[2] - a[2]*b[1], a[2]*b[0] - a[0]*b[2],
            a[0]*b[1] - a[1]*b[0])


def _simple(x):
    return z3.simplify(z3.RealVal(x) if isinstance(x, int) else x)


def _true(proposition):
    return z3.is_true(z3.simplify(proposition))


def _cos(angle):
    if angle == 60:
        return z3.Q(1,2)
    if angle == 90:
        return z3.RealVal(0)
    if angle == 120:
        return z3.Q(-1,2)
    if angle == 108:
        return _simple((1-z3.Sqrt(5))/4)
    raise ValueError(angle)


def _polygon(angles):
    """One planar realization and its unit edge directions, in cyclic order."""
    x, y, dx, dy = map(z3.RealVal, (0,0,1,0))
    points, directions = [], []
    k = len(angles)
    for i in range(k):
        points.append((x,y))
        directions.append((dx,dy))
        j = (i+1)%k
        length = 2 if k == 4 and angles[i] == angles[j] == 60 else 1
        x, y = _simple(x+length*dx), _simple(y+length*dy)
        c = -_cos(angles[j])
        s = _simple(z3.Sqrt(1-c*c))
        dx, dy = _simple(c*dx-s*dy), _simple(s*dx+c*dy)
    if not (_true(x==0) and _true(y==0)):
        raise ArithmeticError("Reference polygon does not close")
    return points, directions


def _certified(faces, points, method):
    values = {v:tuple(_simple(x) for x in xyz) for v,xyz in points.items()}
    if not _verify_points(faces, values):
        raise ArithmeticError(f"Exact spatial certificate failed verification: {method}")
    return {"status":"realized","method":method,
            "coordinates":{str(v):[x.sexpr() for x in values[v]] for v in sorted(values)}}


def _excluded(method, reason):
    return {"status":"excluded","method":method,"reason":reason}


def _pyramid(faces, adjacency):
    for base, angles in faces:
        rest = set(adjacency) - set(base)
        if len(rest) != 1:
            continue
        apex, = rest
        if len(faces) != len(base)+1 or any(len(f) != 3 or apex not in f
                                             for f,_ in faces if f != base):
            continue
        # All base edges equal. Projection of the equidistant apex is the
        # circumcenter of the base; an equilateral cyclic polygon is regular.
        if len(set(angles)) != 1:
            return _excluded("equilateral-sided pyramid", "The equilateral cyclic base must be regular")
        return _regular_caps(faces, base, [apex])
    if not all(len(f)==3 for f,_ in faces):
        return None
    for a,b in combinations(adjacency, 2):
        rim = set(adjacency)-{a,b}
        if adjacency[a] != rim or adjacency[b] != rim or not 3 <= len(rim) <= 5:
            continue
        ring = [min(rim)]
        while len(ring) < len(rim):
            available = (adjacency[ring[-1]] & rim) - set(ring)
            if not available:
                break
            ring.append(min(available))
        if len(ring) == len(rim) and ring[-1] in adjacency[ring[0]]:
            return _regular_caps(faces, ring, [a,b])
    return None


def _regular_caps(faces, ring, apices):
    angle = {3:60,4:90,5:108}[len(ring)]
    polygon, _ = _polygon((angle,)*len(ring))
    cx, cy = (_simple(sum(p[j] for p in polygon)/len(ring)) for j in (0,1))
    x,y = polygon[0]
    height = _simple(z3.Sqrt(1-(x-cx)**2-(y-cy)**2))
    points = {v:(*p,0) for v,p in zip(ring,polygon)}
    for v, z in zip(apices, (height,-height)):
        points[v] = (cx,cy,z)
    return _certified(faces, points, "regular pyramid" if len(apices)==1 else "regular bipyramid")


def _icosahedron(faces, adjacency):
    if (len(adjacency)!=12 or any(len(neighbors)!=5 for neighbors in adjacency.values())
            or any(len(face)!=3 for face,_ in faces)):
        return None
    import networkx as nx

    phi = _simple((1 + z3.Sqrt(5))/2)
    model = []
    for sign1 in (-1,1):
        for sign2 in (-1,1):
            u,v = z3.RealVal(sign1), sign2*phi
            model.extend(((0,u,v),(v,0,u),(u,v,0)))
    target = nx.Graph()
    for i,j in combinations(range(12),2):
        d = _sub(model[i],model[j])
        if _true(_dot(d,d)==4):
            target.add_edge(i,j)
    matcher = nx.algorithms.isomorphism.GraphMatcher(nx.Graph(adjacency),target)
    mapping = next(matcher.isomorphisms_iter(),None)
    if mapping is not None:
        return _certified(faces,{v:model[i] for v,i in mapping.items()},"regular icosahedron")
    return None


def _parallelogram_prism(faces, adjacency):
    for (bottom, angles), (top, top_angles) in combinations(faces, 2):
        if len(bottom) != len(top) or set(bottom) & set(top) or len(adjacency) != 2*len(bottom):
            continue
        sides = [item for item in faces if item[0] != bottom and item[0] != top]
        if len(sides) != len(bottom) or any(len(f)!=4 or a[0]!=a[2] or a[1]!=a[3] for f,a in sides):
            continue
        matching = [adjacency[v] & set(top) for v in bottom]
        if any(len(neighbors)!=1 for neighbors in matching):
            continue
        matched = [next(iter(neighbors)) for neighbors in matching]
        if set(matched) != set(top):
            continue
        method = "prism with parallelogram sides"
        if any(angles[i] != top_angles[top.index(v)] for i,v in enumerate(matched)):
            return _excluded(method, "Translated base facets must have matching angles")
        # The parallelogram equations give the same side translation at
        # each corner. Its unit direction must have the prescribed dot
        # product with each oriented unit edge of the base.
        polygon, directions = _polygon(angles)
        cosines = []
        for i, v in enumerate(bottom):
            side, labels = next((f,a) for f,a in sides if v in f and bottom[(i+1)%len(bottom)] in f)
            cosines.append(_cos(labels[side.index(v)]))
        tx = cosines[0]
        ex,ey = directions[1]
        ty = _simple((cosines[1]-tx*ex)/ey)
        hz2 = _simple(1-tx*tx-ty*ty)
        if not _true(hz2 > 0) or any(not _true(tx*x+ty*y==c)
                                        for (x,y), c in zip(directions,cosines)):
            return _excluded(method, "No noncoplanar translation direction has the prescribed side angles")
        points = {v:(x,y,0) for v,(x,y) in zip(bottom,polygon)}
        for v,(x,y) in zip(matched,polygon):
            points[v] = (x+tx,y+ty,z3.Sqrt(hz2))
        return _certified(faces,points,method)
    return None


def _antiprism(faces, adjacency):
    """Try a regular antiprism witness with unit edges, up to relabeling."""
    for (bottom, angles), (top, top_angles) in combinations(faces, 2):
        n = len(bottom)
        if (n not in (3,4,5) or len(top)!=n or len(adjacency)!=2*n or
                set(bottom) & set(top) or angles!=(angles[0],)*n or
                top_angles!=angles or len(faces)!=2*n+2):
            continue
        if any(len(f)!=3 for f,_ in faces if f not in (bottom,top)):
            continue
        neighbor_pairs = {v:frozenset(adjacency[v] & set(bottom)) for v in top}
        sides = {frozenset((bottom[i-1],v)):i for i,v in enumerate(bottom)}
        if set(neighbor_pairs.values()) != set(sides):
            continue
        polygon, _ = _polygon(angles)
        center = tuple(_simple(sum(p[j] for p in polygon)/n) for j in (0,1))
        radii = [_sub(p,center) for p in polygon]
        radius2 = _simple(_dot(radii[0],radii[0]))
        radius = _simple(z3.Sqrt(radius2))
        apothem = _simple(z3.Sqrt(radius2-z3.Q(1,4)))
        height = _simple(z3.Sqrt(z3.Q(3,4) - (radius-apothem)**2))
        factor = _simple(radius/(2*apothem))
        points = {v:(*p,0) for v,p in zip(bottom,radii)}
        for v,pair in neighbor_pairs.items():
            i = sides[pair]
            x,y = (_simple(factor*(radii[i-1][j]+radii[i][j])) for j in (0,1))
            points[v] = (x,y,height)
        points = {v:tuple(map(_simple,p)) for v,p in points.items()}
        if _verify_points(faces,points):
            return _certified(faces,points,"regular antiprism")
    return None


def _verify_points(faces, points):
    ids = {v for ring,_ in faces for v in ring}
    if set(points) != ids or any(len(p)!=3 for p in points.values()):
        return False
    for a,b in combinations(points,2):
        if all(_true(x == y) for x,y in zip(points[a],points[b])):
            return False
    for ring, angles in faces:
        p = [points[v] for v in ring]
        normal = tuple(_simple(x) for x in _cross(_sub(p[1],p[0]),_sub(p[2],p[0])))
        if not _true(_dot(normal,normal)>0):
            return False
        if any(not _true(_dot(normal,_sub(q,p[0]))==0) for q in p[3:]):
            return False
        signs = [_simple(_dot(normal,_sub(q,p[0]))) for v,q in points.items() if v not in ring]
        if not signs or not (all(_true(x<0) for x in signs) or all(_true(x>0) for x in signs)):
            return False
        for i,v in enumerate(p):
            nxt = (i+1)%len(ring)
            after, before = _sub(p[nxt],v), _sub(p[i-1],v)
            # Strict sidedness of every polygon side checks its cyclic order.
            if any(not _true(_dot(normal,_cross(after,_sub(q,v)))>0)
                   for j,q in enumerate(p) if j not in (i,nxt)):
                return False
            c = _cos(angles[i])
            value = _simple(_dot(after,before))
            if not _true(value*value == c*c*_dot(after,after)*_dot(before,before)):
                return False
            if not _true((value >= 0) == (c >= 0)):
                return False
    return True


def verify_geometry(facets, geometry):
    """Replay a returned realized certificate with exact real algebraic arithmetic."""
    if geometry.get("status") != "realized":
        return False
    faces, _ = _facets_and_adjacencies(facets)
    symbol = z3.Real("cert_value")
    cache = {}

    def read(text):
        if text not in cache:
            parsed = z3.parse_smt2_string(f"(assert (= cert_value {text}))", decls={"cert_value":symbol})
            if len(parsed)!=1 or not z3.is_eq(parsed[0]) or not parsed[0].arg(0).eq(symbol):
                raise ValueError("Malformed coordinate")
            value = _simple(parsed[0].arg(1))
            if not (z3.is_rational_value(value) or z3.is_algebraic_value(value)):
                raise ValueError("Expected an exact real number")
            cache[text] = value
        return cache[text]

    try:
        points = {int(v):tuple(read(t) for t in xyz) for v,xyz in geometry["coordinates"].items()}
        return _verify_points(faces,points)
    except (ValueError, KeyError, TypeError, z3.Z3Exception):
        return False


def _rectangular_triangular_prism(faces, adjacency):
    """The rectangle fixes two equal bottom/top edges and coplanarity fixes both tip heights."""
    triangles = [f for f,_ in faces if len(f)==3]
    if len(adjacency)!=6 or len(faces)!=5 or len(triangles)!=2 or set(triangles[0]) & set(triangles[1]):
        return None
    for panel, panel_angles in faces:
        if panel_angles != (90,)*4:
            continue
        base, top = map(set,triangles)
        edge = [v for v in panel if v in base]
        if len(edge)!=2:
            continue
        x,y = edge
        upper_x, = adjacency[x] & top
        upper_y, = adjacency[y] & top
        tip, = base-{x,y}
        upper_tip, = top-{upper_x,upper_y}
        side, angles = next((f,a) for f,a in faces if {x,upper_x,tip} <= set(f))
        a = _cos(angles[side.index(x)])
        c = -_cos(angles[side.index(upper_x)])
        height2 = _simple(z3.Q(3,4)-a*a)
        method = "triangular prism with rectangular panel"
        if not _true(a*a == c*c) or not _true(height2>0):
            return _excluded(method,"The two equilateral tips cannot have their required common height")
        height = _simple(z3.Sqrt(height2))
        # All four side-edge directions are independent of t while the tip
        # separation t+c-a is positive. Strict convexity of these side
        # quadrilaterals requires that order. t=2 realizes every such order.
        points = {x:(0,0,0),y:(1,0,0),upper_x:(0,2,0),upper_y:(1,2,0),
                  tip:(z3.Q(1,2),a,height),upper_tip:(z3.Q(1,2),2+c,height)}
        values = {v:tuple(map(_simple,p)) for v,p in points.items()}
        if _verify_points(faces,values):
            return _certified(faces,values,method)
        return _excluded(method,"The unique normalized side directions contradict the marked facets")
    return None


def _length_classes(faces):
    groups = {}

    def find(edge):
        groups.setdefault(edge,edge)
        if groups[edge] != edge:
            groups[edge] = find(groups[edge])
        return groups[edge]

    for face, angles in faces:
        edges = [_edge(face[i],face[(i+1)%len(face)]) for i in range(len(face))]
        for edge in edges:
            find(edge)
        pairs = []
        if len(face)==3:
            pairs = [(0,1),(0,2)]
        elif len(face)==4 and angles[0]==angles[2]:
            pairs = [(0,2),(1,3)]
        elif len(face)==4:
            legs = [i for i in range(4) if angles[i] != angles[(i+1)%4]]
            pairs = [legs]
        for i,j in pairs:
            groups[find(edges[j])] = find(edges[i])
    return {edge:find(edge) for edge in groups}


def _trilaterate(centers, radii2):
    """All positions at three squared distances from noncollinear centers."""
    a, b, c = centers
    u, v = _sub(b,a), _sub(c,a)
    uu, uv, vv = map(_simple,(_dot(u,u),_dot(u,v),_dot(v,v)))
    den = _simple(uu*vv-uv*uv)
    if _true(den==0):
        return None
    h = _simple((radii2[0]-radii2[1]+uu)/2)
    k = _simple((radii2[0]-radii2[2]+vv)/2)
    alpha, beta = _simple((vv*h-uv*k)/den), _simple((uu*k-uv*h)/den)
    flat = tuple(_simple(alpha*x+beta*y) for x,y in zip(u,v))
    height2 = _simple((radii2[0]-_dot(flat,flat))/den)
    if _true(height2 < 0):
        return []
    gamma = _simple(z3.Sqrt(height2))
    normal = _cross(u,v)
    signs = (1,) if _true(gamma==0) else (1,-1)
    return [tuple(_simple(x+y+sign*gamma*z) for x,y,z in zip(a,flat,normal)) for sign in signs]


def _unit_trilateration(faces, adjacency, classes):
    """Exhaust finite distance branches when one known metric class suffices."""
    for seed, labels in sorted(faces,key=lambda item:-len(item[0])):
        root = classes[_edge(seed[0],seed[1])]
        if any(classes[_edge(v,seed[i-1])]!=root for i,v in enumerate(seed)):
            continue
        method = "exact unit-distance trilateration"
        if len(seed)==4 and labels[0]!=labels[2]:
            return _excluded(method,"An isosceles trapezoid with acute long-base corners cannot have four equal sides")
        all_points, _ = _polygon(labels)
        points = {v:(x,y,z3.RealVal(0)) for v,(x,y) in zip(seed,all_points)}
        distances = {e:z3.RealVal(1) for e,cl in classes.items() if cl==root}
        for face, angles in faces:
            for i,v in enumerate(face):
                a,b = face[i-1],face[(i+1)%len(face)]
                if classes[_edge(v,a)] == classes[_edge(v,b)] == root:
                    edge = _edge(a,b)
                    dsq = _simple(2-2*_cos(angles[i]))
                    if edge in distances and not _true(distances[edge]==dsq):
                        return _excluded(method,"A pair has incompatible forced squared distances")
                    distances[edge] = dsq
        stalled = False
        def branch():
            nonlocal stalled
            if len(points)==len(adjacency):
                if _verify_points(faces,points):
                    return _certified(faces,points,method)
                return None
            for v in sorted(set(adjacency)-set(points)):
                neighbors = [w for w in points if _edge(w,v) in distances]
                for tri in combinations(neighbors,3):
                    options = _trilaterate([points[w] for w in tri],[distances[_edge(w,v)] for w in tri])
                    if options is None:
                        continue
                    for xyz in options:
                        # All off-base vertices lie in the same open halfspace.
                        if not _true(xyz[2]>0):
                            continue
                        if any(not _true(_dot(_sub(xyz,points[w]),_sub(xyz,points[w]))==distances[_edge(w,v)])
                               for w in neighbors):
                            continue
                        points[v] = xyz
                        witness = branch()
                        del points[v]
                        if witness:
                            return witness
                    return None
            stalled = True
            return None
        witness = branch()
        if witness:
            return witness
        if not stalled:
            return _excluded(method,"All three-sphere intersections fail the distances or strict facet supports")
    return None


def _semialgebraic(faces, adjacency, classes, timeout_ms):
    # Normalize a face to the xy-plane and its first edge to length one.
    seed, _ = min(faces,key=lambda item:len(item[0]))
    a,b,c = seed[:3]
    p = {v:tuple(z3.Real(f"p_{v}_{j}") for j in range(3)) for v in adjacency}
    zero, one = z3.RealVal(0), z3.RealVal(1)
    p[a], p[b] = (zero,zero,zero), (one,zero,zero)
    p[c] = (*p[c][:2],zero)
    solver = z3.SolverFor("QF_NRA")
    if timeout_ms is not None:
        solver.set(timeout=timeout_ms)
    solver.add(p[c][1] > 0)
    lengths = {key:(one if key==classes[_edge(a,b)] else z3.Real(f"l_{i}"))
               for i,key in enumerate(sorted(set(classes.values())))}
    for value in lengths.values():
        solver.add(value>0)
    for (v,w), key in classes.items():
        delta = _sub(p[v],p[w])
        solver.add(_dot(delta,delta)==lengths[key]*lengths[key])
    if any(len(face)==5 for face,_ in faces):
        phi = z3.Real("golden_ratio")
        solver.add(phi>1,phi<2,phi*phi==phi+1)
    for face,angles in faces:
        q = [p[v] for v in face]
        normal = _cross(_sub(q[1],q[0]),_sub(q[2],q[0]))
        for t in q[3:]:
            solver.add(_dot(normal,_sub(t,q[0]))==0)
        for v, xyz in p.items():
            if v not in face:
                solver.add(_dot(normal,_sub(xyz,q[0]))<0)
        # Explicit side tests rule out crossed or nonconvex facet orders.
        if len(face)>3:
            for i,q0 in enumerate(q):
                j = (i+1)%len(q)
                for k,other in enumerate(q):
                    if k not in (i,j):
                        solver.add(_dot(normal,_cross(_sub(q[j],q0),_sub(other,q0)))>0)
        if len(face)==3:
            continue  # all three edge lengths already agree
        indices = range(len(face))
        if len(face)==4 and angles[0]==angles[2]:
            for j in range(3):
                solver.add(q[0][j]+q[2][j]==q[1][j]+q[3][j])
            indices = [0]
        for i in indices:
            j = (i+1)%len(face)
            x, y = _sub(q[i-1],q[i]), _sub(q[j],q[i])
            before = lengths[classes[_edge(face[i-1],face[i])]]
            after = lengths[classes[_edge(face[i],face[j])]]
            cosine = (1-phi)/2 if angles[i]==108 else _cos(angles[i])
            solver.add(_dot(x,y) == cosine*before*after)
    result = solver.check()
    method = "exact QF_NRA"
    if result == z3.unknown:
        return {"status":"pending","method":method,"reason":solver.reason_unknown()}
    if result == z3.unsat:
        return _excluded(method,"The exact supporting-plane, metric, and strict convexity system is infeasible")
    model = solver.model()
    return _certified(faces,{v:tuple(model.eval(x,model_completion=True) for x in xyz)
                             for v,xyz in p.items()},method)


def realize(facets, timeout_ms=None):
    """Decide realizability; an optional positive NLSAT timeout returns pending on unknown."""
    if timeout_ms is not None and (not isinstance(timeout_ms,int) or timeout_ms <= 0):
        raise ValueError("timeout_ms must be a positive integer or None")
    faces, adjacency = _facets_and_adjacencies(facets)
    for check in (_pyramid,_parallelogram_prism,_rectangular_triangular_prism,_antiprism,_icosahedron):
        result = check(faces,adjacency)
        if result:
            return result
    classes = _length_classes(faces)
    if len(adjacency)<=9:
        result = _unit_trilateration(faces,adjacency,classes)
        if result:
            return result
    return _semialgebraic(faces,adjacency,classes,timeout_ms)
