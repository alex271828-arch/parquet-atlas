"""Exact finite growth from distances forced by odd alternating vertex stars.

The chord rule and construction operations extend srp-rigid-cap-exact's
hinges.py, plan.py and cap_solver.py to closed bodies. All distances here are
squared. The ordinary closed-kernel admissibility check is shared with the
other finite routes.
"""
from collections import defaultdict
from itertools import combinations
from functools import lru_cache
from importlib.util import module_from_spec,spec_from_file_location
import hashlib
import json
from pathlib import Path
from time import monotonic

from general_routes import SOFTWARE, exact_modules, face_key, fixed_geometry, save

ROUTE = 'pinned alternating stars'
MAX_SPHERES = 6


def edge(a, b):
    return (a, b) if a < b else (b, a)


def alternating(faces):
    corners = defaultdict(lambda: defaultdict(dict))
    for face in faces:
        for i, v in enumerate(face):
            a, b = face[i-1], face[(i+1) % len(face)]
            corners[v][a][b] = corners[v][b][a] = len(face)
    stars = {}
    for v, link in corners.items():
        if len(link) != 4 or any(len(ns) != 2 for ns in link.values()):
            continue
        a = min(link)
        b = min(link[a])
        c, = link[b].keys() - {a}
        d, = link[c].keys() - {b}
        if len({a,b,c,d}) != 4 or a not in link[d]:
            continue
        n, m = link[a][b], link[b][c]
        # cos(alpha)+cos(beta)>0 iff 1/n+1/m>1/2.
        if n == link[c][d] and m == link[d][a] and 2*(m+n) > n*m:
            stars[v] = [a,b,c,d]
    return stars


def forced_chords(stars):
    coupled = defaultdict(set)
    for v, ring in stars.items():
        for i, a in enumerate(ring):
            x, y = edge(a,v), edge(v,ring[i-1])
            coupled[x].add(y)
            coupled[y].add(x)
    colors = {}
    pinned = set()
    for start in coupled:
        if start in colors:
            continue
        stack = [start]
        component = []
        odd = False
        colors[start] = 0
        while stack:
            x = stack.pop()
            component.append(x)
            for y in coupled[x]:
                if y not in colors:
                    colors[y] = 1 - colors[x]
                    stack.append(y)
                elif colors[x] == colors[y]:
                    odd = True
        if odd:
            pinned.update(component)
    rules = []
    for v, ring in sorted(stars.items()):
        if edge(v,ring[0]) in pinned:
            for i in range(2):
                a,b,c = ring[i:i+3]
                rules.append([v,a,b,c])
    return rules


def plan(faces):
    """A full chart is an offer. Singular pivots are tested on each exact branch."""
    stars = alternating(faces)
    rules = forced_chords(stars)
    if not rules:
        return None
    vertices = sorted(set().union(*map(set, faces)))
    neighbors = {v:set() for v in vertices}
    for face in faces:
        for a,b in combinations(face,2):
            neighbors[a].add(b)
            neighbors[b].add(a)
    for _,a,_,c in rules:
        neighbors[a].add(c)
        neighbors[c].add(a)
    best = None
    for base,face in enumerate(faces):
        known = set(face)
        steps = []
        spheres = 0
        while len(known) < len(vertices):
            panel = next((i for i,f in enumerate(faces)
                          if len(known.intersection(f)) >= 3 and set(f)-known),None)
            if panel is not None:
                pivots = sorted(known.intersection(faces[panel]))[:3]
                steps.append(['panel',panel,pivots])
                known.update(faces[panel])
                continue
            transfer = next(((v,r) for v,r in stars.items()
                             if v in known and len(set(r)-known) == 1),None)
            if transfer:
                v,ring = transfer
                missing, = set(ring)-known
                i = ring.index(missing)
                steps.append(['halfturn',missing,[v,ring[i-1],ring[(i+1)%4],ring[(i+2)%4]]])
                known.add(missing)
                continue
            target = next((v for v in vertices if v not in known and len(known & neighbors[v]) >= 3),None)
            if target is None or spheres == MAX_SPHERES:
                break
            spheres += 1
            steps.append(['sphere',target,sorted(known & neighbors[target])])
            known.add(target)
        if len(known) == len(vertices):
            cost = (spheres,len(steps),base)
            if best is None or cost < best[0]:
                best = (cost,steps)
    if best is None:
        return None
    (spheres,_,base),steps = best
    return dict(route=ROUTE,faces_sha256=face_key(faces),base=base,steps=steps,
                sphere_count=spheres,branch_bound=1<<spheres,pinned_chords=rules)


class Construction:
    def __init__(self, faces, selection):
        self.z,model,self.g = exact_modules()
        g = self.g
        self.faces = faces
        self.plan = selection
        self.vertices = sorted(set().union(*map(set,faces)))
        self.templates = {}
        for n in set(map(len,faces)):
            isolation = []
            u = model.turn(n,isolation)
            if isolation:
                solver = self.z.Tactic('qfnra-nlsat').solver()
                solver.add(*isolation)
                if solver.check() != self.z.sat:
                    raise ArithmeticError('Cannot isolate regular polygon turn')
                u = solver.model().eval(u)
            points = [[g.Q(0)]*3,[g.Q(1),g.Q(0),g.Q(0)],
                      [g.S(1+u/2),g.S(self.z.Sqrt(1-u*u/4)),g.Q(0)]]
            for i in range(3,n):
                a,b,c = points[-3:]
                points.append([g.S(x+(1+u)*(w-y)) for x,y,w in zip(a,b,c)])
            self.templates[n] = points
        self.lengths = {}
        self.conflict = None
        def insert(pair,value):
            if pair in self.lengths and not g.zero(self.lengths[pair]-value):
                self.conflict = list(pair)
            self.lengths[pair] = value
        for f in faces:
            xy = self.templates[len(f)]
            for i,j in combinations(range(len(f)),2):
                insert(edge(f[i],f[j]),self.distance(xy[i],xy[j]))
        for _,a,b,c in selection['pinned_chords']:
            insert(edge(a,c),g.S(self.lengths[edge(a,b)]+self.lengths[edge(b,c)]))

    def distance(self,a,b):
        u = self.g.sub(a,b)
        return self.g.dot(u,u)

    def compatible(self, p, added):
        return all(self.g.zero(self.distance(p[a],p[b])-q) for (a,b),q in self.lengths.items()
                   if a in p and b in p and (a in added or b in added))

    def panel(self,p,index,pivots):
        f = self.faces[index]
        xy = dict(zip(f,self.templates[len(f)]))
        a,b,c = pivots
        g = self.g
        u,v = g.sub(xy[b],xy[a]),g.sub(xy[c],xy[a])
        det = g.S(u[0]*v[1]-u[1]*v[0])
        U,V = g.sub(p[b],p[a]),g.sub(p[c],p[a])
        added = set(f)-p.keys()
        for k in f:
            w = g.sub(xy[k],xy[a])
            l = g.S((w[0]*v[1]-w[1]*v[0])/det)
            m = g.S((u[0]*w[1]-u[1]*w[0])/det)
            pos = [g.S(x+l*y+m*z) for x,y,z in zip(p[a],U,V)]
            if k in p and not g.zero(self.distance(p[k],pos)):
                return False
            p[k] = pos
        return self.compatible(p,added)

    def sphere(self,p,v,centers):
        """None means a circle or a degenerate pivot outside this chart."""
        g = self.g
        for a,b,c in combinations(centers,3):
            u,w = g.sub(p[b],p[a]),g.sub(p[c],p[a])
            uu,ww,uw = g.dot(u,u),g.dot(w,w),g.dot(u,w)
            det = g.S(uu*ww-uw*uw)
            if g.zero(det):
                continue
            r = self.lengths[edge(v,a)]
            h = g.S((uu+r-self.lengths[edge(v,b)])/2)
            k = g.S((ww+r-self.lengths[edge(v,c)])/2)
            l,m = g.S((h*ww-k*uw)/det),g.S((k*uu-h*uw)/det)
            height = g.S((r-l*h-m*k)/det)
            if g.positive(-height):
                return {}
            t = g.S(self.z.Sqrt(height))
            normal = g.cross(u,w)
            base = [g.S(x+l*y+m*z) for x,y,z in zip(p[a],u,w)]
            signs = [0] if g.zero(height) else [-1,1]
            return {s:[g.S(x+s*t*y) for x,y in zip(base,normal)] for s in signs}
        return None

    def trace(self, word):
        """Follow assigned signs until the next fork, contradiction or full placement."""
        g = self.g
        base = self.faces[self.plan['base']]
        p = dict(zip(base,self.templates[len(base)]))
        sign = 0
        for kind,v,anchors in self.plan['steps']:
            if kind == 'panel':
                if not self.panel(p,v,anchors):
                    return 'excluded','inconsistent regular panel'
                continue
            if kind == 'halfturn':
                o,a,b,w = anchors
                u = [g.S(x+y) for x,y in zip(g.sub(p[a],p[o]),g.sub(p[b],p[o]))]
                det = g.dot(u,u)
                if g.zero(det):
                    return 'open','antipodal half-turn anchors'
                t = g.sub(p[w],p[o])
                k = g.S(2*g.dot(u,t)/det)
                p[v] = [g.S(x+k*y-z) for x,y,z in zip(p[o],u,t)]
            else:
                positions = self.sphere(p,v,anchors)
                if positions is None:
                    return 'open','all measured sphere centers collinear or coincident'
                if not positions:
                    return 'excluded','negative squared height'
                if sign == len(word):
                    return 'fork',list(positions)
                p[v] = positions[word[sign]]
                sign += 1
            if not self.compatible(p,{v}):
                return 'excluded','inconsistent measured chord'
        if set(p) != set(self.vertices) or sign != len(word):
            raise ArithmeticError('Incomplete finite island construction')
        return 'metric',p


@lru_cache(maxsize=1)
def radial_backend():
    spec = spec_from_file_location('srp_pinned_radial',SOFTWARE/'regular-face-enumerator-v9/radial.py')
    module = module_from_spec(spec)
    spec.loader.exec_module(module)
    return module

def radial_geometry(faces,points):
    from flint import arb,ctx
    z,_,g = exact_modules()
    scale = 1 << 40
    bounds = {}
    with ctx.workprec(160):
        balls = {}
        for v,point in points.items():
            bounds[v] = []
            balls[v] = []
            for x in point:
                q = x if z.is_rational_value(x) else x.approx(24)
                n = (q.as_fraction()*scale).__floor__()
                lo,hi = n-1,n+2
                if not g.decide(g.Q(lo)/scale <= x) or not g.decide(x <= g.Q(hi)/scale):
                    return None
                bounds[v].append([lo,hi])
                balls[v].append(arb(lo).union(arb(hi))/scale)
        radial = radial_backend().certify_geometry(faces,balls,require_exposed=False)
    if not radial['geometry_certified']:
        return None
    star = radial['strict_star']
    center = [g.S(g.Q(a)/b) for a,b in star['center_rational']]
    oriented = radial['oriented_faces']
    if star['orientation']==-1:
        oriented = [f[::-1] for f in oriented]
    margins = []
    volume = g.Q(0)
    for f in oriented:
        a,b,c = (points[v] for v in f[:3])
        margins.append(g.dot(g.cross(g.sub(b,a),g.sub(c,a)),g.sub(a,center)))
        for i in range(1,len(f)-1):
            volume += g.dot(a,g.cross(points[f[i]],points[f[i+1]]))
    volume = g.S(volume)
    if not g.positive(volume) or not all(g.positive(x) for x in margins):
        return None
    return dict(method='strict kernel and single-winding vertex links',oriented_faces=oriented,
                coordinate_bounds=bounds,coordinate_scale=scale,radial_certificate=radial,
                visibility_center=[x.sexpr() for x in center],face_margins=[x.sexpr() for x in margins],
                signed_volume_times_six=volume.sexpr(),all_vertices_exposed=None)

def save_state(path,state):
    data = json.dumps(state,sort_keys=True,separators=(',',':')).encode()
    save(path,{**state,'sha256':hashlib.sha256(data).hexdigest()})


def verify_partition(state):
    leaves = {()}
    unresolved = set()
    reported = set()
    for row in state['decisions']:
        w = tuple(row['word'])
        if w not in leaves:
            raise ValueError('Repeated or unreachable island sign prefix')
        leaves.remove(w)
        tag = row['status']
        if tag=='fork':
            if row['signs'] not in ([-1,1],[0]) or len(w)>=state['selection']['sphere_count']:
                raise ValueError('Invalid finite sphere signs')
            leaves.update(w+(s,) for s in row['signs'])
        elif tag=='open':
            unresolved.add(w)
        elif tag in ('admissible','duplicate'):
            if (not 1<=row['pose']<=len(state['bodies']) or
                (tag=='duplicate' and row['pose'] not in reported)):
                raise ValueError('Invalid finite realization index')
            reported.add(row['pose'])
        elif tag!='excluded':
            raise ValueError('Unknown island decision')
    if (leaves != {tuple(w) for w in state['frontier']} or len(leaves)!=len(state['frontier']) or
        unresolved!={tuple(r['word']) for r in state['unresolved']} or
        reported!=set(range(1,len(state['bodies'])+1))):
        raise ValueError('Island decisions do not cover the saved frontier')


def solve(faces, selection, out, seconds=0, max_nodes=131071):
    """Enumerate exact sign prefixes, checkpointing unresolved branches and accepted metrics."""
    if seconds < 0 or max_nodes < 1:
        raise ValueError('Invalid finite growth allowance')
    if selection is None or selection != plan(faces):
        raise ValueError('Finite growth plan does not match the input')
    out = Path(out)
    out.mkdir(parents=True,exist_ok=True)
    deadline = monotonic()+seconds if seconds else None
    chart = Construction(faces,selection)
    oriented = exact_modules()[1].orient(faces)
    statefile = out/'coverage.json'
    if statefile.exists():
        state = json.loads(statefile.read_bytes())
        checksum = state.pop('sha256',None)
        data = json.dumps(state,sort_keys=True,separators=(',',':')).encode()
        if checksum != hashlib.sha256(data).hexdigest():
            raise ValueError('Damaged finite growth coverage')
        verify_partition(state)
        if state['selection'] != selection:
            raise ValueError('Different finite growth input or chart')
    else:
        state = dict(selection=selection,frontier=[[]],unresolved=[],decisions=[],bodies=[])
        save_state(statefile,state)
    if chart.conflict is not None and not state['decisions']:
        state['frontier'] = []
        state['decisions'].append(dict(word=[],status='excluded',reason='inconsistent chord',pair=chart.conflict))
        save_state(statefile,state)
    for _ in range(max_nodes):
        if not state['frontier'] or (deadline is not None and monotonic()>=deadline):
            break
        word = state['frontier'][-1]
        tag,info = chart.trace(word)
        row = dict(word=word,status=tag)
        if tag == 'metric':
            points = info
            order = chart.vertices
            metric = [chart.distance(points[a],points[b]).sexpr() for a,b in combinations(order,2)]
            same = next((b for b in state['bodies'] if b['squared_distances_exact'] == metric),None)
            if not same and state['bodies']:
                from listed_metrics import scalar
                signature = tuple(map(scalar,metric))
                same = next((b for b in state['bodies'] if signature==tuple(map(scalar,b['squared_distances_exact']))),None)
            if same:
                row.update(status='duplicate',pose=same['id'])
            else:
                evidence = radial_geometry(oriented,points)
                if evidence is None:
                    verdict,evidence = fixed_geometry(oriented,points,deadline)
                else:
                    verdict = 'admissible'
                if verdict == 'open':
                    break  # The entire undecided prefix remains in the frontier.
                row.update(status=verdict)
                if verdict == 'admissible':
                    index = len(state['bodies'])+1
                    state['bodies'].append(dict(id=index,vertex_order=order,coordinates_exact=[
                        [x.sexpr() for x in points[v]] for v in order],squared_distances_exact=metric,geometry=evidence))
                    row['pose'] = index
                else:
                    row['reason'] = evidence
        state['frontier'].pop()
        if tag == 'fork':
            row['signs'] = info
            state['frontier'].extend([*word,s] for s in reversed(info))
        elif tag == 'open':
            state['unresolved'].append(dict(word=word,reason=info))
        elif tag == 'excluded':
            row['reason'] = info
        state['decisions'].append(row)
        save_state(statefile,state)
    verify_partition(state)
    pending = len(state['frontier']) + len(state['unresolved'])
    result = dict(route=ROUTE,global_search_complete=not pending,realizations=state['bodies'],
                  accepted_count=None if pending else len(state['bodies']),pending=pending,
                  reason='Unresolved sign prefixes remain' if pending else 'All finite sign branches exhausted',
                  evidence=['coverage.json'])
    save(out/'result.json',result)
    return result
