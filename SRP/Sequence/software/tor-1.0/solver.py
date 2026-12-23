"""Tor 1.0. A single spanning k-parameter walk per certificate."""
from collections import Counter
from hashlib import sha256
from time import monotonic
import json

from geometry import (Geometry, Unresolved, add, cross, dot, norm, scale, sub)
from native import prepare, search
from planner import Map, affine
from pass_input import orient_faces


def reconstruct(plan, signs, memo, prefix=()):
    """Re-evaluate a surviving finite branch in real algebraic arithmetic."""
    m = plan.model
    xyz = list(prefix) if prefix else [None]*m.n
    for i,(kind,v,a,b,c,args) in enumerate(plan.ops):
        if xyz[v] is not None:
            continue
        if kind == 9:
            xyz[v] = plan.fixed[v]
            continue
        depends = (a,b,c,args[-1]) if kind==3 and args[-1]>=0 else (a,b,c)
        anchors = tuple(xyz[w] for w in depends)
        key = (i,signs[i],*(id(pos) for pos in anchors))
        if key in memo:
            # Only the construction is reused. The final chord and collision
            # checks still cover every label, including other prefix choices.
            xyz[v] = memo[key][1]
            continue
        origin = xyz[a]
        u, w = sub(xyz[b], origin), sub(xyz[c], origin)
        if kind == 2:
            x,y = affine(*args)
            point = add(origin,add(scale(u,x),scale(w,y)))
        else:
            assert kind == 3
            r,s,t = (m.radii[j] for j in args[:3])
            other = args[-1]
            normal = cross(u,w)
            gram = norm(normal)
            if not gram:
                if r == s == t:   # Three distinct collinear points on a sphere
                    return None
                raise Unresolved('singular sphere anchors')
            if other >= 0:
                old = xyz[other]
                point = add(old,scale(normal, 2*dot(normal,sub(origin,old))/gram))
            else:
                uu,ww,uw = norm(u),norm(w),dot(u,w)
                p,q = (r-s+uu)/2,(r-t+ww)/2
                x,y = (p*ww-q*uw)/gram,(q*uu-p*uw)/gram
                h2 = (r-p*x-q*y)/gram
                if h2.sign() < 0:
                    return None
                if not signs[i]:
                    for branch in ((1,-1) if h2 else (1,)):
                        signs[i] = branch
                        yield from reconstruct(plan, signs, memo, xyz)
                    signs[i] = 0
                    return
                center = add(origin,add(scale(u,x),scale(w,y)))
                point = add(center,scale(normal,h2.sqrt()*signs[i]))
        for j,old in enumerate(xyz):
            if old is None:
                continue
            code = m.d[v][j]
            if point == old or (code and norm(sub(point,old)) != m.radii[code]):
                return None
        if len(memo)<4096:
            memo[key] = anchors,point
        xyz[v] = point
    yield xyz


class Certificate:
    def __init__(self, plan, deadline):
        self.plan = plan
        self.deadline = deadline
        self.geometry = None
        self.isolator = None
        self.roots = {}
        self.trace = sha256()
        self.decisions = Counter()
        self.prefix = ((),())
        self.memo = {}

    def terminal(self, box, signs, quadrant, depth, x, y):
        if monotonic() >= self.deadline:
            raise TimeoutError('verifying terminal')
        model = self.plan.model
        if self.plan.k == 0:
            if self.geometry is None:
                self.geometry = Geometry(model.faces)
            verdict = 'EMPTY'
            # Coordinates shared by consecutive finite branches are exact
            # expressions in the same prefix of construction signs.
            branch = signs[:model.n]
            prior, last = self.prefix
            prefix = [None]*model.n
            for j, (old, new) in enumerate(zip(prior,branch)):
                if old!=new:
                    break
                v = self.plan.ops[j][1]
                prefix[v] = last[v]
            for points in reconstruct(self.plan, branch, self.memo, prefix):
                if depth==0:
                    self.prefix = (branch[:],points)
                if monotonic() >= self.deadline:
                    raise TimeoutError('exact finite continuation')
                if self.geometry.submit(points):
                    verdict = 'admissible'
        else:
            if self.isolator is None:
                from roots import Isolator
                self.isolator = Isolator(model.faces, self.plan.fixed)
            bounds = [[(box[t],box[t+1]) for t in range(6*v,6*v+6,2)]
                      for v in range(model.n)]
            verdict,points = self.isolator.classify(bounds)
        if verdict == 'ROOT':
            if self.geometry is None:
                self.geometry = Geometry(model.faces)
            if id(points) not in self.roots:
                field = self.isolator.fields.get(id(points), (None,None))[1]
                admissible = self.geometry.submit(points, field)
                self.roots[id(points)] = (points,admissible)
                if admissible:
                    self.isolator.register(self.geometry.images(points,list(self.plan.fixed)))
            verdict = 'admissible' if self.roots[id(points)][1] else 'improper'
        self.decisions[verdict] += 1
        self.trace.update(json.dumps([quadrant,depth,x,y,signs[:model.n],verdict],
                                     separators=(',',':')).encode())
        return int(verdict != 'UNKNOWN')

    def run(self):
        program = self.plan.program()
        left = self.deadline - monotonic()
        if left<=0:
            raise TimeoutError('preparing walk')
        closed, stats = search(program,left,self.terminal)
        if self.isolator:
            stats['isolated_roots'] = len(self.roots)
            stats['forced_collisions'] = self.isolator.collision_exclusions
        proof = dict(walk=self.plan.description(), program_sha256=sha256(program.encode()).hexdigest(),
                     coverage=stats, terminal_checks=dict(self.decisions),
                     terminal_sha256=self.trace.hexdigest())
        if not closed:
            return False, [], proof
        items = self.geometry.realizations() if self.geometry else []
        return True, items, proof


def solve(faces, seconds):
    deadline = monotonic()+seconds
    k = None
    def outcome(reason, proof=None, items=None):
        status = 'OPEN' if items is None else 'COMPLETE' if items else 'EMPTY'
        return dict(status=status, k=k, reason=reason, realizations=items or [],
                    certificate=proof or {})
    try:
        faces = orient_faces([list(f) for f in faces])
        model = Map(faces)
        k, openings = model.openings(deadline)
        if k is None:
            return outcome('no spanning walk with at most two parameters')
        openings.sort(key=lambda entry:-len(faces[entry[0]]))
        plans = [model.build(*op) for op in openings[:8]]
        plans.sort(key=lambda p:p.score)
        for plan in plans:
            closed, items, proof = Certificate(plan,deadline).run()
            if closed:
                return outcome('all branches certified',proof,items)
        return outcome('unresolved terminal or singular anchors',proof)
    except (ArithmeticError, Unresolved) as error:
        return outcome(str(error))
    except TimeoutError:
        return outcome('time limit')
