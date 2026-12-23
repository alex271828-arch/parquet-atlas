"""Compile a sphere's fold closure into two real seeds and successive signed quadratic lifts."""
import argparse
from dataclasses import dataclass
from itertools import combinations
import json
from pathlib import Path
import sys
from time import monotonic

OUTPUTS = Path(__file__).resolve().parents[2]
sys.dont_write_bytecode = True
sys.path.append(str(Path(__file__).resolve().parent.parent))
sys.path.append(str(OUTPUTS/'regular-face-algebraic-v10'/'frames'))
from holonomy import topology


def choose_plan(stars, edges):
    """An unsuccessful plan means only that this reduction did not trigger."""
    index = {edge: i for i, edge in enumerate(edges)}
    masks = {v: sum(1 << index[tuple(sorted((v, a)))] for a, _, _ in star)
             for v, star in stars.items()}
    all_known = (1 << len(edges)) - 1
    def advance(seed):
        todo = dict(masks)
        known = sum(1 << i for i in seed)
        steps = []
        while todo:
            count, v = min(((mask & ~known).bit_count(), v) for v, mask in todo.items())
            if count > 3:
                return None
            known |= todo.pop(v)
            steps.append((v, count))
        return steps if known == all_known else None
    for size in range(3):
        best = None
        successful = 0
        for ids in combinations(range(len(edges)), size):
            steps = advance(ids)
            if steps is None:
                continue
            successful += 1
            triples = 0
            before_checks = []
            for _, k in steps:
                if k == 3:
                    triples += 1
                else:
                    before_checks.append(triples)
            cost = (tuple(reversed(before_checks[:2])), triples, ids)
            if best is None or cost < best[0]:
                best = (cost, ids, steps)
        if best is not None:
            return [edges[i] for i in best[1]], best[2], successful
    return None


class Circuit:
    """Straight-line rational circuit; operations preserve shared subexpressions."""
    def __init__(self):
        self.nodes = []
        self.ids = {}
        self.assertions = []
        self.inputs = []
        self.zero = self.atom(0)
        self.one = self.atom(1)
        self.two = self.atom(2)

    def node(self, key):
        if key not in self.ids:
            self.ids[key] = len(self.nodes)
            self.nodes.append(key)
        return self.ids[key]

    def atom(self, k):
        return self.node(('int', k))

    def var(self, name):
        self.inputs.append(name)
        return self.node(('var', name))

    def calc(self, op, a, b):
        if op == '+':
            if a == self.zero: return b
            if b == self.zero: return a
        if op == '-':
            if a == b: return self.zero
            if b == self.zero: return a
        if op == '*':
            if self.zero in (a, b): return self.zero
            if a == self.one: return b
            if b == self.one: return a
        if op == '/':
            if b == self.zero: raise ArithmeticError('zero divisor in circuit')
            if a == self.zero: return self.zero
            if b == self.one: return a
        if op in ('+', '*') and a > b:
            a, b = b, a
        return self.node((op, a, b))

    def eq(self, a, b):
        if a != b:
            self.assertions.append(('=', a, b))

    def positive(self, a):
        self.assertions.append(('>', a, self.zero))

    def text(self, division_free=False):
        line = ['(set-logic QF_NRA)']
        ref = []
        for k, rec in enumerate(self.nodes):
            op = rec[0]
            if op == 'int':
                value = rec[1]
                ref.append(str(value) if value >= 0 else f'(- {-value})')
            elif op == 'var':
                ref.append(rec[1])
                line.append(f'(declare-const {rec[1]} Real)')
            else:
                name = f'g{k}'
                if division_free and op == '/':
                    line.append(f'(declare-const {name} Real)')
                    line.append(f'(assert (= (* {name} {ref[rec[2]]}) {ref[rec[1]]}))')
                else:
                    line.append(f'(define-fun {name} () Real ({op} {ref[rec[1]]} {ref[rec[2]]}))')
                ref.append(name)
        for op, a, b in self.assertions:
            line.append(f'(assert ({op} {ref[a]} {ref[b]}))')
        line.append('(check-sat)')
        return '\n'.join(line)+'\n'


@dataclass
class Fan:
    first: tuple
    last: tuple
    end_normal: tuple
    cosine: int


class Folds:
    def __init__(self, faces, seed):
        self.c = c = Circuit()
        self.x = (c.one, c.zero, c.zero)
        self.z = (c.zero, c.zero, c.one)
        self.angles = {}
        # Reuse the rigorously isolated polygon constants of the v10 holonomy
        # model. The positive root of cot(pi/n) yields cos(alpha),sin(alpha)
        # by the rational half-angle formula.
        self.constants = []
        import sympy as sp
        from holonomy import coefficient
        for n in sorted(set(map(len, faces))):
            out, conditions = coefficient(n)
            const = sp.cot(sp.pi/n)
            if const.is_Rational:
                t = self.div(c.atom(int(const.p)), c.atom(int(const.q)))
            else:
                name = str(out)
                t = c.var(name)
                self.constants.extend(q.sexpr() for q in conditions)
            square = self.mul(t, t)
            denominator = self.add(c.one, square)
            self.angles[n] = (self.div(self.sub(c.one, square), denominator),
                              self.div(self.mul(c.two, t), denominator))
        self.known = {}
        for i, edge in enumerate(seed):
            t = c.var(f'seed{i}')
            square = self.mul(t, t)
            denominator = self.add(c.one, square)
            self.known[tuple(edge)] = (self.div(self.sub(c.one, square), denominator),
                                       self.div(self.mul(c.two, t), denominator))
        self.seed = seed
        self.lift_inputs = []
        self.compatibility = []

    def add(self,a,b): return self.c.calc('+',a,b)
    def sub(self,a,b): return self.c.calc('-',a,b)
    def mul(self,a,b): return self.c.calc('*',a,b)
    def div(self,a,b): return self.c.calc('/',a,b)
    def scale(self,k,u): return tuple(self.mul(k,x) for x in u)
    def plus(self,u,v): return tuple(self.add(x,y) for x,y in zip(u,v))
    def minus(self,u,v): return tuple(self.sub(x,y) for x,y in zip(u,v))
    def dot(self,u,v):
        return self.add(self.add(self.mul(u[0],v[0]),self.mul(u[1],v[1])),self.mul(u[2],v[2]))
    def cross(self,u,v):
        return tuple(self.sub(self.mul(u[(i+1)%3],v[(i+2)%3]),
                              self.mul(u[(i+2)%3],v[(i+1)%3])) for i in range(3))
    def rotate(self, axis, perp, cs):
        return self.plus(self.scale(cs[0],perp),self.scale(cs[1],self.cross(axis,perp)))

    def fan(self, faces, v, star, start, length):
        ray, n = self.x, self.z
        for k in range(length):
            _, b, f = star[(start+k)%len(star)]
            ray = self.rotate(n, ray, self.angles[len(faces[f])])
            if k+1 < length:
                n = self.rotate(ray, n, self.known[tuple(sorted((v,b)))])
        return Fan(self.x, ray, n, self.dot(self.x,ray))

    def align(self, fan, p, q):
        d = fan.cosine
        g = self.sub(self.c.one,self.mul(d,d))
        self.c.positive(g)
        u = self.minus(fan.last,self.scale(d,fan.first))
        w = self.cross(fan.first,fan.last)
        target_u, target_w = self.minus(q,self.scale(d,p)), self.cross(p,q)
        def apply(n):
            # End frames are orthogonal with column norms 1, sqrt(g), sqrt(g).
            return self.plus(self.scale(self.dot(fan.first,n),p),
                   self.plus(self.scale(self.div(self.dot(u,n),g),target_u),
                             self.scale(self.div(self.dot(w,n),g),target_w)))
        return apply(self.z),apply(fan.end_normal)

    def vertex(self, faces, v, star):
        c = self.c
        missing = [i for i,(a,_,_) in enumerate(star) if tuple(sorted((v,a))) not in self.known]
        k = len(missing)
        if not k:
            fan = self.fan(faces,v,star,0,len(star))
            normal = self.rotate(fan.last, fan.end_normal, self.known[tuple(sorted((v,star[0][0])))])
            for a,b in zip(fan.last+normal,self.x+self.z): c.eq(a,b)
            return
        fans = [self.fan(faces,v,star,i,((missing[(j+1)%k]-i)%len(star)) or len(star))
                for j,i in enumerate(missing)]
        rays = [self.x]
        if k == 1:
            for a,b in zip(fans[0].last,self.x): c.eq(a,b)
            poses = [(self.z,fans[0].end_normal)]
        else:
            rays.append(fans[0].last)
            if k == 2:
                c.eq(fans[0].cosine,fans[1].cosine)
                self.compatibility.append((v,fans[0].cosine,fans[1].cosine))
            elif k == 3:
                a,b,d = [f.cosine for f in fans]
                g = self.sub(c.one,self.mul(a,a))
                c.positive(g)
                u,w = self.sub(d,self.mul(a,b)),self.sub(b,self.mul(a,d))
                h = c.var(f'lift{v}')
                self.lift_inputs.append({'vertex':v,'name':f'lift{v}',
                                         'first_rays':[star[j][0] for j in missing]})
                det = self.sub(self.mul(g,self.sub(c.one,self.mul(d,d))),self.mul(w,w))
                c.eq(self.mul(h,h),det)
                total = self.plus(self.scale(u,rays[0]), self.plus(self.scale(w,rays[1]),
                                  self.scale(h,self.cross(*rays))))
                rays.append(tuple(self.div(val,g) for val in total))
            else:
                raise ValueError('More than three unknown folds')
            poses = [(self.z,fans[0].end_normal)] + [
                self.align(f, rays[j], rays[(j+1)%k]) for j,f in enumerate(fans) if j]
            # The first fan was used as the fixed coordinate frame.
            a = fans[0].cosine
            c.positive(self.sub(c.one,self.mul(a,a)))
        for j,i in enumerate(missing):
            edge = tuple(sorted((v,star[i][0])))
            prev,nxt = poses[j-1][1],poses[j][0]
            self.known[edge] = (self.dot(prev,nxt), self.dot(rays[j],self.cross(prev,nxt)))
            # Opposite oriented normals across an edge imply panel overlap.
            c.positive(self.add(c.one,self.known[edge][0]))


def compile_circuit(faces, *, compatibility_limit=None):
    started = monotonic()
    faces, stars, edges = topology(faces)
    plan = choose_plan(stars,edges)
    if plan is None:
        return None,dict(applicable=False, reason='no 0-, 1-, or 2-seed plan found',
                         compile_seconds=monotonic()-started)
    seed,steps,count = plan
    p = Folds(faces,seed)
    p.faces, p.stars = faces, stars
    checks = []
    processed = []
    for v,k in steps:
        p.vertex(faces,v,stars[v])
        processed.append((v,k))
        if k < 3:
            checks.append(len(p.lift_inputs))
            if compatibility_limit and len(checks) >= compatibility_limit:
                break
    p.processed=processed
    summary=dict(applicable=True, seeds=seed, successful_seed_sets_of_this_size=count,
                 edge_count=len(edges), folds_determined=len(p.known), steps=processed,
                 lift_count=len(p.lift_inputs), first_two_compatibility_lift_counts=checks[:2],
                 free_parameters=len(seed), scalar_field_constants=len(p.c.inputs)-len(seed)-len(p.lift_inputs),
                 gates=len(p.c.nodes), constraints=len(p.c.assertions)+len(p.constants),
                 completed_vertices=len(processed), total_vertices=len(stars),
                 covers_whole_fold_graph=len(processed)==len(stars), global_search_complete=False,
                 compile_seconds=monotonic()-started)
    return p,summary


def smt(p, division_free=True, sign_constraints=True):
    string=p.c.text(division_free=division_free)
    extra=[f'(assert {q})' for q in p.constants]
    if sign_constraints:
        from signs import predicates
        def name(i):
            op,*args=p.c.nodes[i]
            if op=='var':return args[0]
            if op=='int':return str(args[0]) if args[0]>=0 else f'(- {-args[0]})'
            return f'g{i}'
        # Both seed folds and every subsequently reconstructed fold enter the
        # same orientation-sensitive sign clauses. Prefixes use only known edges.
        sines={e:name(cs[1]) for e,cs in p.known.items()}
        cosines={e:name(cs[0]) for e,cs in p.known.items()}
        extra.extend(predicates(p.faces,p.stars,sines,cosines))
    return string.replace('(check-sat)', '\n'.join(extra)+'\n(check-sat)')

def tangent_smt(p):
    """Necessary query for a positive-dimensional family; UNSAT implies finiteness."""
    extra=[]
    names=[]
    derivatives=[]
    seeds=[]
    for j,(op,*args) in enumerate(p.c.nodes):
        if op=='int':
            v=args[0]
            name=str(v) if v>=0 else f'(- {-v})'
            der='0'
        elif op=='var':
            name=args[0]
            if name.startswith(('seed','lift')):
                der=f'd_{name}'
                extra.append(f'(declare-const {der} Real)')
                if name.startswith('seed'):seeds.append(der)
            else:der='0'
        else:
            name=f'g{j}'
            x,y=(names[k] for k in args)
            dx,dy=(derivatives[k] for k in args)
            if dx==dy=='0':
                der='0'
            else:
                der=f'd_g{j}'
                if op=='/':
                    extra.append(f'(declare-const {der} Real)')
                    extra.append(f'(assert (= (+ (* {der} {y}) (* {name} {dy})) {dx}))')
                else:
                    expr=f'({op} {dx} {dy})' if op in ('+','-') else f'(+ (* {dx} {y}) (* {x} {dy}))'
                    extra.append(f'(define-fun {der} () Real {expr})')
        names.append(name)
        derivatives.append(der)
    for op,x,y in p.c.assertions:
        if op=='=' and derivatives[x]!=derivatives[y]:
            extra.append(f'(assert (= {derivatives[x]} {derivatives[y]}))')
    if seeds:
        squares=[f'(* {u} {u})' for u in seeds]
        norm=squares[0] if len(squares)==1 else '(+ '+' '.join(squares)+')'
        extra.append(f'(assert (= {norm} 1))')
    else:
        extra.append('(assert false)')
    return smt(p).replace('(check-sat)', '\n'.join(extra)+'\n(check-sat)')



def main():
    parser=argparse.ArgumentParser(description=__doc__)
    source=parser.add_mutually_exclusive_group(required=True)
    source.add_argument('--case',type=int);source.add_argument('--input',type=Path)
    parser.add_argument('--smt',type=Path);parser.add_argument('--summary',type=Path)
    parser.add_argument('--first-checks',type=int)
    parser.add_argument('--tangent',action='store_true',help='query a necessary condition for an infinite family')
    args=parser.parse_args()
    if args.case:
        file=OUTPUTS/'srp-census-realizer-v12/inputs/pass81-candidates.jsonl'
        data=json.loads(file.read_text().splitlines()[args.case-1])
    else:
        data=json.loads(args.input.read_text())
    p,summary=compile_circuit(data['faces'],compatibility_limit=args.first_checks)
    if args.smt and p is not None:
        args.smt.write_text(tangent_smt(p) if args.tangent else smt(p))
    if args.summary:
        args.summary.write_text(json.dumps(summary,indent=2)+'\n')
    print(json.dumps(summary,indent=2))


if __name__=='__main__':main()
