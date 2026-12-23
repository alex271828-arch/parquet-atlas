"""Compile a finite placement schedule into fold coordinates and shared-sheet distance closures."""
from collections import defaultdict
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
V12 = HERE.parent / 'regular-face-fold-intersections-v12'
sys.dont_write_bytecode = True
sys.path.insert(0, str(V12 / 'experiments/pentagon-fragment'))
from fold_fragment import Fragment
from contact_bridge import Bridge
from plan import normalized, topology


def edge(a, b):
    return tuple(sorted((a, b)))


class FoldConstruction(Fragment):
    """Regular faces use exact affine coordinates. Sphere heights remain signed unknowns."""

    def __init__(self, cycles, schedule):
        indexed, self.labels = normalized(cycles)
        faces, stars, _ = topology(indexed)
        Bridge.__init__(self, faces, stars, [])
        self.index = {v: j for j, v in enumerate(self.labels)}
        self.coords_by_size = {}
        self.lengths = {}
        self.face_chords = defaultdict(list)
        self.arrival = {}
        self.construction = set()
        self.fourth = {}
        self.schedule = schedule
        self.seed_edges = []
        self.step = -1
        for j, face in enumerate(faces):
            for a, b in combinations(range(len(face)), 2):
                key = edge(face[a], face[b])
                gap = min(b-a, len(face)+a-b)
                self.face_chords[key].append((j, len(face), gap))
                self.lengths.setdefault(key, (len(face), gap))

    def place_seed(self, row):
        fi, fj = row['from_face'], row['to_face']
        a,b = (self.index[v] for v in row['edge'])
        key = edge(a,b)
        for idx in (fi,fj):
            f = self.faces[idx]
            if not any(edge(v,f[(j+1)%len(f)])==key for j,v in enumerate(f)):
                raise ValueError('Fold must join actual adjacent faces')
        if not set(self.faces[fi]) <= self.pos.keys():
            raise ValueError('The source face of a fold is not fully placed')
        i = len(self.seed_edges)
        co = self.c.node(('seedcos',i))
        si = self.c.node(('seedsin',i))
        self.c.eq(self.add(self.mul(co,co),self.mul(si,si)),self.c.one)
        self.known[key] = co,si
        self.seed_edges.append(row['edge'])
        self.normals[fi] = self.norm_face(fi)
        self.cross_face(fi,fj,a,b)

    def contact_step(self, v, given):
        # Two adjacent sectors determine three consecutive rays (A,B,C).
        # At a proper (3,5,3,5) contact the half-turn about A+C maps B to D.
        # The other spherical linkage branch overlaps opposite panel interiors.
        star = self.stars[v]
        sizes = tuple(len(self.faces[fi]) for _,_,fi in star)
        if sizes not in ((3,5,3,5),(5,3,5,3)):
            raise ValueError('Unsupported contact')
        if any(not set(self.faces[fi]) <= self.pos.keys() for fi in given):
            raise ValueError('The two adjacent contact faces must be placed')
        offset = next((j for j in range(4)
                       if {star[j][2],star[(j+1)%4][2]}==set(given)),None)
        if offset is None:
            raise ValueError('The contact faces must be consecutive')
        a,b,c,d = [star[(offset+j)%4][0] for j in range(4)]
        origin = self.pos[v]
        A,B,C = [self.minus(self.pos[w],origin) for w in (a,b,c)]
        axis = self.plus(A,C)
        gg = self.dot(axis,axis)
        self.c.positive(gg)
        scalar = self.div(self.mul(self.c.two,self.dot(axis,B)),gg)
        target = self.plus(origin,self.minus(self.scale(scalar,axis),B))
        if d in self.pos:
            for i,j in zip(self.pos[d],target):
                self.c.eq(i,j)
        else:
            self.pos[d] = target
            self.construction.update(edge(d,w) for w in (v,a,c))
        for p,q,fi in star:
            if set(self.faces[fi]) - self.pos.keys():
                anchors = [v,p,q]
                before = set(self.pos)
                self.affine_panel(fi,anchors)
                self.mark_new_chords(fi,before,anchors)

    def mark_new_chords(self, fi, before, anchors):
        # A panel deployment fixes distances among new vertices and its defining
        # anchors. A pre-existing vertex outside that anchor set supplies a genuine
        # joining condition and its row must remain visible as such.
        fresh = set(self.faces[fi])-before
        self.construction.update(edge(a,b) for a in fresh for b in fresh|set(anchors) if a!=b)

    def sphere(self, v, ids):
        if len(set(ids))!=3 or any(i not in self.pos for i in ids) or v in self.pos:
            raise ValueError('A signed sphere lift needs three distinct placed anchors and a new vertex')
        a,b,c = (self.pos[j] for j in ids)
        e = self.minus(b,a)
        f = self.minus(c,a)
        normal = self.cross(e,f)
        def pivot(i,j):
            if edge(ids[i],ids[j]) in self.lengths:
                return self.length(ids[i],ids[j])
            x = self.minus(self.pos[ids[i]],self.pos[ids[j]])
            return self.dot(x,x)
        aa,bb,cc = pivot(0,1),pivot(0,2),pivot(1,2)
        ab = self.div(self.sub(self.add(aa,bb),cc),self.c.two)
        ra,rb,rc = [self.length(v,w) for w in ids]
        m = self.div(self.add(self.sub(ra,rb),aa),self.c.two)
        n = self.div(self.add(self.sub(ra,rc),bb),self.c.two)
        g = self.sub(self.mul(aa,bb),self.mul(ab,ab))
        self.c.positive(g)
        r = self.sub(self.mul(bb,m),self.mul(ab,n))
        s = self.sub(self.mul(aa,n),self.mul(ab,m))
        tangent = self.plus(self.scale(r,e),self.scale(s,f))
        rad = self.sub(self.sub(self.mul(ra,g),self.mul(m,r)),self.mul(n,s))
        h = self.c.var(f'height{v}')
        self.c.eq(self.mul(h,h),rad)
        for w in self.pos:
            key = edge(v,w)
            if w in ids or key not in self.lengths:
                continue
            delta = self.minus(self.pos[w],a)
            constant = self.sub(self.mul(self.c.two,self.dot(tangent,delta)),
                                self.mul(g,self.sub(self.add(ra,self.dot(delta,delta)),self.length(v,w))))
            coefficient = self.mul(self.c.two,self.dot(normal,delta))
            signed = self.add(constant,self.mul(coefficient,h))
            norm = self.sub(self.mul(constant,constant),self.mul(self.mul(coefficient,coefficient),rad))
            self.fourth[key] = dict(constant=constant,coefficient=coefficient,signed=signed,norm=norm,
                                    node=h,radicand=rad,centers=[self.labels[i] for i in ids],
                                    vertex=self.labels[v],extra_center=self.labels[w])
        self.pos[v] = self.plus(a,self.scale(self.div(self.c.one,g),
                                             self.plus(tangent,self.scale(h,normal))))
        self.lift_inputs.append(dict(name=f'height{v}',vertex=self.labels[v],node=h,radicand=rad,
                                     centers=[self.labels[w] for w in ids],step=self.step))
        self.construction.update(edge(v,w) for w in ids)

    def run(self):
        plan = self.schedule
        base = plan['face']
        a,b = self.faces[base][:2]
        self.pos[a],self.pos[b] = (self.c.zero,)*3,self.x
        self.place_face(base,a,b,self.z)
        self.arrival.update((v,-1) for v in self.pos)
        self.construction.update(edge(v,w) for v,w in combinations(self.faces[base],2))
        witness = plan['witness']
        for self.step,row in enumerate(witness['steps']):
            before = set(self.pos)
            op = row['op']
            if op=='fold':
                self.place_seed(row)
                generated_face = row['to_face']
                anchors = [self.index[v] for v in row['edge']]
            elif op=='panel':
                generated_face = row['face']
                refs = [self.index[v] for v in row['anchors']]
                if len(set(refs))!=3 or not set(refs)<=before.intersection(self.faces[generated_face]):
                    raise ValueError('A panel needs three distinct placed vertices of that face')
                self.affine_panel(generated_face,refs)
                anchors = refs
            elif op=='three_spheres':
                self.sphere(self.index[row['vertex']],[self.index[v] for v in row['anchors']])
                generated_face = None
            elif op=='contact':
                self.contact_step(self.index[row['vertex']],row['faces'])
                generated_face = None
            else:
                raise ValueError(f'Unknown construction step {op}')
            if generated_face is not None:
                self.mark_new_chords(generated_face,before,anchors)
            for v in self.pos.keys()-before:
                self.arrival[v] = self.step
        if self.seed_edges!=plan['seed_folds'] or set(self.pos)!=set(range(len(self.labels))):
            raise ValueError('Schedule does not cover the whole body with its declared folds')

    def closures(self):
        rows = []
        for key,uses in self.face_chords.items():
            v,w = key
            delta = self.minus(self.pos[v],self.pos[w])
            lhs = self.dot(delta,delta)
            step = max(self.arrival[v],self.arrival[w])
            first_vertex = v if self.arrival[v]>=self.arrival[w] else w
            previous_neighbors = [self.labels[a] for a in range(len(self.labels))
                                  if self.arrival[a]<step and edge(a,first_vertex) in self.face_chords]
            for j,(fi,n,gap) in enumerate(uses):
                rhs = self.chord(n,gap)
                row = dict(face=fi,edge=[self.labels[v],self.labels[w]],lhs=lhs,rhs=rhs,
                           step=step,polygon_size=n,cyclic_gap=gap,previous_neighbors=previous_neighbors)
                if j:
                    kind = 'duplicate_face'
                elif key in self.fourth:
                    kind = 'fourth_neighbor'
                    row.update(self.fourth[key])
                elif key in self.construction:
                    kind = 'construction'
                else:
                    kind = 'joining_distance'
                row['kind'] = kind
                rows.append(row)
                self.c.eq(lhs,rhs)
        return rows


def compile_system(faces, schedule):
    """Return a JSON-ready exact circuit in the fixed gauge of the schedule's starting face."""
    model = FoldConstruction(faces,schedule)
    model.run()
    rows = model.closures()
    source = json.dumps(faces,separators=(',',':')).encode()
    return dict(schema='srp-panel-fold-circuit-v13',faces_sha256=sha256(source).hexdigest(),
                labels=model.labels,positions=[model.pos[i] for i in range(len(model.labels))],
                nodes=model.c.nodes,assertions=list(dict.fromkeys(model.c.assertions)),
                heights=model.lift_inputs,seed_edges=model.seed_edges,
                corner_constants=model.corner_constants,closures=rows,
                gauge=dict(face=schedule['face'],first_edge=[model.labels[i] for i in model.faces[schedule['face']][:2]],
                           fixed_face_normal=[0,0,1]),
                scope='All prescribed regular-face chords and signed lifts; full body predicates are imposed by the finisher.')


def equation_text(model):
    """Show the closure schedule and every scalar gate needed to reproduce the equations."""
    names = {'fourth_neighbor':'three-sphere placement with an additional known distance',
             'joining_distance':'remaining assembly distance',
             'construction':'distance on a placed face or to a sphere anchor',
             'duplicate_face':'distance imposed by an additional face'}
    text = ['Panel fold equations', f"Starting face {model['gauge']['face']} with its first edge along +x and normal +z."]
    for i,edge_id in enumerate(model['seed_edges']):
        text.append(f'Fold {i} on {edge_id}: C{i}^2 + S{i}^2 = 1 (full signed circle).')
    for lift in model['heights']:
        text.append(f"Step {lift['step']}: vertex {lift['vertex']} from {lift['centers']}, "
                    f"g{lift['node']}^2 = g{lift['radicand']} (both signs, zero allowed).")
    text.append('')
    text.append('Closing distances in arrival order')
    for row in sorted(model['closures'],key=lambda z:(z['step'],z['face'])):
        if row['kind'] in ('construction','duplicate_face'):
            continue
        text.append(f"Step {row['step']}, face {row['face']}, vertices {row['edge']}: "
                    f"g{row['lhs']} = g{row['rhs']} ({names[row['kind']]}).")
        if row['kind']=='fourth_neighbor':
            text.append(f"  Same signed height: g{row['constant']} + g{row['coefficient']}*g{row['node']} = 0. "
                        f"Earlier necessary equation: g{row['norm']} = 0.")
    text.append('')
    text.append('Exact scalar gates')
    for i,(op,*args) in enumerate(model['nodes']):
        if op=='int':
            form=str(args[0])
        elif op=='var':
            form=args[0]
        elif op in ('seedcos','seedsin'):
            form=('C' if op=='seedcos' else 'S')+str(args[0])
        else:
            form=f'g{args[0]} {op} g{args[1]}'
        text.append(f'g{i} = {form}')
    text.append('')
    text.append('All assertions')
    text.extend(f'g{a} {op} g{b}' for op,a,b in model['assertions'])
    for n,constant in model['corner_constants'].items():
        text.append(f"corner_{n} is the {constant['selector']} of coefficient list {constant['coefficients']} (descending powers).")
    return '\n'.join(text)+'\n'
