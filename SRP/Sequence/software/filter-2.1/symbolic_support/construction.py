"""Regular polygon coordinates, certified pivots and signed-distance equations."""
from collections import defaultdict
from functools import lru_cache
from itertools import combinations
from math import comb
from hashlib import sha256
import json

def orient(faces):
    """Check a connected closed combinatorial sphere and coherently orient its faces."""
    if not isinstance(faces,list) or any(not isinstance(f,list) for f in faces):
        raise ValueError('Expected a JSON list of face cycles')
    kinds={type(v) for f in faces for v in f}
    if kinds not in ({int},{str}):raise ValueError('Use uniformly integer or uniformly string labels')
    if not faces or any(len(f)<3 or len(set(f))!=len(f) for f in faces):
        raise ValueError('Expected face cycles with at least three distinct vertices')
    edges=defaultdict(list)
    links=defaultdict(lambda:defaultdict(list))
    for i,f in enumerate(faces):
        for j,b in enumerate(f):
            a,c=f[j-1],f[(j+1)%len(f)]
            edges[tuple(sorted((a,b)))].append((i,a<b))
            links[b][a].append(c)
            links[b][c].append(a)
    if any(len(v)!=2 for v in edges.values()) or len(links)-len(edges)+len(faces)!=2:
        raise ValueError('Expected a closed spherical 2-manifold')
    for link in links.values():
        if any(len(row)!=2 for row in link.values()): raise ValueError('Invalid vertex link')
        seen=set()
        stack=[next(iter(link))]
        while stack:
            v=stack.pop()
            if v not in seen:
                seen.add(v)
                stack.extend(link[v])
        if len(seen)!=len(link):raise ValueError('Disconnected vertex link')
    adj=defaultdict(list)
    for (i,s),(j,t) in edges.values():
        adj[i].append((j,s==t))
        adj[j].append((i,s==t))
    flip={0:False}
    todo=[0]
    while todo:
        i=todo.pop()
        for j,different in adj[i]:
            parity=flip[i]^different
            if j not in flip:
                flip[j]=parity
                todo.append(j)
            elif flip[j]!=parity:raise ValueError('Nonorientable input')
    if len(flip)!=len(faces):raise ValueError('Disconnected input')
    return [f[::-1] if flip[i] else f[:] for i,f in enumerate(faces)]

def topology(faces):
    faces=orient(faces); stars=defaultdict(dict)
    for i,f in enumerate(faces):
        for j,v in enumerate(f):
            a,b=f[(j+1)%len(f)],f[j-1]
            stars[v][a]=(b,i)
    ordered={}
    for v,star in stars.items():
        a=min(star); pairs=[]
        for _ in star:
            b,face=star[a];pairs.append((a,b,face));a=b
        if len(set(t[0] for t in pairs))!=len(star):raise ValueError('Vertex link does not close')
        ordered[v]=pairs
    edges=sorted({tuple(sorted((v,a))) for v,star in stars.items() for a in star})
    return faces,ordered,edges

def normalized(cycles):
    """Use integer vertex indices internally and retain their input labels."""
    if not isinstance(cycles,list) or any(not isinstance(f,list) for f in cycles):
        raise ValueError('Expected a list of face cycles')
    kinds={type(v) for f in cycles for v in f}
    if kinds not in ({int},{str}):
        raise ValueError('Use uniformly integer or uniformly string labels')
    labels = sorted({v for f in cycles for v in f})
    mapping = {v:i for i,v in enumerate(labels)}
    return [[mapping[v] for v in f] for f in cycles], labels

class Circuit:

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


class Folds:

    def __init__(self, faces, seed):
        self.c = c = Circuit()
        self.x = (c.one, c.zero, c.zero)
        self.z = (c.zero, c.zero, c.one)
        self.angles = {}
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

class PairFolds(Folds):

    def __init__(self,faces,seed):
        # Reuse the fan and seed construction, but supply corner constants for
        # every regular n-gon, including angles a CAS cannot put into radicals.
        super().__init__([],seed)
        self.corner_constants={}
        c=self.c
        for n in sorted(set(map(len,faces))):
            if n<3:
                raise ValueError('Every face must have at least three vertices')
            # Im((X+i)^n). Its n-1 simple roots are cot(j*pi/n), 1 <= j < n.
            # The largest is the physical half-angle constant cot(pi/n).
            coeff=[comb(n,k)*(-1)**((k-1)//2) if k%2 else 0 for k in range(1,n+1)]
            self.corner_constants[n]=dict(coefficients=coeff,selector='largest real root')
            t=c.one if n==4 else c.var(f'corner_{n}')
            square=self.mul(t,t)
            den=self.add(c.one,square)
            self.angles[n]=self.div(self.sub(c.one,square),den),self.div(self.mul(c.two,t),den)

def key(a,b):return tuple(sorted((a,b)))


class Bridge(PairFolds):

    def __init__(self,faces,stars,seed):
        super().__init__(faces,seed)
        self.faces=faces
        self.stars=stars
        self.processed=[]
        self.pos={}
        self.normals={}

    def norm_face(self,face_id):
        f=self.faces[face_id]
        a,b,c=(self.pos[v] for v in f[:3])
        # The oriented unit normal is the cross product of consecutive unit edges divided by sin(sector).
        s=self.angles[len(f)][1]
        return self.scale(self.div(self.c.one,s),self.cross(self.minus(b,a),self.minus(c,b)))

    def place_face(self,fi,a,b,n):
        f=self.faces[fi]
        i=f.index(a)
        if f[(i+1)%len(f)]!=b:raise ArithmeticError('oriented edge mismatch')
        self.normals[fi]=n
        d=self.minus(self.pos[b],self.pos[a])
        current=self.pos[b]
        alpha=self.angles[len(f)]
        for j in range(2,len(f)):
            d=self.rotate(n,d,(self.sub(self.c.zero,alpha[0]),alpha[1]))
            current=self.plus(current,d)
            self.pos.setdefault(f[(i+j)%len(f)],current)

    def cross_face(self,fi,fj,a,b):
        # fi traverses a->b. fj traverses b->a.
        directed=self.faces[fi]
        if directed[(directed.index(a)+1)%len(directed)]!=b:a,b=b,a
        axis=self.minus(self.pos[b],self.pos[a])
        co,sn=self.known[key(a,b)]
        n=self.rotate(axis,self.normals[fi],(co,self.sub(self.c.zero,sn)))
        self.place_face(fj,b,a,n)

class Fragment(Bridge):

    def intrinsic(self,n):
        if n not in self.coords_by_size:
            zero,one=self.c.zero,self.c.one
            x=y=dy=zero;dx=one
            ca,sa=self.angles[n]
            out=[]
            for _ in range(n):
                out.append((x,y))
                x,y=self.add(x,dx),self.add(y,dy)
                dx,dy=self.sub(self.sub(zero,self.mul(ca,dx)),self.mul(sa,dy)),self.sub(self.mul(sa,dx),self.mul(ca,dy))
            self.coords_by_size[n]=out
        return self.coords_by_size[n]

    def chord(self,n,gap):
        if gap==1:return self.c.one
        if gap==2:return self.mul(self.c.two,self.sub(self.c.one,self.angles[n][0]))
        x,y=self.intrinsic(n)[gap]
        return self.add(self.mul(x,x),self.mul(y,y))

    def length(self,a,b):
        spec=self.lengths.get(key(a,b))
        if spec is None:raise ValueError('Unknown chord')
        return self.chord(*spec)

    def affine_panel(self,fi,ids):
        f=self.faces[fi];local=self.intrinsic(len(f))
        a,b,c=(local[f.index(v)] for v in ids)
        def cross(x,y):return self.sub(self.mul(x[0],y[1]),self.mul(x[1],y[0]))
        def sub(x,y):return tuple(self.sub(a,b) for a,b in zip(x,y))
        ab,ac=sub(b,a),sub(c,a);det=cross(ab,ac)
        # The three distinct vertices of a regular polygon are noncollinear.
        P,Q,R=(self.pos[v] for v in ids)
        e,g=self.minus(Q,P),self.minus(R,P)
        for j,v in enumerate(f):
            if v in self.pos:continue
            d=sub(local[j],a)
            self.pos[v]=self.plus(P,self.plus(self.scale(self.div(cross(d,ac),det),e),
                                              self.scale(self.div(cross(ab,d),det),g)))
        self.normals[fi]=self.norm_face(fi)

def edge(a, b):
    return tuple(sorted((a, b)))


class FoldConstruction(Fragment):

    def __init__(self, cycles, schedule):
        indexed, self.labels = normalized(cycles)
        faces, stars, _ = topology(indexed)
        Bridge.__init__(self, faces, stars, [])
        self.index = {v: j for j, v in enumerate(self.labels)}
        self.coords_by_size = {}
        self.chord = lru_cache(None)(self.chord)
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

def alternating(sizes):
    return (len(sizes)==4 and sizes[:2]==sizes[2:] and
            2*(sizes[0]+sizes[1]) != sizes[0]*sizes[1])


class ProperConstruction(FoldConstruction):
    def contact_step(self,v,given):
        from .proper_lifts import proper_contact_hypotheses
        proper_contact_hypotheses(self.faces,self.stars,v,given,set(self.pos))
        star=self.stars[v]
        if not alternating([len(self.faces[j]) for _,_,j in star]):
            raise ValueError('Unverified four-bar transfer')
        pair=next((i for i in range(4) if {star[i][2],star[(i+1)%4][2]}==set(given)),None)
        if pair is None or any(not set(self.faces[j])<=self.pos.keys() for j in given):
            raise ValueError('Transfer requires two placed consecutive faces')
        a,b,c,d=[star[(pair+i)%4][0] for i in range(4)]
        origin=self.pos[v]
        A,B,C=(self.minus(self.pos[w],origin) for w in (a,b,c))
        axis=self.plus(A,C)
        g=self.dot(axis,axis)
        self.c.positive(g)
        q=self.div(self.mul(self.c.two,self.dot(axis,B)),g)
        target=self.plus(origin,self.minus(self.scale(q,axis),B))
        if d in self.pos:
            for actual,required in zip(self.pos[d],target):
                self.c.eq(actual,required)
        else:
            self.pos[d]=target
            self.construction.update(edge(d,w) for w in (v,a,c))
        for prev,next_,j in star:
            before=set(self.pos)
            if set(self.faces[j])-before:
                self.affine_panel(j,[v,prev,next_])
                self.mark_new_chords(j,before,[v,prev,next_])


def compile_metric(faces,schedule):
    system=ProperConstruction(faces,schedule)
    system.run()
    closures=system.closures()
    # Retain gate numbers for all prescribed cofacial distances. These give
    # exact Gram coefficients outside the small quadratic-field fast path.
    chord_gates = [[a,b,system.length(a,b)] for a,b in sorted(system.lengths)]
    return dict(face_chord_gates=chord_gates,schema='srp-proper-fold-circuit-v1',faces_sha256=sha256(
                json.dumps(faces,separators=(',',':')).encode()).hexdigest(),
                labels=system.labels,positions=[system.pos[i] for i in range(len(system.labels))],
                nodes=system.c.nodes,assertions=list(dict.fromkeys(system.c.assertions)),
                heights=system.lift_inputs,seed_edges=system.seed_edges,corner_constants=system.corner_constants,
                closures=closures,gauge=dict(face=schedule['face'],fixed_face_normal=[0,0,1]))

