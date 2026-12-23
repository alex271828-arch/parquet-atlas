"""Build and rank single-hinge complete placement schedules on one input map."""
from functools import lru_cache
from itertools import combinations
from flint import arb, ctx
from .construction import alternating, topology

PAIRS = ((0, 1), (0, 2), (1, 2))

@lru_cache(None)
@ctx.workprec(160)
def chord(n, gap):
    if gap == 1:
        return arb(1)
    # Retain exact integral distances so more equality pivots can be certified.
    exact = {(4, 2): 2, (6, 2): 3, (6, 3): 4}
    if (n, gap) in exact:
        return arb(exact[n, gap])
    theta = arb.pi()/n
    return ((gap*theta).sin()/theta.sin())**2

def _chord_kind(a, b, dist):
    value = dist.get((a, b))
    if value is None:
        value = dist.get((b, a))
    if value is None:
        return None
    n, gap = value
    gap = min(gap % n, -gap % n)
    if gap == 0:
        raise ValueError('A chord between distinct vertices must have positive length')
    return (3, 1) if gap == 1 else (n, gap)


@lru_cache(maxsize=8192)
def _certificate(target_kinds, center_kinds):
    radii2 = [chord(*kind) for kind in target_kinds]
    if len(set(target_kinds)) == 1 or radii2[0] == radii2[1] == radii2[2]:
        # Distinct points on one sphere cannot be collinear.
        return 'three equal radii'

    squared = [None if kind is None else chord(*kind) for kind in center_kinds]
    if all(d is not None for d in squared):
        ab, ac, bc = squared
        gram4 = 4 * ab * ac - (ab + ac - bc) * (ab + ac - bc)
        if gram4 > 0:
            return 'positive center triangle'

    for middle in range(3):
        incident = [(a if b == middle else b, d) for (a, b), d in zip(PAIRS, squared)
                    if d is not None and middle in (a, b)]
        if len(incident) != 2:
            continue
        (a, da), (b, db) = incident
        # Distinct collinear points equidistant from the middle center must
        # be opposite ends of a diameter about it. Apply the midpoint identity.
        if da == db and not (radii2[a] + radii2[b] - 2*(radii2[middle] + da)).contains(0):
            return 'midpoint incompatibility'
    return None


def safe_pivot(centers, target, dist):
    """Return a coverage-safe lift reason, or None when collinearity remains possible.

    dist maps pairs of vertex labels to regular-polygon chord types (n, gap).
    Each entry must be a proved squared-distance constraint encoded as a chord type.
    The argument uses distinctness of vertices in a proper realization.
    """
    if len(centers) != 3 or len({*centers, target}) != 4:
        return None
    radii = tuple(_chord_kind(target, v, dist) for v in centers)
    if any(kind is None for kind in radii):
        return None
    pairs = tuple(_chord_kind(centers[i], centers[j], dist) for i, j in PAIRS)
    return _certificate(radii, pairs)

def mask_of(indices):
    return sum(1 << i for i in indices)


def vertices(mask):
    while mask:
        bit = mask & -mask
        yield bit.bit_length() - 1
        mask ^= bit


class Geometry:

    def __init__(self, faces, stars, transfers):
        self.faces = faces
        self.n = len(set().union(*faces))
        self.full = (1 << self.n) - 1
        self.panels = [mask_of(f) for f in faces]
        self.contacts=[]
        if transfers:
            for v,star in stars.items():
                ids=[i for _,_,i in star]
                if (alternating([len(faces[i]) for i in ids]) and
                    all(set(faces[ids[j]]) & set(faces[ids[j+2]]) == {v} for j in range(2))):
                    patch=0
                    for i in ids:patch |= self.panels[i]
                    for i,j in zip(ids,ids[1:]+ids[:1]):
                        self.contacts.append((v,i,j,patch,self.panels[i] | self.panels[j]))
        self.dist = {}
        edges = {}
        for i, f in enumerate(faces):
            for j, k in combinations(range(len(f)), 2):
                key = tuple(sorted((f[j], f[k])))
                gap = min(k-j, len(f)+j-k)
                self.dist.setdefault(key, (len(f), gap))
                if gap == 1:
                    edges.setdefault(key, []).append(i)
        if any(len(ids) != 2 for ids in edges.values()):
            raise ValueError('A sphere must have two incident faces at each edge')
        self.hinges = [(a, b, edge) for edge, pair in edges.items() for a,b in (pair,pair[::-1])]
        self.neighbors = [0] * self.n
        for v, w in self.dist:
            self.neighbors[v] |= 1 << w
            self.neighbors[w] |= 1 << v
        self.pivots = []
        for v, nb in enumerate(self.neighbors):
            choices = []
            for anchors in combinations(vertices(nb), 3):
                required = mask_of(anchors)
                reason = safe_pivot(anchors, v, self.dist)
                if reason:
                    prescribed = sum(e in self.dist for e in combinations(anchors,2))
                    choices.append((-prescribed, anchors, required, reason))
            self.pivots.append(sorted(choices))
        # Every operation is monotone in placed vertices; cache equivalent prefixes.
        self.grow = lru_cache(None)(self._grow)

    def _grow(self, known):
        rows = []
        while known != self.full:
            for i, panel in enumerate(self.panels):
                if panel & ~known and (known & panel).bit_count() >= 3:
                    anchors = list(vertices(known & panel))[:3]
                    rows.append(dict(op='panel',face=i,anchors=anchors))
                    known |= panel
                    break
            else:
                contact=next(((v,i,j,patch) for v,i,j,patch,required in self.contacts
                              if patch & ~known and required & known == required),None)
                if contact:
                    v,i,j,patch=contact
                    rows.append(dict(op='contact',vertex=v,faces=[i,j],patch=patch))
                    known |= patch
                    continue
                available = []
                for v in vertices(self.full ^ known):
                    nb = self.neighbors[v] & known
                    if nb.bit_count() < 3:
                        continue
                    for neg_prescribed, anchors, required, reason in self.pivots[v]:
                        if required & known == required:
                            available.append((-nb.bit_count(), neg_prescribed, v, anchors, reason))
                            break
                if not available:
                    break
                _, _, v, centers, why = min(available)
                rows.append(dict(op='three_spheres',vertex=v,anchors=list(centers),pivot_certificate=why))
                known |= 1 << v
        return known, rows

    def choices(self, known):
        for parent, child, e in self.hinges:
            child_mask = self.panels[child]
            if self.panels[parent] & ~known or not child_mask & ~known:
                continue
            # Three placed corners would already have triggered a panel step.
            if (known & child_mask).bit_count() == 2:
                yield dict(op='fold',edge=list(e),from_face=parent,to_face=child)

    def score(self, base, steps):
        """Rank schedules by the number of sign choices before unused distances arise."""
        known = self.panels[base]
        heights = 0
        first = []
        for s in steps:
            if s['op']=='three_spheres':
                v=s['vertex']
                heights+=1
                extra=(known & self.neighbors[v]).bit_count()-3
                known |= 1 << v
            elif s['op']=='contact':
                face=s['patch']
                extra=sum(((self.neighbors[v] & known) & ~face).bit_count() for v in vertices(face & ~known))
                known |= face
            else:
                face=self.panels[s['face'] if s['op']=='panel' else s['to_face']]
                extra=sum(((self.neighbors[v] & known) & ~face).bit_count() for v in vertices(face & ~known))
                known |= face
            first.extend([heights] * min(extra,2-len(first)))
        first += [self.n+1]*(2-len(first))
        return first[1],first[0],heights,len(steps),base


def normalize(cycles):
    if not isinstance(cycles,list) or not cycles or any(not isinstance(f,list) or len(f)<3 for f in cycles):
        raise ValueError('Expected cyclic face lists')
    if any(type(v) not in (int,str) for f in cycles for v in f) or any(len(f)!=len(set(f)) for f in cycles):
        raise ValueError('Expected distinct integer or string vertex labels within each face')
    labels=sorted({v for f in cycles for v in f},key=lambda x:(isinstance(x,str),x))
    index={v:i for i,v in enumerate(labels)}
    faces, stars, edges=topology([[index[v] for v in f] for f in cycles])
    if len(labels)-len(edges)+len(faces)!=2:
        raise ValueError('Expected a combinatorial sphere')
    return labels,[list(f) for f in faces],stars

def schedules(faces):
    labels,faces,stars=normalize(faces)
    g=Geometry(faces,stars,True)
    choices={}
    total=0
    for base,mask in enumerate(g.panels):
        known,prefix=g.grow(mask)
        if known==g.full:continue
        for hinge in g.choices(known):
            final,suffix=g.grow(known|g.panels[hinge['to_face']])
            if final!=g.full:continue
            total+=1
            steps=prefix+[hinge]+suffix
            score=g.score(base,steps)
            key=tuple(sorted(hinge['edge']))
            schedule=dict(complete=True,face=base,seed_folds=[hinge['edge']],
                          witness=dict(reached_vertices=g.n,steps=steps))
            if key not in choices or score<choices[key][0]:choices[key]=(score,schedule)
    return faces,sorted(choices.values(),key=lambda x:x[0]),total

