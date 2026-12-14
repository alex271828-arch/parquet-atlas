"""Forced identifications and supporting-plane tests for a partial convex surface."""
from collections import defaultdict
from functools import cache
from typing import NamedTuple

from parquet_f_cap_witnesses import oriented_faces
from parquet_hp_outer import ball
from parquet_layer_links import angle, dot, fold_id
from parquet_mixed_chains import REAL
from parquet_octagon_rim import RimVertex
from parquet_rim8_frames import neg, vector_id
from parquet_rim10_search_links import face_options, vector


class Facet(NamedTuple):
    ring: tuple
    word: tuple
    normal: tuple
    directions: tuple


@cache
def opposite(direction):
    return vector_id(neg(vector(direction)))


@cache
def fold(left, right):
    return fold_id(-dot(vector(left), vector(right)))


@cache
def _vector_balls(key):
    return tuple(map(ball, vector(key)))


@cache
def support_sign(normal, direction):
    enclosed = dot(_vector_balls(normal), _vector_balls(direction))
    if enclosed > 0:
        return 1
    if enclosed < 0:
        return -1
    return REAL.cmp(dot(vector(normal), vector(direction)), 0)


@cache
def fan(labels, normals):
    return RimVertex(labels, tuple(fold(a,b) for a,b in zip(normals,normals[1:])))


@cache
def angle_sum(labels):
    return sum(map(angle, labels))


def encode(facets):
    return tuple(Facet(tuple(r), tuple(w), vector_id(n), tuple(map(vector_id, ds)))
                 for r,w,n,ds in facets)


class Invalid(Exception):
    """A necessary condition for a convex face-to-face completion failed."""


def rotation(facet, word, directions):
    """Locate the proposed traversal on a facet with the same outward normal."""
    if directions[0] not in facet.directions or len(word) != len(facet.word):
        return None
    k = facet.directions.index(directions[0])
    if facet.word[k:] + facet.word[:k] != word:
        return None
    if facet.directions[k:] + facet.directions[:k] != directions:
        return None
    return k


class Surface:
    def __init__(self, facets):
        self.facets = facets
        self.by_normal = {f.normal: f for f in facets}
        assert len(self.by_normal) == len(facets)
        self.rays = defaultdict(dict)
        self.halfedges = {}
        sectors = defaultdict(dict)
        for i, face in enumerate(facets):
            ring = face.ring
            if len(ring) != len(set(ring)):
                raise Invalid("repeated facet vertex")
            for k, (a,b,d) in enumerate(zip(ring, ring[1:]+ring[:1], face.directions, strict=True)):
                if (a,b) in self.halfedges:
                    raise Invalid("duplicate directed edge")
                if (b,a) in self.halfedges and self.halfedges[b,a][1] != opposite(d):
                    raise Invalid("inconsistent shared-edge direction")
                self.halfedges[a,b] = (i,d)
                # At this stage all coincident rays must already have been glued.
                old_b = self.rays[a].setdefault(d,b)
                old_a = self.rays[b].setdefault(opposite(d),a)
                assert (old_a,old_b) == (a,b)
                sectors[a][ring[k-1]] = (b,face.word[k],face.normal)

        self.starts, self.ends = {}, {}
        for vertex, edges in sectors.items():
            if angle_sum(tuple(sorted(label for _,label,_ in edges.values()))) >= 2:
                raise Invalid("vertex angle budget")
            # Only the two boundary rays of this maximal facet can be tangent.
            for prev, (nxt, _, normal) in edges.items():
                for direction, neighbor in self.rays[vertex].items():
                    if neighbor not in (prev,nxt) and support_sign(normal,direction) >= 0:
                        raise Invalid("vertex supporting plane")

            starts = edges.keys() - {nxt for nxt,_,_ in edges.values()}
            used = set()
            for initial in sorted(starts):
                p = initial
                labels, normals = [], []
                while p in edges:
                    used.add(p)
                    p, label, normal = edges[p]
                    labels.append(label)
                    normals.append(normal)
                chain = fan(tuple(labels), tuple(normals))
                self.ends[initial,vertex] = chain
                self.starts[vertex,p] = chain
            if starts and len(used) != len(edges):
                raise Invalid("closed link alongside a second fan")
            if not starts:
                p = next(iter(edges))
                while p not in used:
                    used.add(p)
                    p = edges[p][0]
                if len(used) != len(edges):
                    raise Invalid("disconnected closed link")
        assert self.starts.keys() == self.ends.keys()

    def options(self, edge):
        i, direction = self.halfedges[edge]
        candidates = face_options(self.starts[edge], self.ends[edge], self.facets[i].normal, direction)
        if candidates is None:
            return None
        return tuple((normal,word,ds) for normal,word,ds in candidates
                     if normal not in self.by_normal or rotation(self.by_normal[normal],word,ds) is not None)

    def advance(self, edge, choice):
        a,b = edge
        normal, word, directions = choice
        facets = self.facets
        prior = self.by_normal.get(normal)
        new_rays = defaultdict(dict)
        if prior is None:
            start = max(self.rays)+1
            ring = (b,a,*range(start,start+len(word)-2))
            facets += (Facet(ring, word, normal, directions),)
            joins = []
            for j, (v,d) in enumerate(zip(ring,directions)):
                z = ring[(j+1) % len(ring)]
                for x,y,direction in ((v,z,d),(z,v,opposite(d))):
                    other = self.rays.get(x,{}).get(direction)
                    if other is not None and other != y:
                        joins.append((y,other))
                    new_rays[x][direction] = y
        else:
            k = rotation(prior,word,directions)
            assert k is not None
            joins = [(b,prior.ring[k]),(a,prior.ring[(k+1) % len(word)])]
            assert any(x != y for x,y in joins)
        if not joins:
            return facets

        # Merging two vertices can force their neighbors to merge as well.
        parents = {}
        rays = {}

        def root(v):
            while v in parents:
                v = parents[v]
            return v

        def outgoing(v):
            if v not in rays:
                rays[v] = self.rays.get(v,{}).copy()
                rays[v].update(new_rays.get(v,{}))
            return rays[v]

        while joins:
            x,y = map(root, joins.pop())
            if x == y:
                continue
            if x > y:
                x,y = y,x
            keep, other = outgoing(x), outgoing(y)
            parents[y] = x
            for direction, z in other.items():
                if direction in keep:
                    joins.append((keep[direction],z))
                else:
                    keep[direction] = z
        return tuple(f if parents.keys().isdisjoint(f.ring)
                     else f._replace(ring=tuple(map(root,f.ring))) for f in facets)


def _traversal(labels, following, opposite, root, best):
    """Canonical BFS with early lexicographic rejection of an inferior root."""
    order = [-1] * len(labels)
    order[root] = 0
    queue = [root]
    code = []
    tied = best is not None
    for i, dart in enumerate(queue):
        p, q = following[dart], opposite[dart]
        for target in (p,q):
            if order[target] < 0:
                order[target] = len(queue)
                queue.append(target)
        row = (labels[dart],order[p],order[q])
        if tied:
            if row > best[i]:
                return best
            tied = row == best[i]
        code.append(row)
    if len(code) != len(labels):
        raise ValueError("The face map is disconnected")
    return tuple(code)


def map_code(faces, seed=0):
    """Return the exact B-marked code, or the project canonical code with seed=None."""
    polygons = oriented_faces([(tuple(f[0]),tuple(f[1])) for f in faces])
    if seed is not None and sorted(polygons[seed][1]) != [3,6,6,6,6]:
        raise ValueError("The marked facet must be a B pentagon")
    best = None
    for reverse in (False,True):
        uses, labels, following, seed_darts = {}, [], [], []
        for i,(ring,word) in enumerate(polygons):
            if reverse:
                ring, word = ring[::-1], word[::-1]
            base = len(labels)
            for k,(a,b) in enumerate(zip(ring,ring[1:]+ring[:1])):
                uses[a,b] = base+k
                labels.append(word[k])
                following.append(base+(k+1)%len(ring))
                if i==seed and word[k]==3:
                    seed_darts.append(base+k)
        opposite = [uses[b,a] for a,b in uses]
        if len(opposite) != len(labels):
            raise ValueError("A directed edge occurs twice in the map")
        minimum = min(labels)
        roots = seed_darts if seed is not None else (i for i,k in enumerate(labels) if k==minimum)
        for root in roots:
            best = _traversal(labels,following,opposite,root,best)
    return best
