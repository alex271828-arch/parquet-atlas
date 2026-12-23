"""Compile signed sphere lifts and all closing distances from a cyclic face list."""
from functools import lru_cache
from itertools import combinations
from pathlib import Path
import sys

from pivots import safe_pivot
from closure_pair import shortest
from tree import tree_plan, compile_tree

# Use the production gate builder only for metric construction and equations.
V13 = Path(__file__).resolve().parents[1] / 'regular-face-panel-folder-v13'
sys.path.insert(0, str(V13))
from compiler import topology
from transfers import alternating, compile_metric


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
                if alternating([len(faces[i]) for i in ids]):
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

    def best(self):
        frontier=[]
        for i,face in enumerate(self.panels):
            known,steps=self.grow(face)
            frontier.append((i,known,steps))
        for depth in range(3):
            full=[(self.score(i,steps),i,steps) for i,known,steps in frontier if known==self.full]
            if full:
                _,i,steps=min(full,key=lambda item:item[0])
                return dict(complete=True,face=i,seed_folds=[s['edge'] for s in steps if s['op']=='fold'],
                            witness=dict(reached_vertices=self.n,steps=steps))
            if depth==2:break
            next_layer={}
            for i,known,steps in frontier:
                for hinge in self.choices(known):
                    new_known,suffix=self.grow(known | self.panels[hinge['to_face']])
                    rows=steps+[hinge]+suffix
                    score=self.score(i,rows)
                    if new_known not in next_layer or score<next_layer[new_known][0]:
                        next_layer[new_known]=(score,i,new_known,rows)
            frontier=[(i,k,s) for _,i,k,s in next_layer.values()]
        return None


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


def compile_faces(cycles, *, include_all_degree_five=False, full_fold_tree=False, transfers=True):
    labels,faces,stars=normalize(cycles)
    if not include_all_degree_five and all(len(rows)==5 for rows in stars.values()):
        return dict(route='outside scope',status='skipped',reason='all vertices have degree five'),None
    sched=None if full_fold_tree else Geometry(faces,stars,transfers).best()
    if sched is None:
        plan=tree_plan(faces)
        plan['labels']=labels
        plan['normalized_faces']=faces
        return plan,compile_tree(faces,plan) if full_fold_tree else None
    circuit=compile_metric(faces,sched)
    closures=[r for r in circuit['closures'] if r['kind'] in ('joining_distance','fourth_neighbor')]
    folds=len(sched['seed_folds'])
    plan=dict(route='finite fold construction',status='planned',labels=labels,
              normalized_faces=faces,fold_count=folds,schedule=sched,height_count=len(circuit['heights']),
              closure_rows=len(closures),fourth_neighbor_rows=sum(r['kind']=='fourth_neighbor' for r in closures),
              first_closures=[dict(pair=r['edge'],step=r['step'],kind=r['kind'])
                              for r in sorted(closures,key=lambda r:(r['step'],r['edge']))[:4]],
              finite_fiber_proved=True,priority_closures=shortest(circuit),global_search_complete=False)
    return plan,circuit
