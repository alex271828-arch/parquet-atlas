"""Check finite constructions over up to two free folds. This is an incidence test."""
import argparse
from collections import Counter, defaultdict
from functools import lru_cache
from itertools import combinations
import json
from pathlib import Path
import sys
from time import perf_counter

HERE = Path(__file__).resolve().parent
V12 = HERE.parents[1]
sys.path.insert(0, str(V12 / 'planner'))
from plan import normalized, topology


class PanelCore:
    def __init__(self, cycles, allow_triangles=False):
        indexed, self.labels = normalized(cycles)
        faces, stars, edges = topology(indexed)
        self.core = frozenset(v for face in faces if len(face) >= 4 for v in face)
        self.available = frozenset(stars) if allow_triangles else self.core
        self.faces = {i: frozenset(f) for i, f in enumerate(faces) if set(f) <= self.available}
        self.panels = [f for f in self.faces.values() if len(f) >= 4]
        self.chords = {v: set() for v in self.available}
        for f in self.faces.values():
            for v in f:
                self.chords[v].update(f - {v})

        contacts = []
        for v, star in stars.items():
            ids = [j for _, _, j in star]
            sizes = tuple(len(faces[j]) for j in ids)
            if sizes in ((3,5,3,5),(5,3,5,3)) and all(j in self.faces for j in ids):
                contacts.append((v, ids))
        self.contacts = contacts
        self.unit_neighbors = {v: set() for v in stars}
        for a, b in edges:
            self.unit_neighbors[a].add(b)
            self.unit_neighbors[b].add(a)
            # An edge can join core vertices while both of its incident triangles
            # contain an outside vertex. Its unit length is still prescribed.
            if a in self.available and b in self.available:
                self.chords[a].add(b)
                self.chords[b].add(a)

        incidences = defaultdict(list)
        for i in self.faces:
            f = faces[i]
            for a, b in zip(f, f[1:]+f[:1]):
                incidences[tuple(sorted((a,b)))].append(i)
        self.hinges = [(i,j,e) for e, ids in incidences.items() if len(ids)==2
                       for i,j in (ids, ids[::-1])]
        self.patches = []
        for _, ids in contacts:
            self.patches.append((frozenset().union(*(self.faces[i] for i in ids)),
                                 [(self.faces[a],self.faces[b]) for a,b in zip(ids,ids[1:]+ids[:1])]))
        # Cache only within this instance, so unrelated face lists do not retain each other's state.
        self.close = lru_cache(maxsize=None)(self.close)

    def close(self, initial):
        """Apply monotonically available panel, spherical contact and sphere-intersection steps."""
        known = initial
        while True:
            following = set(known)
            for f in self.panels:
                if len(known & f) >= 3:
                    following.update(f)
            for patch, pairs in self.patches:
                if not patch <= known and any(a <= known and b <= known for a,b in pairs):
                    following.update(patch)
            following.update(v for v in self.available-known if len(self.chords[v] & known) >= 3)
            if following == known:
                return known
            known = frozenset(following)

    def contact_start(self):
        """Original family: one alternating contact and one adjacent ordinary hinge."""
        best = 0
        for v, ids in self.contacts:
            patch = frozenset().union(*(self.faces[i] for i in ids))
            for i,j,e in self.hinges:
                if i in ids and j not in ids and v not in e and not self.faces[j] <= patch:
                    size = len(self.core & self.close(patch | self.faces[j]))
                    best = max(best,size)
                    if best == len(self.core):
                        return best
        return best

    def any_start(self):
        """Fix one face, then spend only genuine edge fold parameters as needed."""
        if not self.core:
            return dict(complete=False, max_reached=0, seed_folds=None, face=None)
        best = (0,None,None)
        todo = [(self.close(f),i,()) for i,f in self.faces.items()]
        seen = set()
        # Reaching the same known set with fewer folds dominates a more expensive path.
        for budget in range(3):
            later = []
            for known,i,folds in todo:
                if known in seen:
                    continue
                seen.add(known)
                size = len(self.core & known)
                if size > best[0]:
                    best = (size,i,folds)
                if self.core <= known:
                    break
                if budget < 2:
                    for a,b,e in self.hinges:
                        if self.faces[a] <= known and not self.faces[b] <= known:
                            later.append((self.close(known | self.faces[b]),i,folds+(e,)))
            if best[0] == len(self.core):
                break
            todo = later
        size,i,folds = best
        return dict(complete=size==len(self.core), max_reached=size, face=i,
                    seed_folds=None if folds is None else [[self.labels[a],self.labels[b]] for a,b in folds])

    def witness(self, plan):
        """Record a concrete, label-preserving construction for the winning folds."""
        if not plan['complete']:
            return None
        base = plan['face']
        known = self.faces[base]
        steps = []
        internal_labels = {label:i for i,label in enumerate(self.labels)}
        for supplied in [*plan['seed_folds'],None]:
            expected = self.close(known)
            while known != expected:
                for j,f in self.faces.items():
                    if len(f-known) and len(f & known) >= 3:
                        anchors = sorted(f & known)[:3]
                        steps.append(dict(op='panel',face=j,anchors=[self.labels[v] for v in anchors]))
                        known = known | f
                        break
                else:
                    for v,ids in self.contacts:
                        patch = frozenset().union(*(self.faces[j] for j in ids))
                        starting = next(((a,b) for a,b in zip(ids,ids[1:]+ids[:1])
                                         if self.faces[a]<=known and self.faces[b]<=known),None)
                        if patch <= known or starting is None:
                            continue
                        steps.append(dict(op='contact',vertex=self.labels[v],faces=list(starting)))
                        known = known | patch
                        break
                    else:
                        for v in sorted(self.available-known):
                            anchors = sorted(self.chords[v] & known)
                            if len(anchors) >= 3:
                                steps.append(dict(op='three_spheres',vertex=self.labels[v],
                                                  anchors=[self.labels[a] for a in anchors[:3]]))
                                known = known.union([v])
                                break
                        else:
                            raise ArithmeticError('No valid step to reproduce the structural closure')
            if supplied is not None:
                edge = tuple(sorted(internal_labels[v] for v in supplied))
                a,b = next((a,b) for a,b,e in self.hinges if e==edge and self.faces[a]<=known
                           and not self.faces[b]<=known)
                steps.append(dict(op='fold',edge=supplied,from_face=a,to_face=b))
                known = known | self.faces[b]
        if not self.core <= known:
            raise ArithmeticError('Recorded construction failed to reach every panel vertex')
        return dict(reached_vertices=len(known),steps=steps)

    def extension(self):
        known = self.core
        outside = self.unit_neighbors.keys() - self.core
        four_anchors = [self.labels[v] for v in sorted(outside)
                        if len(self.unit_neighbors[v] & self.core) >= 4]
        layers = []
        while known != self.unit_neighbors.keys():
            added = sorted(v for v in self.unit_neighbors.keys()-known
                           if len(self.unit_neighbors[v] & known) >= 3)
            if not added:
                break
            layers.append([self.labels[v] for v in added])
            known = known.union(added)
        return dict(complete=known==self.unit_neighbors.keys(), layers=layers, initially_four_anchors=four_anchors,
                    unreached=[self.labels[v] for v in sorted(self.unit_neighbors.keys()-known)])


def describe(cycles):
    p = PanelCore(cycles)
    start = perf_counter()
    restricted = p.contact_start()
    general = p.any_start()
    ext = p.extension()
    full = PanelCore(cycles,allow_triangles=True)
    interleaved = full.any_start()
    interleaved['witness'] = full.witness(interleaved)
    return dict(total_vertices=len(p.labels), core_vertices=len(p.core), supported_faces=len(p.faces),
                contact_start_max=restricted, contact_start_complete=bool(p.core and restricted==len(p.core)),
                any_start=general, interleaved=interleaved, extension=ext, seconds=perf_counter()-start)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--input',type=Path,help='One face list. Default is the bundled 58-row census.')
    ap.add_argument('--out',type=Path,required=True)
    args = ap.parse_args()
    if args.input:
        raw = json.loads(args.input.read_text())
        bodies = {args.input.stem:raw['faces'] if isinstance(raw,dict) else raw}
    else:
        path = V12.parent / 'srp-census-realizer-v12/inputs/pass81-candidates.jsonl'
        bodies = {f'C{i}':json.loads(line)['faces'] for i,line in enumerate(path.read_text().splitlines(),1)}
    start = perf_counter()
    data = {name:describe(faces) for name,faces in bodies.items()}
    totals = dict(cases=len(data),contact_start=sum(r['contact_start_complete'] for r in data.values()),
                  any_start=sum(r['any_start']['complete'] for r in data.values()),
                  interleaved=sum(r['interleaved']['complete'] for r in data.values()),
                  complete_triangle_extension=sum(r['extension']['complete'] for r in data.values()),
                  triangle_rounds=dict(Counter(len(r['extension']['layers']) for r in data.values()
                                               if r['extension']['complete'])),
                  some_outside_four_anchors=sum(bool(r['extension']['initially_four_anchors']) for r in data.values()),
                  all_outside_four_anchors=sum(r['core_vertices'] < r['total_vertices']
                      and len(r['extension']['initially_four_anchors']) == r['total_vertices']-r['core_vertices']
                      for r in data.values()),
                  seconds=perf_counter()-start)
    output = dict(scope='Incidence only; no numerical searches, root counts or classifications.',summary=totals,cases=data)
    args.out.parent.mkdir(parents=True,exist_ok=True)
    args.out.write_text(json.dumps(output,indent=2)+'\n')
    print(json.dumps(totals))
if __name__ == '__main__':
    main()
