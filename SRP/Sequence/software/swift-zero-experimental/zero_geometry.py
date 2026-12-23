"""Proper classes and certified interior counts for finite exact placements."""
from itertools import combinations

from flint import arb
from scipy.spatial import ConvexHull, QhullError

import runtime
import fast_geometry
import one_geometry
from classifier_dispatch import _body
from one_parameter.geometry import enclosure, sub, dot, cross


def interior_labels(points):
    """Certify exposed vertices cheaply, then check supporting planes.

    A boundary point of a full-dimensional polytope lies on some facet.
    Together with two other labels in that facet it spans a supporting
    plane. This also detects nonextreme labels in an edge or facet.
    """
    labels = sorted(points)
    boxes = {i: tuple(map(enclosure,points[i])) for i in labels}
    boundary = set()
    try:
        hull = ConvexHull([[float(x.mid()) for x in boxes[v]] for v in labels])
    except (QhullError, ValueError):
        pass
    else:
        # Floating point only proposes directions. Verify strictly with Arb.
        for j in hull.vertices:
            v = labels[j]
            axis = hull.equations[(hull.simplices == j).any(axis=1), :3].sum(axis=0)
            d = tuple(arb(float(t)) for t in axis)
            if all(dot(d,sub(boxes[v],boxes[w])) > 0 for w in labels if w != v):
                boundary.add(v)

    def supporting(a,b,c):
        normal = cross(sub(boxes[b],boxes[a]),sub(boxes[c],boxes[a]))
        pos = neg = False
        uncertain = []
        for i in labels:
            if i in (a,b,c):
                continue
            height = dot(normal,sub(boxes[i],boxes[a]))
            if height > 0:
                pos = True
            elif height < 0:
                neg = True
            else:
                uncertain.append(i)
            if pos and neg:
                return False
        if uncertain:
            normal = cross(sub(points[b],points[a]),sub(points[c],points[a]))
            for i in uncertain:
                sign = dot(normal,sub(points[i],points[a])).sign()
                pos |= sign > 0
                neg |= sign < 0
                if pos and neg:
                    return False
        return pos or neg  # Exclude collinear triples.

    for a in labels:
        if a not in boundary:
            for b,c in combinations((i for i in labels if i != a),2):
                if supporting(a,b,c):
                    boundary.update((a,b,c))
                    break
    return sorted(set(labels) - boundary)


class Bank(one_geometry.Bank):
    """Swift One's equivalence, with a per-map cache of exact distances."""
    def __init__(self, faces):
        super().__init__(faces)
        self.distances = ({}, {})

    def _geometry(self, points):
        if set(points) != set(self.labels) or any(len(p) != 3 for p in points.values()):
            raise ValueError("Incomplete placement")
        if runtime.check(points, self.requirements) is not None:
            return None
        verified = one_geometry._strict_certificate(self.faces, points)
        if verified is not None:
            return verified
        if fast_geometry.accepts(self.faces, points):
            return dict(method="face separation and closed halfspaces")
        return None

    def add(self, points):
        geometry = self._geometry(points)
        if geometry is None:
            return False
        body = _body(points, geometry, self.distances)
        key = tuple(body["squared_distances_exact"])
        if key in self._seen:
            return True
        if self._actions is None:
            self._actions = list(one_geometry._actions(self.faces, len(self.labels)))
        chiral = True
        for action, parity in self._actions:
            image = tuple(key[j] for j in action)
            self._seen.add(image)
            if image == key and parity < 0:
                chiral = False
        if key not in self._seen:
            raise ArithmeticError("Missing identity automorphism")
        inside = [] if geometry.get("all_vertices_exposed") else interior_labels(points)
        for reflected in range(1 + chiral):
            coords = body["coordinates_exact"]
            if reflected:
                coords = [[(-points[v][0]).text(), *row[1:]]
                          for v,row in zip(self.labels,coords)]
            self._poses.append(dict(
                id=len(self._poses)+1, vertex_order=self.labels, coordinates_exact=coords,
                reflected=bool(reflected), chiral=chiral, interior_vertices=len(inside),
                interior_labels=inside, proper_embedding=True, kernel_nonempty=True,
                geometry_proof=geometry["method"]))
        return True
