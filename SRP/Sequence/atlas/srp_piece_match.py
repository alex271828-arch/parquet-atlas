"""Identify capped SRP pieces under proper, face-preserving rigid motions.

Rooting an edge of a face determines labels throughout a connected spherical
map. Trying both directions of every candidate root gives every possible
correspondence, including ones that reverse the combinatorial orientation.
The proper-rotation check then decides the geometric hand.
"""
from collections import Counter, defaultdict
from dataclasses import dataclass
from functools import lru_cache

import numpy as np


MATCH_TOLERANCE = 1e-8
# Candidate fits in this gap require examination at higher precision.
REVIEW_TOLERANCE = 1e-6


@lru_cache(maxsize=4096)
def _map_orders(faces):
    """Return the minimal rooted face code and all vertex orders attaining it."""
    incidences = defaultdict(list)
    face_counts = Counter(map(len, faces))
    vertex_face_sizes = defaultdict(list)
    for i, face in enumerate(faces):
        for a, b in zip(face, face[1:] + face[:1]):
            incidences[min(a, b), max(a, b)].append(i)
            vertex_face_sizes[a].append(len(face))

    across = {}
    for edge, pair in incidences.items():
        if len(pair) != 2 or pair[0] == pair[1]:
            raise ValueError(f"The capped map is not closed at {edge}")
        i, j = pair
        across[i, edge] = j
        across[j, edge] = i

    # Minimize the number of candidate root flags using invariants of the map.
    root_size = min(face_counts, key=lambda k: (k * face_counts[k], k))
    signatures = {v: tuple(sorted(sizes)) for v, sizes in vertex_face_sizes.items()}
    rotations = {}
    roots = []
    for i, face in enumerate(faces):
        for walk in (face, face[::-1]):
            for k in range(len(walk)):
                cycle = walk[k:] + walk[:k]
                rotations[i, cycle[0], cycle[1]] = cycle
                if len(face) == root_size:
                    roots.append((tuple(signatures[v] for v in cycle), i, cycle))
    least_signature = min(s for s, _, _ in roots)
    best_code = None
    orders = []
    for signature, i, face in roots:
        if signature != least_signature:
            continue
        queue = [(i, face)]
        seen = {i}
        labels = {}
        traversal = []
        for j, cycle in queue:
            traversal.append(tuple(labels.setdefault(v, len(labels)) for v in cycle))
            for a, b in zip(cycle, cycle[1:] + cycle[:1]):
                other = across[j, (min(a, b), max(a, b))]
                if other not in seen:
                    seen.add(other)
                    queue.append((other, rotations[other, b, a]))
        if len(seen) != len(faces):
            raise ValueError("The capped map is disconnected")
        code = tuple(traversal)
        if best_code is None or code < best_code:
            best_code = code
            orders = []
        if code == best_code:
            orders.append(tuple(labels))
    return best_code, tuple(orders)


@dataclass
class _Target:
    identifier: str
    orders: np.ndarray
    xyz_centered: np.ndarray


def _points(record):
    return np.asarray(record["exact_coordinate_display"]["numeric_vertices"], dtype=float)


def _proper_fit(source_centered, target):
    """Find the best proper alignment over all canonical target labellings."""
    # The batches use the same source order and one target order per matrix.
    # The smallest singular value carries the parity correction in Kabsch's fit.
    covariances = source_centered.T @ target.xyz_centered
    u, _, vt = np.linalg.svd(covariances)
    parity = np.where(np.linalg.det(u @ vt) < 0, -1, 1)
    u[:, :, -1] *= parity[:, None]
    rotations = u @ vt
    diffs = source_centered @ rotations - target.xyz_centered
    errors = np.linalg.norm(diffs, axis=2).max(axis=1)
    i = int(np.argmin(errors))
    return i, float(errors[i])


class PieceMatcher:
    """Index the Atlas once, then identify each piece from its capped surface."""

    def __init__(self, atlas):
        self.targets = defaultdict(list)
        for shape in atlas["shapes"]:
            faces = tuple(map(tuple, shape["faces"]))
            code, orders = _map_orders(faces)
            orders = np.asarray(orders, dtype=int)
            for record in shape["realizations"]:
                points = _points(record)
                centered = points - points.mean(axis=0)
                target = _Target(record["identifier"], orders, centered[orders])
                self.targets[code].append(target)

    def match_piece(self, faces, points, volume=None):
        faces = tuple(map(tuple, faces))
        code, orders = _map_orders(faces)
        # Fix one source flag. Every map isomorphism takes it to one of the
        # canonical target flags, all of which are tested by _proper_fit().
        order = np.asarray(orders[0], dtype=int)
        points = points[order]
        source = points - points.mean(axis=0)
        piece = {
            "atlas_ids": [],
            "parent_vertices": order.tolist(),
            "matches": [],
            "vertex_count": len(order),
            "face_counts": dict(sorted(Counter(map(len, faces)).items())),
        }
        if volume is not None:
            piece["volume"] = volume
        targets = self.targets.get(code, [])
        nearest = None
        for target in targets:
            i, error = _proper_fit(source, target)
            if nearest is None or error < nearest[0]:
                nearest = error, target.identifier
            if error <= MATCH_TOLERANCE:
                piece["atlas_ids"].append(target.identifier)
                piece["matches"].append({
                    "identifier": target.identifier,
                    "atlas_vertices": target.orders[i].tolist(),
                    "proper_fit_error": error,
                })
            elif error < REVIEW_TOLERANCE:
                raise ArithmeticError(f"Borderline piece identification {target.identifier}: {error}")
        if not piece["atlas_ids"]:
            piece["unmatched_reason"] = "map_absent" if not targets else "realization_absent"
            if nearest is not None:
                piece["closest_identifier"] = nearest[1]
                piece["closest_proper_fit_error"] = nearest[0]
        return piece

    def match_cuts(self, shape, record, cut_data):
        if record["identifier"] != cut_data["identifier"]:
            raise ValueError("Cut record and source realization differ")
        points = _points(record)
        polygons = shape["faces"]
        output = []
        for cut in cut_data["cuts"]:
            if len(cut["sides"]) != 2 or len(cut["volumes"]) != 2:
                raise ValueError("A cut must supply exactly two pieces")
            # Older cut packets used the rim as one regular face.
            tilings = cut.get("cap_tilings", [[cut["cycle"]]])
            if not tilings or any(not tiling for tiling in tilings):
                raise ValueError("A cut needs at least one tiling by cap faces")
            patches = [[polygons[i] for i in side] for side in cut["sides"]]
            pairs = []
            for tiling in tilings:
                pieces = [
                    self.match_piece(patch + tiling, points, volume)
                    for patch, volume in zip(patches, cut["volumes"])
                ]
                pairs.append(pieces)
            matched = {**cut, "cap_tilings": tilings, "pieces": pairs[0]}
            if len(pairs) > 1:
                matched["alternative_pieces"] = pairs[1:]
            output.append(matched)
        return {"identifier": record["identifier"], "cuts": output}
