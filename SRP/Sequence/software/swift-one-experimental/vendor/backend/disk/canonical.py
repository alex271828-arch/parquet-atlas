"""Give a validated, consistently oriented polyhedral sphere a canonical face order."""
from collections import deque


def canonicalize(faces):
    """Return canonical cycles and the inverse maps to input vertices and faces.

    A root is an oriented face with a distinguished starting edge. Walk
    breadth-first across faces, considering their edges in cyclic order. Enter
    a new face along the reverse of the edge just crossed. Assign consecutive
    vertex numbers on first encounter. Every root and both global orientations
    are tried, so the least length-tagged traversal is invariant under changes
    of input labels, cyclic starts and face order. Tied traversals give exactly
    the same cycles, with inverse maps differing only by an automorphism.
    """
    best = None
    for cycles in (faces, [face[::-1] for face in faces]):
        across = {(a, f[(i+1) % len(f)]): (fi, i)
                  for fi, f in enumerate(cycles) for i, a in enumerate(f)}
        for root_face, corner in across.values():
            numbering = {}
            queue = deque([(root_face, corner)])
            visited = {root_face}
            order = []
            signature = []
            smaller = best is None
            while queue:
                fi, start = queue.popleft()
                face = cycles[fi][start:] + cycles[fi][:start]
                row = tuple(numbering.setdefault(v, len(numbering)) for v in face)
                entry = (len(face), row)
                if not smaller:
                    reference = best[0][len(order)]
                    if entry > reference:
                        break
                    smaller = entry < reference
                order.append(fi)
                signature.append(entry)
                for a, b in zip(face, face[1:] + face[:1]):
                    neighbor, first = across[b, a]
                    if neighbor not in visited:
                        visited.add(neighbor)
                        queue.append((neighbor, first))
            else:
                if len(order) != len(faces):
                    raise ValueError('Canonical traversal did not reach every face')
                if smaller:
                    best = signature, list(numbering), order

    signature, inverse, order = best
    canonical = [list(row) for _, row in signature]
    if len(inverse) != len(set().union(*faces)) or sorted(order) != list(range(len(faces))):
        raise ValueError('Canonical traversal has an incomplete inverse map')
    for row, fi in zip(canonical, order):
        face = faces[fi]
        mapped = [inverse[v] for v in row]
        start = face.index(mapped[0])
        if not any(mapped == [face[(start + step*i) % len(face)] for i in range(len(face))]
                   for step in (1, -1)):
            raise ValueError('Canonical cycle and its input face disagree')
    return canonical, inverse, order
