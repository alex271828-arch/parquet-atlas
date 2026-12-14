"""Complete canonical code for connected angle-labelled polyhedral maps.

A face is (vertex cycle, angle word), with a common surface orientation.
Use the dual rotation system. Each row lists a face in cyclic order, with
the corner label and the index of the face across the following edge.
As distinct faces share at most one edge, the reversed edge is identifiable
from the two rows. Gluing all such pairs recovers the original labelled map.
A root edge and a choice of orientation fix the whole breadth-first walk.
"""

from base64 import b64encode


def key(faces):
    """Return an injective serialization up to map isomorphism and reflection.

    Vertex identifiers need not be consecutive. Input is assumed to be a
    polyhedral sphere. The separate audit checks the map hypotheses.
    """
    darts = {}
    degree = {}
    roots = []
    for i, (vs, w) in enumerate(faces):
        n = len(vs)
        for j, x in enumerate(vs):
            degree[x] = degree.get(x, 0) + 1
            darts[vs[j - 1], x] = (i, (j - 1) % n)
            if n == 4 and w[j - 1] == w[j] == 3:
                roots.append((i, (j - 1) % n))
    if not roots:
        # Also support unaugmented parents and the maps before any Z appears.
        roots = list(darts.values())

    # Restrict to a nonempty invariant set of flags, usually one or two.
    # These filters only select the starts. The stored code is the full map.
    best = None
    starts = []
    for i, j in roots:
        v, w = faces[i]
        n = len(v)
        a, b = v[j], v[(j + 1) % n]
        k, h = darts[b, a]
        t = faces[k][1]
        for d in (1, -1):
            m = (j + (d < 0)) % n
            signature = (
                degree[v[m]],
                degree[v[(m + d) % n]],
                n,
                w[m],
                w[(m + d) % n],
                len(t),
                t[(h + (d > 0)) % len(t)],
                t[(h + (d < 0)) % len(t)],
                degree[v[(m - d) % n]],
                degree[v[(m + 2 * d) % n]],
            )
            if best is None or signature < best:
                best = signature
                starts = []
            if signature == best:
                starts.append((i, j, d))

    def walk(i, j, d):
        numbers = [-1] * len(faces)
        numbers[i] = 0
        queue = [(i, j)]
        code = bytearray()
        for f, e in queue:
            v, w = faces[f]
            n = len(v)
            code.append(n)
            for _ in range(n):
                y = (e + 1) % n
                g, twin = darts[v[y], v[e]]
                if numbers[g] < 0:
                    numbers[g] = len(queue)
                    queue.append((g, twin))
                code.append(w[e if d > 0 else y])
                code.append(numbers[g])
                e = (e + d) % n
        if len(queue) != len(faces):
            raise ValueError("disconnected dual graph")
        return code

    # The face count is at most 2V-4 <= 116 in pass Z.
    return b64encode(min(walk(*root) for root in starts)).decode("ascii")
