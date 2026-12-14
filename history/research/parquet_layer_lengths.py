"""Positive side lengths for the full faces incident to a marked face.

Every edge panel starts with the two ends of its marked edge. The first
corner of a corner-only panel is the seed vertex and its next corner is
at the end of the incoming spoke. An empty word marks a trivalent corner.
"""

from parquet_side_lengths import closure_matrix, positive_lengths


def layer_patch(seed, edge_words, corner_words):
    """Name all forced common edges, leaving the outer boundary free."""
    n = len(seed)
    if n < 3 or not len(edge_words) == len(corner_words) == n:
        raise ValueError("Expected one edge word and one corner slot per seed vertex.")
    base = [f"base_{i}" for i in range(n)]
    incoming = [f"spoke_{i}" for i in range(n)]
    outgoing = [f"out_{i}" if word else incoming[i] for i, word in enumerate(corner_words)]
    faces = [list(zip(base, seed))]
    for i, word in enumerate(edge_words):
        if len(word) < 3:
            raise ValueError("An edge panel needs at least three sides.")
        outer = [f"rim_{i}_{j}" for j in range(len(word)-3)]
        edges = [base[i], incoming[(i+1) % n], *outer, outgoing[i]]
        faces.append(list(zip(edges, word)))
    for i, word in enumerate(corner_words):
        if word:
            if len(word) < 3:
                raise ValueError("A corner-only panel needs at least three sides.")
            outer = [f"corner_{i}_{j}" for j in range(len(word)-2)]
            edges = [incoming[i], *outer, outgoing[i]]
            faces.append(list(zip(edges, word)))
    return faces


def layer_lengths(seed, edge_words, corner_words):
    """Whether the shared lengths can be positive with every planar face closed."""
    _, rows = closure_matrix(layer_patch(seed, edge_words, corner_words))
    solution, _ = positive_lengths(rows)
    return solution is not None


def tzttzt_witness():
    """Read the marked panel assignment from the certified twelve-direction slab."""
    from parquet_eleven_333_witnesses import verify

    slab, = (w for w in verify() if w["panels"] == "TZTTZT")
    bottom = slab["lower_direction_lengths"]
    top = slab["upper_direction_lengths"]
    # The two adjacent 120-degree corners occur at the beginning of the
    # marked direction 11 and of direction 1 (direction 0 has collapsed).
    directions = tuple(i % 12 for i in range(11, 23) if top[i % 12])
    seed = tuple(12 // ((i-j) % 12) for j, i in zip(directions[-1:]+directions, directions))
    assert seed == (6, 6, 12, 12)*2
    panels, corners = [], []
    for i, angle in zip(directions, seed):
        if not bottom[i]:
            panels.append((3, 3, 3))
        elif top[i] > bottom[i]:
            panels.append((3, 3, 6, 6))
        else:
            panels.append((6, 6, 3, 3))
        if angle == 6:
            assert top[(i-1) % 12] == 0 and bottom[(i-1) % 12] == 1
            corners.append((3, 3, 3))
        else:
            corners.append(())
    return tuple(panels), tuple(corners)
