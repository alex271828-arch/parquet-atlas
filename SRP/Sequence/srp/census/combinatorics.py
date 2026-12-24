"""Local vertex words, cyclic consistency and the canonical encoding of maps."""

import hashlib
from collections import Counter, defaultdict, deque
from fractions import Fraction
from functools import lru_cache
from itertools import product
from math import lcm

ORDER = (11, 9, 7, 10, 8, 6, 5, 4, 3)
ODD = (11, 9, 7)


def sizes(n):
    """Remove exactly the maxima already accounted for in earlier passes."""
    previous = ORDER[: ORDER.index(n)]
    return [k for k in range(3, n + 1) if k not in previous]


def angular_domain(alphabet):
    """Angles in units of pi/scale. Both inequalities must be strict."""
    scale = lcm(*alphabet)
    angles = {side: scale - 2 * (scale // side) for side in alphabet}
    words = set()
    for degree in (3, 4, 5):
        for word in product(alphabet, repeat=degree):
            sectors = [angles[side] for side in word]
            if 2 * max(sectors) < sum(sectors) < 2 * scale:
                words.add(canonical(word))
    return scale, angles, words


def canonical(word):
    word = tuple(word)
    return min(t[i:] + t[:i] for t in (word, word[::-1]) for i in range(len(t)))


def angle(size):
    return Fraction(size - 2, size)


@lru_cache(None)
def exposed_interval(n, p, remaining):
    lengths = tuple(map(angle, remaining))
    total = sum(lengths)
    return (
        max(0, 2 * max(lengths) - total, abs(angle(n) - angle(p))),
        min(1, total, angle(n) + angle(p), 2 - angle(n) - angle(p)),
    )


def marked_graph(links, n):
    """Consecutive corners of a marked n-gon must admit a common edge angle."""
    words = {}
    for link in links:
        for orientation in (link, link[::-1]):
            for index, value in enumerate(orientation):
                if value == n:
                    words[orientation[index:] + orientation[:index]] = link
    states = sorted(words)
    incoming = [exposed_interval(n, word[1], word[2:]) for word in states]
    outgoing = [exposed_interval(n, word[-1], word[1:-1]) for word in states]
    adjacency = []
    for i, word in enumerate(states):
        successors = 0
        for j, other in enumerate(states):
            if word[-1] == other[1] and max(outgoing[i][0], incoming[j][0]) <= min(
                outgoing[i][1], incoming[j][1]
            ):
                successors |= 1 << j
        adjacency.append(successors)
    return states, words, adjacency


def impossible_markings(links, n):
    states, owners, adjacency = marked_graph(links, n)
    witnesses = []
    for index, word in enumerate(states):
        reachable = 1 << index
        layers = [1]
        for _ in range(n):
            following = 0
            while reachable:
                bit = reachable & -reachable
                following |= adjacency[bit.bit_length() - 1]
                reachable -= bit
            reachable = following
            layers.append(reachable.bit_count())
        if not (reachable >> index) & 1:
            witnesses.append(
                dict(
                    link=list(owners[word]),
                    face=n,
                    marked_word=list(word),
                    state_count=len(states),
                    reachable_layer_counts=layers,
                    final_reachable_words=[
                        list(w) for j, w in enumerate(states) if (reachable >> j) & 1
                    ],
                )
            )
    return witnesses


def reduce_links(links):
    """Remove words that cannot close around an incident face, to a fixed point."""
    active = {canonical(w) for w in links}
    rounds = []
    while active:
        witnesses = [
            w
            for n in sorted({n for link in active for n in link})
            for w in impossible_markings(active, n)
        ]
        removed = {tuple(w["link"]) for w in witnesses}
        if not removed:
            break
        rounds.append(dict(removed_links=[list(w) for w in sorted(removed)], witnesses=witnesses))
        active -= removed
    return sorted(active, key=lambda w: (len(w), w)), rounds


# Canonical maps and the common export format.


def canonical_faces(faces):
    """Reconstruct the Census dual-BFS encoding with both choices of orientation."""
    faces = tuple(tuple(face) for face in faces)
    incident = defaultdict(list)
    for face in faces:
        for vertex in face:
            incident[vertex].append(len(face))
    signatures = {v: tuple(sorted(sizes)) for v, sizes in incident.items()}
    smallest = min(map(len, faces))
    best_anchor = best_code = None
    for hand in (faces, tuple(face[::-1] for face in faces)):
        darts = {
            (a, face[(j + 1) % len(face)]): (i, j)
            for i, face in enumerate(hand)
            for j, a in enumerate(face)
        }
        for i, face in enumerate(hand):
            if len(face) != smallest:
                continue
            for j in range(smallest):
                anchor = tuple(signatures[v] for v in face[j:] + face[:j])
                if best_anchor is not None and anchor > best_anchor:
                    continue
                if best_anchor != anchor:
                    best_anchor, best_code = anchor, None
                labels, encoded = {}, []
                seen = {i}
                queue = deque([(i, j)])
                while queue:
                    k, start = queue.popleft()
                    cycle = hand[k][start:] + hand[k][:start]
                    encoded.append(tuple(labels.setdefault(v, len(labels)) for v in cycle))
                    for a, b in zip(cycle, cycle[1:] + cycle[:1]):
                        neighbor, corner = darts[b, a]
                        if neighbor not in seen:
                            seen.add(neighbor)
                            queue.append((neighbor, corner))
                if len(seen) != len(faces):
                    raise ValueError("The dual graph is disconnected")
                candidate = tuple(encoded)
                if best_code is None or candidate < best_code:
                    best_code = candidate
    return best_code


def identity(faces):
    return hashlib.sha256(repr((-1, tuple(map(tuple, faces)))).encode("ascii")).hexdigest()


def canonical_record(faces, origin):
    return record(canonical_faces(faces), origin)


def record(code, origin):
    """Build the common export row from a canonical cycle sequence."""
    counts = Counter(map(len, code))
    return dict(
        schema="srp-closed-candidate-v1",
        candidate_id=identity(code),
        origin=origin,
        faces=code if isinstance(code, list) else list(map(list, code)),
        vertex_count=len({v for face in code for v in face}),
        edge_count=sum(map(len, code)) // 2,
        face_count=len(code),
        face_counts={str(n): count for n, count in sorted(counts.items())},
    )
