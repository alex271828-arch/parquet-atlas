"""Reference encoding of unlabelled oriented sphere maps, including reflection."""
from collections import Counter, defaultdict, deque
import hashlib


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
        darts = {(a, face[(j + 1) % len(face)]): (i, j)
                 for i, face in enumerate(hand) for j, a in enumerate(face)}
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
                    raise ValueError('The dual graph is disconnected')
                candidate = tuple(encoded)
                if best_code is None or candidate < best_code:
                    best_code = candidate
    return best_code


def identity(faces):
    return hashlib.sha256(repr((-1, tuple(map(tuple, faces)))).encode('ascii')).hexdigest()


def canonical_record(faces, origin):
    code = canonical_faces(faces)
    counts = Counter(map(len, code))
    return dict(schema='srp-closed-candidate-v1', candidate_id=identity(code), origin=origin,
                faces=list(map(list, code)), vertex_count=len({v for face in code for v in face}),
                edge_count=sum(map(len, code)) // 2, face_count=len(code),
                face_counts={str(n): count for n, count in sorted(counts.items())})
