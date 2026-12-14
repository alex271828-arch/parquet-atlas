"""Exact polyhedral witnesses for the eleven constructions over the pentagon."""
from hashlib import sha256

from parquet_belt_symmetry import belt_symmetries
from parquet_f_cap_witnesses import capped_prism, canonical_map, trig_tables, verify_geometry
from parquet_face_domains import canonical_face, relabel
from parquet_octagon_layers import orbit
from parquet_pentagon_bounds import FACE, RETIRED


WIDTH = 2
SQUARE = (4,) * 4
ENDS = {'rectangle': (2, 1), 'point': (2, 2),
        'vertical_ridge': (3, 2), 'horizontal_ridge': (1, 1)}


def base(trig):
    one, zero = trig[0]
    return [(one, one + WIDTH*trig[20][1]), (WIDTH*one, one),
            (WIDTH*one, zero), (zero, zero), (zero, one)]


def model(trig, profile, end):
    outline = base(trig)
    if profile == 'prism':
        height, decrease = ENDS[end] if end else (2, 0)
        caps = {2: (WIDTH, decrease)} if end else {}
        return capped_prism(outline, FACE, height, caps, trig)

    # Take a width-one sloping side in the end profile. Its projected
    # outward depth is sqrt(3)/2 and the rise of its lower tip is 1/2.
    terminal_height, decrease = ENDS[end] if end else (2, 0)
    height = 1 if profile == 'triangle' else 1 + terminal_height
    one, zero = trig[0]
    vertices = [(*p, z) for z in (zero, height*one) for p in outline]
    depth, rise = trig[20][1], one/2
    lo = [len(vertices), len(vertices) + 1]
    vertices.extend((outline[i][0], -depth, rise) for i in (2, 3))
    hi = lo
    if profile == 'trapezoid':
        hi = [len(vertices), len(vertices) + 1]
        vertices.extend((outline[i][0], -depth, height*one-rise) for i in (2, 3))

    faces = [(list(range(5)), FACE), (list(range(5, 10)), FACE)]
    for i, j in ((0, 1), (4, 0)):
        faces.append(([i, j, j+5, i+5], SQUARE))
    for j, (shoulder, floor) in enumerate(((1, 2), (4, 3))):
        tips = [lo[j]] if hi == lo else [lo[j], hi[j]]
        tip_labels = (3,) if hi == lo else (6, 6)
        faces.append(([shoulder, floor, *tips, floor+5, shoulder+5],
                      (4, 12, *tip_labels, 12, 4)))
    faces.extend([([2, 3, *reversed(lo)], SQUARE), ([7, 8, *reversed(hi)], SQUARE)])
    if hi == lo:
        return vertices, faces
    if not end:
        return vertices, faces + [([*lo, *reversed(hi)], SQUARE)]

    # Translate the standard taper onto the smaller terminal rectangle.
    cap_points, cap_faces = capped_prism(outline, FACE, terminal_height,
                                         {2: (WIDTH, decrease)}, trig)
    indices = {2: lo[0], 3: lo[1], 7: hi[0], 8: hi[1]}
    for i in range(10, len(cap_points)):
        x, y, z = cap_points[i]
        indices[i] = len(vertices)
        vertices.append((x, y-depth, z+rise))
    for ring, word in cap_faces:
        if max(ring) >= 10:
            faces.append(([indices[i] for i in ring], word))
    return vertices, faces


def marked_layer(faces, seed=FACE):
    """Read the census slots directly from the unmarked-map witness at face zero."""
    n = len(seed)
    assert faces[0] == (list(range(n)), seed)
    def read(vertices, word, a, b):
        start = vertices.index(a)
        direction, = (d for d in (1, -1) if vertices[(start+d) % len(vertices)] == b)
        return relabel(vertices, start, direction), relabel(word, start, direction)

    edge_words = []
    incoming_spoke = {}
    for i in range(n):
        j = (i+1) % n
        panel, = (f for f in faces[1:] if i in f[0] and j in f[0])
        vertices, word = read(*panel, i, j)
        incoming_spoke[j] = vertices[2]
        edge_words.append(word)
    corner_words = []
    for i in range(n):
        corner = [f for f in faces if set(f[0]).intersection(range(n)) == {i}]
        if corner:
            panel, = corner
            _, word = read(*panel, i, incoming_spoke[i])
            corner_words.append(word)
        else:
            corner_words.append(())
    belt = tuple((edge_words[i-1][1], *corner_words[i][:1], edge_words[i][0]) for i in range(n))
    assignment = min(orbit((tuple(edge_words), tuple(corner_words)), belt_symmetries(seed, belt)))
    return belt, assignment


def witnesses():
    exact, balls = trig_tables()
    cases = [('prism', None), ('triangle', None), ('trapezoid', None)]
    cases.extend((profile, end) for profile in ('prism', 'trapezoid') for end in ENDS)
    rows = []
    seen = set()
    for profile, end in cases:
        points, faces = model(exact, profile, end)
        verify_geometry((points, faces), model(balls, profile, end), exact)
        assert all(canonical_face(word) not in RETIRED for _, word in faces)
        edges = sum(len(ring) for ring, _ in faces)//2
        assert len(points) - edges + len(faces) == 2
        code = canonical_map(faces)
        assert code not in seen
        seen.add(code)
        belt, (edges_at_seed, corners_at_seed) = marked_layer(faces)
        rows.append({'profile': profile, 'terminal_taper': end, 'belt': belt,
                     'marked_edge_words': edges_at_seed, 'marked_corner_words': corners_at_seed,
                     'V': len(points), 'E': edges, 'F': len(faces),
                     'unmarked_map_sha256': sha256(repr(code).encode()).hexdigest(),
                     'facets': [{'vertices': ring, 'angle_labels': word} for ring, word in faces]})
    return rows
