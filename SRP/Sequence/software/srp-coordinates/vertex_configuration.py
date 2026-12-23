"""Cyclic face-size sequences around the vertices of a polyhedral map."""
from collections import Counter, defaultdict
from itertools import groupby


def _cyclic_word(link):
    # The sides of the link polygon correspond to incident faces. The face
    # index identifies the incoming side independently of face winding.
    if not link or any(len(sides) != 2 for sides in link.values()):
        raise ValueError("A vertex link does not form a cycle")
    start = next(iter(link))
    node, incoming = start, None
    visited, sizes = set(), []
    while node not in visited:
        visited.add(node)
        a, b = link[node]
        node, incoming, size = b if a[1] == incoming else a
        sizes.append(size)
    if node != start or len(visited) != len(link):
        raise ValueError("A vertex has a disconnected link")
    # Changing the starting face or walking the other way describes the
    # same vertex configuration. All other differences in order matter.
    return min(tuple(word[i:] + word[:i])
               for word in (sizes, sizes[::-1]) for i in range(len(word)))


def vertex_configuration(faces, vertex_count):
    links = [defaultdict(list) for _ in range(vertex_count)]
    expected = Counter()
    for index, face in enumerate(faces):
        n = len(face)
        if n < 3 or len(set(face)) != n or any(v < 0 or v >= vertex_count for v in face):
            raise ValueError(f"Invalid face {index}")
        expected[n] += n
        for i, v in enumerate(face):
            before, after = face[i-1], face[(i+1) % n]
            links[v][before].append((after, index, n))
            links[v][after].append((before, index, n))

    counts = Counter(_cyclic_word(link) for link in links)
    incidences = Counter()
    types, terms, rows = [], [], []
    for cycle, count in sorted(counts.items()):
        for size in cycle:
            incidences[size] += count
        types.append({"cycle": list(cycle), "count": count})
        factors, markup = [], []
        for size, run in groupby(cycle):
            length = sum(1 for _ in run)
            number = f"<mn>{size}</mn>"
            factors.append(str(size) if length == 1 else f"{size}^{length}")
            markup.append(number if length == 1 else f"<msup>{number}<mn>{length}</mn></msup>")
        terms.append((str(count) if count > 1 else "") + "(" + "·".join(factors) + ")")
        prefix = ("<mo>+</mo>" if rows else "") + (f"<mn>{count}</mn>" if count > 1 else "")
        rows.append("<mrow>" + prefix + "<mo>(</mo>" + "<mo>·</mo>".join(markup) + "<mo>)</mo></mrow>")

    if sum(counts.values()) != vertex_count or incidences != expected:
        raise ValueError("Vertex configurations disagree with the face incidences")
    return {"types": types, "formula": " + ".join(terms),
            "mathml": '<math xmlns="http://www.w3.org/1998/Math/MathML">' + "".join(rows) + "</math>"}


def add_vertex_configurations(atlas):
    for shape in atlas["shapes"]:
        shape["vertex_configuration"] = vertex_configuration(shape["faces"],shape["vertex_count"])


