"""Recognize the 40 decagonal lower disks among the 511 single-contact cores.

Match the entire angle-labelled disk with either orientation, preserving its
simple boundary. Seal its complement with a formal decagon to identify the cap.
The two-face sphere obtained for a flat lid is used only as a disk identifier.
"""
from collections import Counter, defaultdict

from parquet_pass_b_cap_parents import polygons
from parquet_pass_b_empty_decagons import R, Z, alternating, face_word, ring
from parquet_pass_b_single_edge_pyramids import recognised_chapter
from parquet_pass_b_single_edge_tips import b_states, single_edge_census
from parquet_pass_b_vertex_parents import candidates
from parquet_rim10_search_topology import map_code
from parquet_sixty_q27_core_geometry import CoreTopology, _cycles


def mirror(t):
    return CoreTopology([(t.label[t.follow[d]], t.prev[d], t.twin[d])
                         for d in range(len(t.label))])


def contact_darts(t):
    vertex, = t.optional
    star, = (s for s in t.stars if s[0] == vertex)
    return [d for d in star if t.label[d] == 5]


def complement(model, lid, root, target, start):
    """An oriented root dart uniquely determines a connected disk embedding."""
    image = {root: start}
    pending = [root]
    while pending:
        a = pending.pop()
        b = image[a]
        if model.label[a] != target.label[b]:
            return None
        if len(model.faces[model.fid[a]]) != len(target.faces[target.fid[b]]):
            return None
        for c, d in ((model.follow[a], target.follow[b]), (model.twin[a], target.twin[b])):
            if model.fid[c] == lid:
                continue
            if c in image:
                if image[c] != d:
                    return None
            else:
                image[c] = d
                pending.append(c)

    if len(set(image.values())) != len(image):
        return None
    vertices = {}
    for a, b in image.items():
        if vertices.setdefault(model.vid[a], target.vid[b]) != target.vid[b]:
            return None
    if len(set(vertices.values())) != len(vertices):
        return None
    inside = {target.fid[d] for d in image.values()}
    boundary = model.faces[lid]
    assert len(inside) == len(model.faces) - 1
    if any(target.fid[target.twin[image[model.twin[d]]]] in inside for d in boundary):
        return None
    perimeter = [vertices[model.vid[d]] for d in boundary]
    outside = [cell for i, cell in enumerate(polygons(target)) if i not in inside]
    return map_code(outside + [(perimeter, (10,) * 10)], None)


def run():
    cores = single_edge_census()
    models = []
    for code in cores:
        t = CoreTopology(code)
        decagons = [i for i, f in enumerate(t.faces) if face_word(t, f) == (10,) * 10]
        if decagons:
            i, = decagons
            if not alternating(ring(t, t.faces[i]), R, Z):
                models.append((code, t, i, contact_darts(t)[0]))
    families = defaultdict(set)
    for code in cores:
        target = CoreTopology(code)
        assignments = set()
        for oriented in (target, mirror(target)):
            starts = contact_darts(oriented)
            for base, model, lid, root in models:
                if len(base) > len(code):
                    continue
                for start in starts:
                    cap = complement(model, lid, root, oriented, start)
                    if cap is not None:
                        assignments.add((base, cap))
        if assignments:
            (base, cap), = assignments
            families[cap].add(code)
    by_size = sorted(len(group) for group in families.values())
    assert len(cores) == 511 and len(models) == 40
    assert by_size == [2, 2, 2, 2, 3, 40, 59, 80]
    print(f'{len(models)} lower disks, {len(families)} cap forms, '
          f'{sum(by_size)} distinct cores')
    print('Cores per cap form:', by_size)
    sources = {}
    for cap, group in families.items():
        words = Counter(tuple(sorted(cap[d][0] for d in f))
                        for f in _cycles([row[1] for row in cap]))
        if words == {(10,) * 10: 2}:
            name = 'flat'
        elif words == {(10,) * 10: 2, R: 5, Z: 5}:
            name = 'cut cupola'
        elif words == {(10,) * 10: 1, (5,) * 5: 1, R: 5, (3,) * 3: 5}:
            name = 'whole cupola'
        else:
            name = 'five other caps'
        for code in group:
            sources[code] = name
    pyramid_family = set.union(*recognised_chapter())
    assert len(pyramid_family) == 191 and pyramid_family.isdisjoint(sources)
    sources.update(dict.fromkeys(pyramid_family, 'pyramids and frusta'))
    rows = defaultdict(Counter)
    weights = Counter()
    for code in cores:
        t = CoreTopology(code)
        (ends,) = t.optional.values()
        new_cuts = len({p for _, p in ends}.intersection(candidates(t, {5})))
        name = sources.get(code, 'remaining cores')
        rows[name][new_cuts] += 1
        weights[name] += sum(1 for _ in b_states(code))
    assert sum(weights.values()) == 893
    print('Upper piece; cuts at the contact (0, 1, 2); cores; pass-B types')
    for name in sorted(rows):
        print(name, [rows[name][i] for i in range(3)], sum(rows[name].values()), weights[name])


if __name__ == '__main__':
    run()
