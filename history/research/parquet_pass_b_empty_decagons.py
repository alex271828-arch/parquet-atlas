"""Replay the two cut-cupola attachments on each flat empty-graph decagonal core."""
from collections import Counter, defaultdict
from functools import cache
from itertools import combinations

from flint import arb, ctx, fmpq
import json

from parquet_pass_b_cap_parents import polygons
from parquet_pass_b_pentagon_contacts import fixed_edge_folds, trihedral
from parquet_pass_b_vertex_parents import clip, simple_pass
from parquet_pass_b_empty_constructions import OUT, darts, empty_targets, read_gz
from parquet_rim10_search_topology import map_code
from parquet_sixty_q27_core_geometry import CoreTopology
from parquet_sixty_trivalent_sweep import fingerprint


def face_word(t, f):
    w = tuple(t.label[d] for d in f)
    return min(a[i:] + a[:i] for a in (w, w[::-1]) for i in range(len(w)))


R = (4,) * 4
Z = (3, 3, 6, 6)
T = (3, 3, 3)
B = (3, 6, 6, 6, 6)


def ring(t, f):
    return [face_word(t, t.faces[t.fid[t.twin[d]]]) for d in f]


def alternating(words, a, b):
    return words == [a, b] * (len(words) // 2) or words == [b, a] * (len(words) // 2)


def exterior(t, f):
    inside = {t.fid[f[0]], *(t.fid[t.twin[d]] for d in f)}
    assert len(inside) == len(f) + 1
    sides = [d for i in inside for d in t.faces[i] if t.fid[t.twin[d]] not in inside]
    start = {t.vid[d]: d for d in sides}
    assert len(start) == len(sides)
    boundary = []
    d = sides[0]
    for _ in sides:
        boundary.append(t.vid[d])
        d = start[t.vid[t.twin[d]]]
    assert d == sides[0] and len(set(boundary)) == len(boundary)
    return [cell for i, cell in enumerate(polygons(t)) if i not in inside], boundary


def attach(t, f, phase):
    """The two phases interchange rectangles and trapezoids on the decagon."""
    cells = polygons(t)
    bottom = cells.pop(t.fid[f[0]])[0]
    first = max(t.vid.values()) + 1
    top = tuple(range(first, first + 10))
    cells.append((top, (10,) * 10))
    for i in range(10):
        j = (i + 1) % 10
        word = R if i % 2 == phase else Z
        cells.append(((bottom[i], bottom[j], top[j], top[i]), word))
    return map_code(cells, None)


@cache
def exterior_turn(label):
    return arb(fmpq(2, label)).sin_cos_pi()


def cross(a, b):
    return tuple(a[(i + 1) % 3] * b[(i + 2) % 3] - a[(i + 2) % 3] * b[(i + 1) % 3]
                 for i in range(3))


def fixed_frames_agree(t):
    """Test angular transport around cycles of hinges fixed by a trivalent end."""
    folds = {}
    for star in t.stars:
        if len(star) == 3:
            for i, d in enumerate(star):
                cosine = -trihedral(t.label[d], t.label[star[(i + 1) % 3]], t.label[star[i - 1]])
                folds[d] = folds[t.twin[d]] = cosine
    normals, axes = {}, {}

    def place(d, normal, direction, queue):
        face = t.fid[d]
        if face in normals:
            return all(x.overlaps(y) for x, y in zip(normal + direction, normals[face] + axes[d]))
        normals[face] = normal
        queue.append(face)
        for _ in t.faces[face]:
            axes[d] = direction
            d = t.follow[d]
            sine, cosine = exterior_turn(t.label[d])
            direction = tuple(cosine * x + sine * y for x, y in zip(direction, cross(normal, direction)))
        return True

    for i, ring_darts in enumerate(t.faces):
        if i in normals:
            continue
        queue = []
        unit = tuple(map(arb, (1, 0, 0)))
        place(ring_darts[0], unit[::-1], unit, queue)
        for face in queue:
            for d in t.faces[face]:
                if d in folds:
                    cosine = folds[d]
                    sine = (1 - cosine * cosine).sqrt()
                    normal, direction = normals[face], axes[d]
                    other = tuple(cosine * x - sine * y for x, y in zip(normal, cross(normal, direction)))
                    if not place(t.twin[d], other, tuple(-x for x in direction), queue):
                        return False
    return True


def tip_choices(parent, max_adjacent=0):
    """Clip selected fivefold tips, meeting all available (k,6,6) endpoints.

    Adjacent selected tips must meet. Each such pair contributes one ordinary
    pentagon contact, so their number bounds the result's site count below.
    """
    t = CoreTopology(parent)
    tips = {s[0] for s in t.stars if len(s) == 5 and all(t.label[d] == 3 for d in s)}
    internal = [(t.vid[d], t.vid[q]) for d, q in enumerate(t.twin)
                if d < q and t.vid[d] in tips and t.vid[q] in tips]
    boundary = []
    for star in t.stars:
        if len(star) == 3 and sum(t.label[d] == 6 for d in star) == 2:
            ray, = (d for d in star if t.label[d] == t.label[t.follow[t.twin[d]]] == 6)
            tip = t.vid[t.twin[ray]]
            if tip in tips:
                boundary.append((tip, star[0]))
    for n in range(len(tips) + 1):
        for chosen in combinations(sorted(tips), n):
            # Adjacent pentagonal clips give an ordinary opening site.
            mutual = [(a, b) for a, b in internal if a in chosen and b in chosen]
            if len(mutual) > max_adjacent:
                continue
            hits = [sorted(e) for e in mutual] + [sorted((a, b)) for a, b in boundary if a in chosen]
            yield clip(parent, dict(tips=chosen, contacts=hits)) if chosen else parent


def generate_flat_bases(flat, codes):
    parents = {simple_pass(darts(codes[k]), (5,))[0] for k in flat}
    before, after = set(), {}
    raw = 0
    with ctx.workprec(128):
        for parent in sorted(parents):
            for candidate in tip_choices(parent):
                raw += 1
                t = CoreTopology(candidate)
                if t.optional or not any(face_word(t, f) == B for f in t.faces):
                    continue
                key = fingerprint(candidate)
                if key in before or not fixed_edge_folds(candidate):
                    continue
                before.add(key)
                if fixed_frames_agree(t):
                    after[key] = candidate
    assert (len(parents), raw, len(before), len(after)) == (22, 86, 40, 39)
    assert after.keys() == flat.keys() and all(code == darts(codes[k]) for k, code in after.items())
    return dict(pentagon_parents=len(parents), independent_tip_subsets=raw,
                before_frame_test=len(before), after_frame_test=len(after))


def run():
    codes = read_gz(OUT / "residual-core-codes.json.gz")
    flat = {}
    crowned = defaultdict(set)
    sole_dodecagon = None
    for k in sorted(empty_targets()):
        t = CoreTopology(codes[k])
        large = [f for f in t.faces if len(f) >= 10]
        if not large:
            continue
        f, = large
        assert face_word(t, f) == (len(f),) * len(f)
        neighbors = ring(t, f)
        if len(f) == 12:
            assert sole_dodecagon is None and alternating(neighbors, T, Z)
            other, rim = exterior(t, f)
            assert len(rim) == 6
            words = Counter(min(a[i:] + a[:i] for a in (w, w[::-1]) for i in range(len(w)))
                            for _, w in other)
            assert words == {B: 1, R: 3, Z: 2, T: 1}
            sole_dodecagon = k
            continue
        assert len(f) == 10
        if alternating(neighbors, R, Z):
            other, rim = exterior(t, f)
            assert len(rim) == 10
            base = map_code(other + [(rim, (10,) * 10)], None)
            crowned[fingerprint(base)].add(k)
        else:
            flat[k] = (t, f)
    assert crowned.keys() == flat.keys()
    for base, (t, f) in flat.items():
        children = set()
        for phase in (0, 1):
            code = attach(t, f, phase)
            key = fingerprint(code)
            assert code == darts(codes[key])
            children.add(key)
        assert len(children) == 2 and children == crowned[base]
    assert len(set.union(*crowned.values())) == 2 * len(flat)
    counts = Counter(sum(face_word(t, f) == (5,) * 5 for f in t.faces) for t, _ in flat.values())
    assert len(flat) == 39 and sole_dodecagon
    return dict(**generate_flat_bases(flat, codes), flat_bases=len(flat), cuts_in_two_phases=2 * len(flat), decagonal_cores=3 * len(flat),
                bases_by_number_of_pentagons=dict(sorted(counts.items())), dodecagonal_core=sole_dodecagon)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    print(json.dumps(run(), indent=2))
