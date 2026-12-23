"""Find a two-contact, two-closure patch construction from cyclic faces."""
import argparse
from itertools import combinations
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent


def edge(a, b):
    return frozenset((a, b))


def boundary(f):
    return {edge(a, b) for a, b in zip(f, f[1:] + f[:1])}


def starting_contact(faces, base, i):
    """A full alternating four-sector star, including both intervening triangles."""
    v, a, b = base[i], base[i - 1], base[(i + 1) % len(base)]
    star = [f for f in faces if v in f]
    if len(star) != 4:
        return None
    tips = []
    for anchor in (a, b):
        triangles = [f for f in star if len(f) == 3 and anchor in f]
        if len(triangles) != 1:
            return None
        tips.append(next(p for p in triangles[0] if p not in (v, anchor)))
    x, y = tips
    if x == y:
        return None
    for f in star:
        if len(f) != 5 or f == base:
            continue
        for order in (f, f[::-1]):
            j = order.index(v)
            opposite = order[j:] + order[:j]
            if opposite[1] == x and opposite[-1] == y:
                return dict(v=v, before=a, after=b, wing=x, other=y, opposite=opposite)


def unit_lifts(known, target, fixed, all_edges):
    """Find an order and three centers for each constructed vertex."""
    if known == target:
        yield [], fixed
        return
    for x in sorted(target - known, key=label_order):
        centers = [p for p in sorted(known, key=label_order) if edge(p, x) in all_edges]
        for pivot in centers:
            ends = [p for p in centers if edge(p, pivot) in fixed]
            for a, b in combinations(ends, 2):
                step = (x, pivot, a, b)
                new_fixed = fixed | {edge(x, v) for v in (pivot, a, b)}
                for later, final in unit_lifts(known | {x}, target, new_fixed, all_edges):
                    yield [step] + later, final


def label_order(v):
    return isinstance(v, str), v


def discover(faces):
    """Return plans only after every original face metric has been accounted for."""
    if any(len(f) not in (3, 5) or len(set(f)) != len(f) for f in faces):
        return
    pentagons = [f for f in faces if len(f) == 5]
    if len(pentagons) != 4:
        return
    all_edges = set.union(*(boundary(f) for f in faces))
    vertices = set.union(*(set(f) for f in faces))
    for base in pentagons:
        contacts = [c for i in range(5) if (c := starting_contact(faces, base, i))]
        for left, right in combinations(contacts, 2):
            initial = set(base) | set(left['opposite']) | set(right['opposite'])
            if len(initial) != 13:
                continue
            fixed = boundary(base)
            for c in (left, right):
                fixed |= boundary(c['opposite']) | {edge(c['before'], c['wing']), edge(c['after'], c['other'])}
            remaining = [f for f in pentagons if not set(f) <= initial]
            if len(remaining) != 1:
                continue
            last = remaining[0]
            for i in range(5):
                # Both directions give the same terminal Gram test with interchanged supports.
                terminal = last[i:] + last[:i]
                a, b, c, d, e = terminal
                target = vertices - {c, d, e}
                if not initial <= target:
                    continue
                for steps, made in unit_lifts(initial, target, fixed, all_edges):
                    if edge(a, b) in made:
                        continue
                    external = all_edges - made - boundary(terminal)
                    us = [p for p in target if edge(b, p) in made and edge(c, p) in external]
                    vs = [p for p in target if edge(a, p) in made and edge(e, p) in external]
                    for u in sorted(us, key=label_order):
                        for v in sorted(vs, key=label_order):
                            if external == {edge(c, u), edge(e, v)}:
                                yield dict(base=base, contacts=[left, right], lifts=steps,
                                           terminal=terminal, supports=[u, v],
                                           first_closure_unit_edge=[a, b],
                                           terminal_closure_unit_edges=[[c, u], [e, v]])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input', type=Path, default=HERE / 'local-witness.json',
                        help='JSON list of face cycles, or object with faces; no coordinates read')
    parser.add_argument('--out', type=Path, default=HERE / 'fold_patch.json')
    args = parser.parse_args()
    data = json.loads(args.input.read_text())
    faces = data['faces'] if isinstance(data, dict) else data
    if isinstance(faces, dict):
        faces = list(faces.values())
    plan = next(discover(faces), None)
    record = dict(scope='construction from supplied face cycles; fold search not run',
                  plan=plan)
    args.out.write_text(json.dumps(record, indent=2) + '\n')
    return 0 if plan else 3


if __name__ == '__main__':
    raise SystemExit(main())
