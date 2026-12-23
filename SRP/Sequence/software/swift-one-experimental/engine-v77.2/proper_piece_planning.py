"""Two fixed-circle covers with proper-star and finite distance extensions.

Only original regular faces/chords supply construction facts. Proper-star
placements are necessary for a non-self-intersecting realization; they are not
identities on the larger metric variety. Neither a complete construction nor
the presence of remaining equations proves a finite solution set.

Every uncertain linear rank retains the certified three-sphere fallback; every
three-sphere construction retains both signs and all inconclusive singular
boxes. Parameter charts cover two full circles, including their seams.
"""
from collections import defaultdict
from hashlib import sha256
from itertools import combinations
import json

import structural as S


def _pair(a, b):
    return tuple(sorted((a, b)))


def _exact(q):
    return [str(x) for x in q]


def _prescriptions(faces):
    out = defaultdict(lambda: defaultdict(list))
    for fi, f in enumerate(faces):
        for a, b in combinations(range(len(f)), 2):
            out[_pair(f[a], f[b])][S.chord(len(f), b-a)].append(fi)
    return out


def paired_polygon_stars(faces):
    """Find two actual opposite polygon sectors forcing the sum-collinear branch.

At v the actual sectors are (r0,r3) and (r1,r2), both with dot product b.
Original chord constraints give r0.r1=r2.r3=a>b. The four rays are unit.
If their difference vectors were parallel, their proportionality is positive
because 2(a-b)>0; opposite ACTUAL sectors would intersect in their interiors.
Thus the sum vectors are collinear. a+b != 0 gives a unique missing ray with
denominator |r1+r3|^2 >= (a+b)^2 > 0.
"""
    supplied = _prescriptions(faces)
    incident = defaultdict(list)
    for fi, f in enumerate(faces):
        for i, v in enumerate(f):
            incident[v].append((fi, f[i-1], f[(i+1) % len(f)]))
    out = []
    seen = set()
    for v, corners in sorted(incident.items()):
        for (fi, u, w), (gi, x, y) in combinations(corners, 2):
            if set(faces[fi]) & set(faces[gi]) != {v}:
                continue
            if len({u, w, x, y}) != 4:
                continue
            bk = S.chord(len(faces[fi]), 2)
            if bk != S.chord(len(faces[gi]), 2):
                continue
            bd = S.exact_chord(bk)
            if bd is None:
                continue
            b = S.sub((S.Q(1), S.Q(0)), S.scale(bd, S.Q(1, 2)))
            for e1, e2 in ((x, y), (y, x)):
                cross0, cross1 = _pair(u, e1), _pair(e2, w)
                for ak in sorted(set(supplied[cross0]) & set(supplied[cross1])):
                    ad = S.exact_chord(ak)
                    if ad is None:
                        continue
                    a = S.sub((S.Q(1), S.Q(0)), S.scale(ad, S.Q(1, 2)))
                    c = S.add(a, b)
                    if not S.positive(S.sub(a, b)) or c == (0, 0):
                        continue
                    rays = [u, e1, e2, w]
                    canonical = (v, tuple(sorted((fi, gi))), tuple(sorted((cross0, cross1))), ak)
                    if canonical in seen:
                        continue
                    seen.add(canonical)
                    out.append(dict(
                        center=v, rays=rays, actual_sector_faces=[fi, gi],
                        cross_chord_witnesses=[dict(pair=list(p), squared_chord=list(ak),
                            face_id=supplied[p][ak][0]) for p in (cross0, cross1)],
                        cosine_a=_exact(a), cosine_b=_exact(b),
                        numerator=_exact(S.scale(c, 2)),
                        denominator_lower=_exact(S.mul(c, c)), denominator_upper=4,
                        proof='two_actual_opposite_sectors_cross_if_difference_branch',
                        requires_proper_face_intersections=True,
                        exceptional_denominator_branch='impossible by exact positive lower bound'))
    return out


def _gain(faces, known, v):
    return sum(len(set(f)-known) for f in faces if v in f and len(set(f)&known) >= 2)


def _sphere_step(faces, data, target, known):
    anchors = sorted(known & data['chords'][target])
    if len(anchors) < 3:
        return None
    proof = S.sphere_certificate(target, anchors, data['face_sets'], data['metric'])
    if proof is None:
        return None
    chosen, certificate = proof
    result = dict(kind='sphere', vertex=target, anchors=chosen,
                  squared_radii=[list(data['metric'][_pair(target, v)]) for v in chosen],
                  noncollinearity=certificate, retain_signs=[-1, 1],
                  uncertain_numeric_denominator='retain branch with coarse bounds or subdivide')
    # Prefer the cancellation-friendly equal-unit frame whenever its center
    # has known unit distances to the other two anchors. No variable normal
    # is normalized; the signed-height formula can use the raw cross product.
    for triple in combinations(anchors, 3):
        if any(data['metric'][_pair(target, v)] != (1, 1) for v in triple):
            continue
        for center in triple:
            others = sorted(set(triple)-{center})
            if all(data['metric'].get(_pair(center, v)) == (1, 1) for v in others):
                result.update(anchors=[center]+others, squared_radii=[[1, 1]]*3,
                              noncollinearity=dict(rule='equal_radii_injective'),
                              frame='unit_center_pair', center=center,
                              other_anchors=others)
                return result
    return result


def finite_closure(faces, known, stars=None):
    """Plan a necessary finite extension, preserving uncertain-rank alternatives."""
    data = S.prepare(faces)
    known = set(known)
    stars = paired_polygon_stars(faces) if stars is None else stars
    steps = []
    while known != set(data['vertices']):
        panels = [(len(set(f)-known), fi) for fi, f in enumerate(faces)
                  if len(set(f)&known) >= 3 and set(f)-known]
        if panels:
            _, fi = min(panels, key=lambda row: (-row[0], row[1]))
            added = sorted(set(faces[fi])-known)
            steps.append(dict(kind='panel', face=fi, anchors=sorted(set(faces[fi])&known)[:3], added=added))
            known.update(added)
            continue
        available = []
        for index, star in enumerate(stars):
            if star['center'] not in known:
                continue
            missing = set(star['rays'])-known
            if len(missing) != 1:
                continue
            target = next(iter(missing))
            j = star['rays'].index(target)
            other = star['rays'][(j+2) % 4]
            a, b = star['rays'][(j+1) % 4], star['rays'][(j-1) % 4]
            available.append((-_gain(faces, known, target), target, index, other, a, b))
        if available:
            _, target, index, other, a, b = min(available)
            star = stars[index]
            steps.append(dict(kind='proper_star', vertex=target, center=star['center'],
                              other=other, sum_anchors=[a, b], star_index=index,
                              denominator_lower=star['denominator_lower'],
                              numerator=star['numerator'], added=[target]))
            known.add(target)
            continue
        options = []
        for target in sorted(set(data['vertices'])-known):
            step = _sphere_step(faces, data, target, known)
            if step is None:
                continue
            anchors = sorted(known & data['chords'][target])
            if len(anchors) >= 4:
                step = dict(kind='multisphere', vertex=target, anchors=anchors,
                            squared_radii=[list(data['metric'][_pair(target, v)]) for v in anchors],
                            linear_origin=anchors[0],
                            linear_system='all original sphere differences',
                            solve_only_if='an outward 3x3 determinant excludes zero',
                            check_all_unused_linear_rows=True, fallback=step,
                            rank_uncertain='execute fallback; never discard or assume generic rank')
            options.append((-_gain(faces, known, target), -len(anchors), target, step))
        if not options:
            break
        step = min(options, key=lambda row: row[:3])[3]
        steps.append(step)
        known.add(step['vertex'])
    return dict(steps=steps, reached=sorted(known),
                unresolved_vertices=sorted(set(data['vertices'])-known),
                complete=known == set(data['vertices']),
                worst_case_binary_steps=sum(x['kind'] in ('sphere', 'multisphere') for x in steps),
                proper_star_steps=sum(x['kind'] == 'proper_star' for x in steps))


def fixed_circles(faces, base, data):
    known = set(faces[base])
    for target in sorted(set(data['vertices'])-known):
        anchors = sorted(data['chords'][target] & known)
        for a, b in combinations(anchors, 2):
            keys = (data['metric'][_pair(a, b)], data['metric'][_pair(target, a)],
                    data['metric'][_pair(target, b)])
            if not S.heron(keys):
                continue
            yield dict(kind='fixed_circle', vertex=target, anchors=[a, b],
                       squared_anchor_distance=list(keys[0]),
                       squared_radii=[list(keys[1]), list(keys[2])],
                       frame=dict(normal='positive fixed base-face normal',
                                  radial='normal cross oriented unit anchor edge'),
                       parameter=dict(charts=[-1, 1], interval=[-1, 1],
                           cosine='chart*(1-t*t)/(1+t*t)',
                           sine='chart*2*t/(1+t*t)'),
                       radius_positive='exact positive Heron determinant of prescribed triangle')


def plan(faces, base_face=None):
    """Rank all two-circle recipes; optional base preserves an existing gauge."""
    faces = [list(f) for f in faces]
    data = S.prepare(faces)
    stars = paired_polygon_stars(faces)
    candidates = []
    bases = range(len(faces)) if base_face is None else [base_face]
    for base in bases:
        circles = list(fixed_circles(faces, base, data))
        for first, second in combinations(circles, 2):
            if first['vertex'] == second['vertex']:
                continue
            known = set(faces[base]) | {first['vertex'], second['vertex']}
            tail = finite_closure(faces, known, stars)
            if not tail['complete']:
                continue
            prefix = set(known)
            for step in tail['steps']:
                if step['kind'] in ('sphere', 'multisphere'):
                    break
                prefix.update(step.get('added', []))
            item = dict(base_face=base, fixed_face_vertices=faces[base],
                        seed_gauge='metric.panel(n) in supplied cyclic face order, positive z normal',
                        parameters=[first, second], tail=tail,
                        deterministic_prefix_reached=len(prefix))
            candidates.append(item)
    candidates.sort(key=lambda x: (x['tail']['worst_case_binary_steps'],
        -x['deterministic_prefix_reached'], -x['tail']['proper_star_steps'],
        len(x['tail']['steps']), -len(faces[x['base_face']]),
        # Among equally small constructions, retain extra sphere-difference
        # equations before falling back to arbitrary face/vertex labels.
        # This ranks recipes only: no independence or rigidity is assumed.
        -sum(max(0, len(step['anchors'])-4) for step in x['tail']['steps']
             if step['kind'] == 'multisphere'),
        x['base_face'], tuple((p['vertex'], p['anchors']) for p in x['parameters'])))
    return dict(schema='proper-piece-fixed-two-circle-cover-v1',
                input_face_sha256=sha256(json.dumps(faces, separators=(',', ':')).encode()).hexdigest(),
                supported=bool(candidates), candidates=candidates, stars=stars,
                selected=candidates[0] if candidates else None,
                parameter_domain=dict(charts=[[-1, -1], [-1, 1], [1, -1], [1, 1]],
                                      boxes=[[-1, 1], [-1, 1]], include_seams=True),
                remaining_equations='all original prescribed face chords; never assume implied closure',
                admissibility='all original faces; injectivity; full body checks after reconstruction',
                conclusion='necessary cover only; enumeration remains open until every domain and finite branch is resolved')
