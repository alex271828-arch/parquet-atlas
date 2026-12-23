"""A deterministic spanning construction for positive-defect spheres with k=1.

The proof in research/srp_one_circle.tex gives a base, a finite prefix, a
single rotation about a successful edge, and a finite tail. Safe sphere and
panel steps are monotone in the known labels, so saturation contains each of
these finite parts. If it also supplies a third corner of the rotating face,
no parameter is needed. A spanning schedule alone says nothing about the
number of parameter values surviving the remaining equations.
"""
from collections import defaultdict
from itertools import combinations
from math import lcm

import closure_planning
import structural
import symbolic_plan


def _edge(a, b):
    return (a, b) if a < b else (b, a)


def _surface(faces):
    """Check the hypotheses used by the connected-start theorem."""
    if not faces or any(len(f) < 3 or any(type(v) is not int for v in f)
                        or len(set(f)) != len(f) for f in faces):
        raise ValueError('Expected simple integer face cycles')
    if len(set(map(frozenset, faces))) != len(faces):
        raise ValueError('Repeated face')
    adj, sides = defaultdict(set), defaultdict(list)
    unit = lcm(*map(len, faces))
    angles = defaultdict(int)
    for i, f in enumerate(faces):
        for j, v in enumerate(f):
            w = f[j-1]
            sides[_edge(v, w)].append(i)
            adj[v].add(w)
            adj[w].add(v)
            angles[v] += unit - 2 * (unit // len(f))
    if any(len(pair) != 2 for pair in sides.values()) or len(adj)-len(sides)+len(faces) != 2:
        raise ValueError('Expected a closed spherical map')
    if any(len(adj[v]) < 3 or angles[v] >= 2*unit for v in adj):
        raise ValueError('Expected minimum degree three and strictly positive angle defects')
    seen = {min(adj)}
    todo = list(seen)
    while todo:
        v = todo.pop()
        for w in adj[v] - seen:
            seen.add(w)
            todo.append(w)
    if len(seen) != len(adj):
        raise ValueError('Expected a connected sphere')
    # No two faces may share a diagonal. Together with two uses per edge,
    # this makes each vertex link simple and 2-regular. Its size is at
    # most five, so it is one cycle.
    pairs = set(sides)
    for f in faces:
        for i, j in combinations(range(len(f)), 2):
            if j-i in (1, len(f)-1):
                continue
            key = _edge(f[i], f[j])
            if key in pairs:
                raise ValueError('Two faces share a diagonal')
            pairs.add(key)
    return adj, sides


def _core(adj, vertices):
    live = set(vertices)
    todo = [v for v in live if len(adj[v] & live) <= 3]
    while todo:
        v = todo.pop()
        if v not in live:
            continue
        live.remove(v)
        for w in adj[v] & live:
            if len(adj[w] & live) == 3:
                todo.append(w)
    return live


def _successful_edges(adj):
    # After the free deletions a single edge can only start a cascade
    # at an endpoint of degree four in H. Deleting that vertex then
    # forgets which of its four edges was marked.
    h = _core(adj, adj)
    good = set()
    for v in h:
        peers = adj[v] & h
        if len(peers) == 4 and not _core(adj, h - {v}):
            good.update(_edge(v, w) for w in peers)
    return good


def is_one(faces):
    """Return whether the map is in the k=1 domain, without chart search."""
    try:
        adj, _ = _surface(faces)
    except (TypeError, ValueError):
        return False
    return bool(_successful_edges(adj))


def _prefixes(faces, data, full, openings):
    """Stop the seed when the stationary face of each opening is ready."""
    base = full['base_face']
    at = dict.fromkeys(faces[base], 0)
    for i, step in enumerate(full['steps'], 1):
        for v in (step['added'] if step['kind'] == 'panel' else [step['vertex']]):
            at[v] = i
    fs = data['face_sets']
    seeds = {}
    for edge, parent, child in openings:
        if not fs[parent] <= at.keys() or len(fs[child] & at.keys()) != 2:
            continue
        stop = max(at[v] for v in fs[parent])
        if stop not in seeds:
            steps = full['steps'][:stop]
            known = {v for v in at if at[v] <= stop}
            seeds[stop] = dict(base_face=base, steps=steps, reached=sorted(known), complete=False,
                               binary_steps=sum(s['kind'] == 'sphere' for s in steps),
                               unresolved_vertices=sorted(set(data['vertices']) - known),
                               extension_bound=None, input_face_sha256=full['input_face_sha256'])
        seed = seeds[stop]
        a, b = edge
        f = faces[child]
        if f[(f.index(a)+1) % len(f)] != b:
            a, b = b, a
        parameter = dict(kind='hinged_face', face=child, anchors=[a,b],
                         added=sorted(fs[child] - set(edge)))
        yield seed, parameter


def _cost(data, seed, parameter, tail):
    """Favor early checks involving the rotation and shallow sphere towers.

    A chord between points carried by a common rigid frame is independent
    of the angle. Other redundant chords may still be identities. The
    score only orders already spanning constructions.
    """
    known = set(seed['reached'])
    # Bit 1 is the seed frame and bit 2 is the rotating face frame.
    # The two axis vertices belong to both. Three centers in a common
    # frame carry each discrete sphere or panel branch in that frame.
    frame = dict.fromkeys(known, 1)
    frame.update(dict.fromkeys(parameter['anchors'], 3))
    frame.update(dict.fromkeys(parameter['added'], 2))
    known.update(parameter['added'])
    depth = dict.fromkeys(known, 0)
    first = None
    binary = seed['binary_steps']
    for i, step in enumerate([None, *tail['steps']]):
        if step is None:
            added = set(parameter['added'])
            used = data['face_sets'][parameter['face']]
        else:
            sphere = step['kind'] == 'sphere'
            binary += int(sphere)
            anchors = step['anchors']
            used = set(anchors) if sphere else data['face_sets'][step['face']]
            added = {step['vertex']} if sphere else set(step['added'])
            level = max(depth[v] for v in anchors) + int(sphere)
            depth.update(dict.fromkeys(added, level))
            a,b,c = anchors
            frame.update(dict.fromkeys(added, frame[a] & frame[b] & frame[c]))
        if first is None:
            levels = [max(depth[v], depth[w]) for v in added
                      for w in data['chords'][v].intersection(known) - used
                      if not frame[v] & frame[w]]
            if levels:
                first = binary, min(levels), i
        known.update(added)
    first = first or (len(known)+1,)*3
    return (first[0], seed['binary_steps'], first[1], max(depth.values()), binary,
            first[2], seed['base_face'], parameter['face'])


def _check_finite(faces, plan):
    if not plan['complete'] or plan['input_face_sha256'] != symbolic_plan._face_digest(faces):
        raise ValueError('Expected a complete finite plan for these faces')
    _, reached = symbolic_plan.lower_steps(faces, plan['steps'], faces[plan['base_face']])
    if reached != set().union(*map(set, faces)) or sorted(reached) != plan['reached']:
        raise ValueError('Finite plan did not span the map')


def finite_poses(faces, plan):
    """Yield (exact points, sign word) for each finite leaf, before geometry.

    An unresolved operation propagates to the caller. Exhaustion certifies
    coverage only if the iterator ran to completion without an exception.
    """
    import runtime
    _check_finite(faces, plan)
    stack = [(runtime.initial(faces, plan['base_face']), [])]
    while stack:
        points, word = stack.pop()
        if len(word) == len(plan['steps']):
            yield points, word
            continue
        try:
            children = runtime.children(faces, points, plan['steps'][len(word)])
        except runtime.Excluded:
            continue
        for i in reversed(range(len(children))):
            stack.append((children[i], word + [i]))


def _narrow_pivots(data, known, tail):
    """Minimize dependencies at the next lift, keeping the same label order.

    In particular do not divide by a Gram determinant involving two
    independent heights if the same tip can use one height instead.
    """
    def chord(i,j):
        return data["metric"].get(_edge(i,j))
    deps = {i: frozenset() for i in known}
    for step in tail["steps"]:
        if step["kind"] == "panel":
            parents = frozenset().union(*(deps[i] for i in step["anchors"]))
            deps.update(dict.fromkeys(step["added"],parents))
            continue
        v = step["vertex"]
        choices = []
        for triple in combinations(sorted(data["chords"][v] & deps.keys()),3):
            proof = structural.sphere_certificate(v,triple,data["face_sets"],data["metric"])
            if proof is None:
                continue
            parents = frozenset().union(*(deps[i] for i in triple))
            witnesses = [w for w in deps if w not in triple
                         and all(chord(w,i) == chord(v,i) for i in triple)]
            if witnesses:
                parents = parents | deps[witnesses[0]]
            missing = sum(chord(i,j) is None for i,j in combinations(triple,2))
            score = (not witnesses, len(parents), missing, triple)
            choices.append((score, proof, parents if witnesses else parents | {v}))
        _, (anchors, certificate), deps[v] = min(choices, key=lambda item:item[0])
        step.update(anchors=anchors, noncollinearity=certificate)


def choose(faces):
    """Return (safe_plan, checked_lowering) or (None, finite_plan) for k=1."""
    adj, sides = _surface(faces)
    edges = _successful_edges(adj)
    if not edges:
        raise ValueError('Expected k=1 under hinge marking')
    openings = [(e, i, j) for e in sorted(edges) for i, j in (sides[e], sides[e][::-1])]
    # Trivalent hinge shortcuts lower to a regular-face sphere plus a
    # panel. Emit those primitives directly, independent of face winding.
    data = dict(structural.prepare(faces), hinges=[])
    digest = symbolic_plan._face_digest(faces)
    candidates = {}
    for tried, base in enumerate(sorted(range(len(faces)), key=lambda i: (-len(faces[i]), i)), 1):
        full = structural.from_base(faces, base, data)
        full['input_face_sha256'] = digest
        if full['complete']:
            full.update(islands=data['islands'], chord_conflicts=data['conflicts'], bases_tried=tried)
            _check_finite(faces, full)
            return None, full
        for seed, parameter in _prefixes(faces, data, full, openings):
            # Equal known sets after rotation have exactly the same tail.
            labels = frozenset(seed['reached'] + parameter['added'])
            cost = (seed['binary_steps'], len(seed['steps']), -len(faces[base]), base, parameter['face'])
            if labels not in candidates or cost < candidates[labels][0]:
                candidates[labels] = cost, seed, parameter
    best = None
    for labels, (_, seed, parameter) in candidates.items():
        tail = structural.from_base(faces, seed['base_face'], data, initial_known=labels)
        if not tail['complete']:
            continue
        score = _cost(data, seed, parameter, tail)
        if best is None or score < best[0]:
            best = score, seed, parameter, tail
    if best is None:
        raise ValueError('No spanning chart found for a k=1 sphere')
    score, seed, parameter, tail = best
    _narrow_pivots(data, seed["reached"]+parameter["added"], tail)
    equations = closure_planning.closures(faces, data, seed, parameter, tail['steps'])
    safe = dict(route='one_parameter_closure_candidate', seed=seed, ranking=dict(cost=list(score)),
                best=dict(parameter=parameter, tail=tail, closures=equations))
    plan = symbolic_plan.lower(faces, safe)
    if plan['reached'] != data['vertices']:
        raise ValueError('Lowered one-parameter plan did not span the map')
    return safe, plan
