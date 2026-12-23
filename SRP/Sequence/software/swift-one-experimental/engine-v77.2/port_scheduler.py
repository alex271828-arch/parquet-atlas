"""Conditional finite port scheduling; exact incidence/fractions only."""
from collections import defaultdict, deque
from fractions import Fraction
from hashlib import sha256
from itertools import combinations
import json
from time import monotonic


class Budget(Exception):
    pass


def ray_order(degree, positions):
    """Henneberg-I witness on cycle edges and selected known diagonals.

    No angle/coordinate is evaluated. A mutual dot of already constructed
    anchors may be computed later; target-to-anchor dots must be prescribed.
    """
    if degree not in (4, 5):
        raise ValueError('Finite ray order requires a supported degree4 or degree5 star')
    count = 1 if degree == 4 else 2
    chosen = sorted(set(positions))[:count]
    if len(chosen) != count or any(not 0 <= i < degree for i in chosen):
        raise ValueError('Insufficient distinct known port positions')
    edges = {tuple(sorted((i, (i+1) % degree))) for i in range(degree)}
    diagonals = [tuple(sorted(((i-1) % degree, (i+1) % degree))) for i in chosen]
    edges.update(diagonals)
    for i in range(degree):
        anchor = [i, (i+1) % degree]; known = set(anchor); steps = []
        while len(known) < degree:
            options = [(v, tuple(a)) for v in range(degree) if v not in known
                       for a in combinations(sorted(known), 2)
                       if all(tuple(sorted((v, w))) in edges for w in a)]
            if not options:
                break
            v, pair = min(options); steps.append(dict(ray=v, anchors=list(pair))); known.add(v)
        if len(known) == degree:
            return dict(selected_positions=chosen, selected_diagonals=[list(e) for e in diagonals],
                        anchor_pair=anchor, steps=steps, raw_ray_branch_exponent=len(steps))
    raise ValueError('Known port pattern has no supported finite ray construction')


class Context:
    def __init__(self, report):
        if report.get('schema') != 'necessary-edge-port-incidence-v1':
            raise ValueError('Unsupported source incidence schema')
        self.report = report
        self.classes = {row['id'] for row in report['classes']}
        if len(self.classes) != len(report['classes']) or self.classes != set(range(len(self.classes))):
            raise ValueError('Port classes must be unique dense IDs')
        self.pins = {row['id'] for row in report['classes'] if row['pin_sources']}
        self.stars, self.eligibility, self.occurrences = {}, {}, defaultdict(list)
        for star in report['stars']:
            v, degree = star['vertex'], star['degree']
            ports, sizes = star['port_classes'], star['corner_sizes']
            if (v in self.stars or type(degree) is not int or degree < 3
                or len(star['rays']) != degree or len(set(star['rays'])) != degree
                or len(ports) != degree or len(sizes) != degree
                or len(star['corner_faces']) != degree or not set(ports) <= self.classes
                or any(type(n) is not int or n < 3 for n in sizes)):
                raise ValueError('Malformed saved star association')
            angle = sum((Fraction(n-2, n) for n in sizes), Fraction())
            eligible = degree in (3, 4, 5) and angle < 2
            self.stars[v] = star
            self.eligibility[v] = dict(vertex=v, degree=degree, angle_sum_over_pi=[angle.numerator, angle.denominator],
                                      eligible=eligible, corner_faces=list(star['corner_faces']), corner_sizes=list(sizes),
                                      reason=None if eligible else 'strict_angle_budget_or_supported_degree_failed')
            if degree == 3 and not set(ports) <= self.pins:
                raise ValueError('Saved trivalent pin source incomplete')
            for i, cid in enumerate(ports):
                self.occurrences[cid].append((v, i))

    def closure(self, initial, deadline=float('inf'), stop=lambda: False):
        if stop() or monotonic() >= deadline:
            raise Budget('shared_deadline_or_interrupt')
        known = set(initial)
        if not known <= self.classes:
            raise ValueError('Unknown seed class')
        counts, queue, queued = defaultdict(int), deque(), set()
        events = []

        def update(cid):
            for v, position in self.occurrences[cid]:
                counts[v] += 1  # Distinct positions count even if their class aliases.
                degree = self.stars[v]['degree']
                threshold = 1 if degree == 4 else 2 if degree == 5 else None
                if (threshold is not None and self.eligibility[v]['eligible']
                    and counts[v] >= threshold and v not in queued):
                    queue.append(v); queued.add(v)

        for cid in sorted(known):
            update(cid)
        while queue:
            if stop() or monotonic() >= deadline:
                raise Budget('shared_deadline_or_interrupt')
            v = queue.popleft(); star = self.stars[v]
            added = sorted(set(star['port_classes'])-known)
            if not added:
                continue
            positions = [i for i, cid in enumerate(star['port_classes']) if cid in known]
            witness = ray_order(star['degree'], positions)
            events.append(dict(vertex=v, known_positions=positions,
                               known_class_values=sorted(set(star['port_classes']) & known),
                               added_classes=added, hypothesis=self.eligibility[v], ray_order=witness,
                               output_kind='joint_local_port_tuple_all_signed_ray_branches'))
            known.update(added)
            for cid in added:
                update(cid)
        return known, events

    def triangle_components(self):
        vertices, face_edges, corner_sizes = defaultdict(set), defaultdict(list), defaultdict(set)
        for star in self.stars.values():
            for fi, n in zip(star['corner_faces'], star['corner_sizes']):
                corner_sizes[fi].add(n)
        for edge in self.report['edges']:
            if edge['port_class'] not in self.classes or len(edge['vertices']) != 2 or len(edge['faces']) != 2:
                raise ValueError('Malformed saved edge provenance')
            for face in edge['faces']:
                vertices[face].update(edge['vertices']); face_edges[face].append(edge)
        triangles, qualified = set(), set()
        for fi, vs in vertices.items():
            if corner_sizes[fi] != {len(vs)}:
                raise ValueError('Saved corner/face size mismatch')
            if len(vs) == 3:
                if len(face_edges[fi]) != 3:
                    raise ValueError('Triangle edge record incomplete')
                triangles.add(fi)
                if all(self.eligibility[v]['eligible'] for v in vs):
                    qualified.add(fi)
        adjacent = {fi: set() for fi in qualified}
        for edge in self.report['edges']:
            a, b = edge['faces']
            if a in qualified and b in qualified:
                adjacent[a].add(b); adjacent[b].add(a)
        components, remaining = [], set(qualified)
        while remaining:
            todo, found = [min(remaining)], set()
            while todo:
                fi = todo.pop()
                if fi in found:
                    continue
                found.add(fi); todo.extend(adjacent[fi]-found)
            remaining -= found; first = min(found)
            components.append(dict(faces=sorted(found), representative=first,
                                   representative_vertices=sorted(vertices[first]),
                                   seed_classes=sorted({e['port_class'] for e in face_edges[first]}-self.pins)))
        return dict(qualified_components=components, unqualified_triangles=sorted(triangles-qualified),
                    triangle_count=len(triangles))


def schedule(report, *, deadline=float('inf'), stop=lambda: False, max_trials=512):
    """A seed upper bound plus a full conditional cover, never a minimum claim."""
    if type(max_trials) is not int or max_trials < 0:
        raise ValueError('Nonnegative trial allowance required')
    context = Context(report); triangles = context.triangle_components()
    seeds, known, events, trials = [], set(context.pins), [], []
    selected_triangle = None; greedy = []; truncated = None

    def trial(initial, description):
        if len(trials) >= max_trials:
            raise Budget('trial_allowance')
        entry = dict(description, status='started')
        trials.append(entry)  # Count the attempted trial even if interrupted.
        try:
            reached, trace = context.closure(initial, deadline, stop)
        except Budget:
            entry['status'] = 'interrupted'
            raise
        encoded = json.dumps(trace, sort_keys=True, separators=(',', ':')).encode()
        entry.update(status='completed', reached_count=len(reached), event_count=len(trace),
                     trace_sha256=sha256(encoded).hexdigest())
        return reached, trace

    try:
        known, events = context.closure(context.pins, deadline, stop)
        best = (len(known), 0, -1); best_value = ([], known, events, None)
        if known != context.classes:
            for component in triangles['qualified_components']:
                trial_seeds = component['seed_classes']
                reached, trace = trial(context.pins | set(trial_seeds),
                                       dict(kind='qualified_triangle', representative=component['representative'],
                                            seed_classes=trial_seeds))
                score = (len(reached), -len(trial_seeds), -component['representative'])
                if score > best:
                    best = score; best_value = (list(trial_seeds), reached, trace, component['representative'])
                # All representatives still need recording unless allowance stops.
                seeds, known, events, selected_triangle = best_value
        while known != context.classes:
            best_gain, chosen = -1, None
            for cid in sorted(context.classes-known):
                reached, trace = trial(known | {cid}, dict(kind='single_class', seed_class=cid, known_before=len(known)))
                gain = len(reached)-len(known)
                if gain > best_gain:
                    best_gain, chosen = gain, (cid, reached, trace)
            cid, reached, trace = chosen
            seeds.append(cid); greedy.append(dict(seed_class=cid, gain=best_gain, event_start=len(events)))
            events.extend(trace); known = reached
    except Budget as error:
        truncated = str(error)
    # A trial interrupted before return is never committed as partial propagation.
    fallback = sorted(context.classes-known)
    seeds.extend(fallback); known.update(fallback)
    if known != context.classes or len(seeds) != len(set(seeds)) or set(seeds) & context.pins:
        raise AssertionError('Incomplete or duplicated seed cover')
    return dict(schema='conditional-finite-port-schedule-v1',
                initial_pin_classes=sorted(context.pins), seed_classes=seeds, seed_count=len(seeds),
                selected_triangle=selected_triangle, triangle_inventory=triangles,
                trials=trials, trial_count=len(trials), max_trials=max_trials, greedy_additions=greedy,
                completed_trial_count=sum(t['status'] == 'completed' for t in trials),
                events=events, event_count=len(events), fallback_seed_classes=fallback,
                heuristic_truncated=truncated is not None, truncation_reason=truncated,
                final_known_classes=sorted(known), conditional_port_coverage_complete=True,
                ineligible_stars=[v for v in context.eligibility.values() if not v['eligible']],
                pin_conflicts=list(report['pin_conflicts']),
                raw_local_branch_exponent=sum(e['ray_order']['raw_ray_branch_exponent'] for e in events),
                original_constraints_retained=True, minimum_seed_count_proved=False,
                seed_image_finite=False, classification_complete=False, realization_count=None,
                scope='For fixed seed values and admissible injective realizations only. Full joint signs, all original local/global constraints, seed closures and body admissibility remain.')
