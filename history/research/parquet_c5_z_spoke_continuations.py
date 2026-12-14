"""Long-base cycles after completing the far end of a marked seed spoke.

Count formal whole first layers with one marked spoke and its ordered exterior
vertex fan up to stabilizers of the seed belt. Include spokes whose vertex is
incident to just its two adjacent panels before adding the fan; a triangular
edge panel identifies the end with that of the next spoke and is skipped.
The exterior fan is assigned whole face words with a marked corner and its
initial and final edges fixed. We test the angle perimeter and polygon
inequality at that vertex, without fixing folds or assuming a flat section.
The dual graph on the first-layer slots is a cycle. The new fan supplies a
second route between its two neighboring slots. Check the short cycle at the
marked vertex and rule out both long ways around the pentagon.
"""
from collections import Counter
from functools import cache
from itertools import combinations, product
from math import comb, prod
from parquet_c5_anchored import BUDGET, OUT, SEED, WORDS, load, save
from parquet_belt_symmetry import belt_symmetries
from parquet_trivalent_panel_screen import flip_panel

UNITS = {3: 10, 4: 15, 5: 18, 6: 20}  # 6 degrees


def reversed_corner(word):
    return word[:1] + word[:0:-1]


def trapezoid(w):
    return len(w) == 4 and set(w) == {3, 6} and w[0] != w[2]


def slots(ring):
    out = {}
    for i, f in enumerate(ring):
        out[i, -1] = BUDGET.edge_words(f[-1], ring[(i+1) % 5][0])
        for j, x in enumerate(f[1:-1]):
            out[i, j] = BUDGET.corner_words(x)
    return out


def image(slot, g, ring):
    i, a = slot
    k, sign = g
    if sign == 1:
        return (k+i) % 5, a
    if a == -1:
        return (k-i-1) % 5, a
    return (k-i) % 5, len(ring[i])-3-a


def moved_word(slot, w, g):
    if g[1] == 1:
        return w
    return flip_panel(w) if slot[1] == -1 else reversed_corner(w)


def panel_fixed(domains, ring, g, forced):
    """Independent slot orbits, with an optional word on two selected slots."""
    seen = set()
    counts = []
    for slot, ws in domains.items():
        if slot in seen:
            continue
        q = slot
        choices = [(w, w) for w in ws]
        while q not in seen:
            seen.add(q)
            if q in forced:
                choices = [(start, w) for start, w in choices if w == forced[q]]
            choices = [(start, moved_word(q, w, g)) for start, w in choices]
            q = image(q, g, ring)
        assert q == slot
        counts.append(sum(w == start for start, w in choices))
    return prod(counts)


def layers_by_vulnerable_spokes(ring, domains, group, pairs):
    """Factorial moments of the number of vulnerable spokes on a full layer."""
    assert len({(p['corner'], p['spoke']) for p in pairs}) == len(pairs)
    moments = []
    for n in range(len(pairs)+1):
        fixed = 0
        for subset in combinations(pairs, n):
            constraints = [(p[side+'_slot'], p[side+'_word'])
                           for p in subset for side in ('left','right')]
            forced = dict(constraints)
            if any(forced[slot] != value for slot, value in constraints):
                continue
            fixed += sum(panel_fixed(domains, ring, g, forced) for g in group)
        assert fixed % len(group) == 0
        moments.append(fixed // len(group))
    result = {}
    for n in reversed(range(len(moments))):
        result[n] = moments[n] - sum(comb(k,n)*v for k,v in result.items())
        assert result[n] >= 0
    return result


@cache
def exterior(a, b, reflection):
    """Order the new panel corners from the right existing face to the left."""
    count = 0
    for n in range(1, 4):
        for new in product(WORDS, repeat=n):
            if reflection and new != tuple(reversed_corner(w) for w in reversed(new)):
                continue
            angles = [UNITS[w[0]] for w in new] + [UNITS[a], UNITS[b]]
            total = sum(angles)
            if 2*max(angles) < total < 60:
                count += 1
    return count


def around_pentagon(ring, domains):
    """Count old or extended circuits using *every* first-layer slot.

    A Z's long-base position uniquely determines its oriented word. All
    ordinary slots have to point along the old slot cycle. A circuit using
    the new exterior fan changes just one old slot's outgoing side from
    its spoke to the rim edge immediately beside that spoke.
    """
    ordered = [(i,j) for i,fan in enumerate(ring)
               for j in (*range(len(fan)-2), -1)]
    circuits = 0
    for direction in (1,-1):
        for exit_slot in [None,*ordered]:
            for slot in ordered:
                panel = slot[1] < 0
                if slot == exit_slot:
                    edge = 2 if panel or direction == 1 else 1
                elif panel:
                    edge = 1 if direction == 1 else 3
                else:
                    edge = 3 if direction == 1 else 0
                if not any(trapezoid(w) and w[edge] == w[(edge+1) % 4] == 3
                           for w in domains[slot]):
                    break
            else:
                circuits += 1
    return circuits


def count(ring):
    domains = slots(ring)
    assert around_pentagon(ring,domains) == 0
    group = belt_symmetries(SEED, ring)
    totals = Counter()
    vulnerable = []
    for g in group:
        rotation, sign = g
        if sign == 1 and rotation != 0:
            continue  # A nonidentity rotation cannot fix a marked spoke.
        for i, fan in enumerate(ring):
            if (rotation+sign*i) % 5 != i:
                continue
            row_slots = [((i-1) % 5, -1), *((i, j) for j in range(len(fan)-2)), (i,-1)]
            for j, (left,right) in enumerate(zip(row_slots,row_slots[1:])):
                if sign == -1 and j != len(fan)-2-j:
                    continue
                for u, v in product(domains[left], domains[right]):
                    # A triangle attached along a seed edge makes two ends
                    # coincide. The all-Z cycle at such a vertex is impossible.
                    if (left[1] == -1 and len(u) == 3) or (right[1] == -1 and len(v) == 3):
                        continue
                    # incoming edge panel ends at seed angle u[1]; a corner
                    # panel ends at its final spoke, traversed towards u[0].
                    if left[1] == -1:
                        a, left_base = u[2], u[1]
                    else:
                        a, left_base = u[-1], u[0]
                    if right[1] == -1:
                        b, right_base = v[-1], v[0]
                    else:
                        b, right_base = v[1], v[0]
                    mult = panel_fixed(domains,ring,g,{left:u,right:v})
                    menus = exterior(a,b,sign == -1)
                    totals['before'] += mult * menus
                    # With an acute Z in each slot, one must point across
                    # the shared spoke and the other outwards along the rim.
                    if a == b == 3 and trapezoid(u) and trapezoid(v) and (left_base == 3) != (right_base == 3):
                        assert sign == 1 or not mult
                        if sign == 1:
                            vulnerable.append(dict(corner=i, spoke=j, left_slot=left, right_slot=right,
                                                   left_word=u, right_word=v))
                        # For k=1,2,3 extra faces an all-acute-Z circulation
                        # has exactly one oriented choice in each of its slots.
                        totals['dead'] += mult * 3
                        totals['one_face_dead'] += mult
    assert all(v % len(group) == 0 for v in totals.values())
    row = {k:totals[k] // len(group) for k in ('before','dead','one_face_dead')}
    row['first_layers_by_vulnerable_spokes'] = layers_by_vulnerable_spokes(ring,domains,group,vulnerable)
    row['indexed_vulnerable_pairs'] = vulnerable
    return row


def main():
    src = load(OUT / 'parquet-pass-5.json')['belts']
    rows = {k:count(tuple(map(tuple,d['fans']))) for k,d in src.items() if 'open' in d['closure_status']}
    sums = {k:sum(r[k] for r in rows.values()) for k in ('before','dead','one_face_dead')}
    layer_counts = Counter()
    baseline = load(OUT / 'parquet-c5-layer-load.json.gz')
    for k, row in rows.items():
        hist = row['first_layers_by_vulnerable_spokes']
        assert sum(hist.values()) == baseline[k]['unmarked_layer_orbits']
        layer_counts.update(hist)
    result = dict(rows=rows, totals=sums, first_layers_by_vulnerable_spokes=layer_counts,
                  belts_with_a_rejection=sum(bool(r['dead']) for r in rows.values()))
    print(sums, result['belts_with_a_rejection'], flush=True)
    save(OUT / 'parquet-c5-z-spoke-continuations.json.gz', result)

if __name__ == '__main__':
    main()
