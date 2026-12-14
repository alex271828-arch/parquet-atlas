"""Long-base cycles using only the compulsory spokes of an open pentagon belt.

After omitting the marked pentagon, successive slots (edge panels and corner
wedges) form one cycle. Unidentified outer edges are free. A forbidden directed
cycle must use every slot and point around the ring in a common orientation.
A reciprocal pair is allowed: its two arrows use the same long edge. Calculate
the two forbidden oriented products directly instead of expanding the layers.
"""
from collections import Counter
from math import prod

from parquet_c5_anchored import BUDGET, OUT, load, save
from parquet_c5_layer_load import count


def slot_words(ring):
    for i, fan in enumerate(ring):
        for label in fan[1:-1]:
            yield 'wedge', BUDGET.corner_words(label)
        yield 'panel', BUDGET.edge_words(fan[-1], ring[(i + 1) % len(ring)][0])


def arrow(slot, word):
    """+1 points to the next slot, -1 to the previous; 0 for all other words."""
    if len(word) != 4 or sorted(word) != [3, 3, 6, 6]:
        return 0
    starts = [j for j in range(4) if word[j] == word[(j + 1) % 4] == 3]
    if not starts:
        return 0  # The parallelogram has the same angle multiset.
    # Panel: w[0],w[1] mark its basal edge, w[-1],w[2] are its spoke tips.
    # Wedge: w[0] marks the basal vertex, w[1],w[-1] its incoming/outgoing tips.
    incoming, outgoing = (3, 1) if slot == 'panel' else (0, 3)
    return {incoming: -1, outgoing: 1}.get(starts[0], 0)


def cycles(ring):
    menus = [Counter(arrow(kind, w) for w in words) for kind, words in slot_words(ring)]
    return tuple(prod(menu[d] for menu in menus) for d in (-1, 1))


def main():
    angular = load(OUT / 'parquet-pass-5.json')['belts']
    baseline = load(OUT / 'parquet-c5-layer-load.json.gz')
    records = {}
    totals = {}
    for key, belt in angular.items():
        if 'open' not in belt['closure_status']:
            continue
        ring = tuple(map(tuple, belt['fans']))
        before = count(ring)
        assert before == baseline[key]
        bad = cycles(ring)
        assert bad == (0, 0)
        totals.setdefault(key[0], Counter()).update(
            belts=1, indexed=before['indexed'], orbits=before['unmarked_layer_orbits'])
        records[key] = dict(indexed_words=before['indexed'],
                            orbit_words=before['unmarked_layer_orbits'],
                            forbidden_indexed_by_direction=bad,
                            surviving_orbits=before['unmarked_layer_orbits'])
    # Known local controls, independent of deciding which pentagon belts fold.
    # In the first, the single cyclic assignment (all Z) is impossible.
    assert cycles(((3, 6),) * 5) == (0, 1)
    assert cycles(((6, 3),) * 5) == (1, 0)
    assert cycles(((3, 3),) * 5) == (0, 0)
    assert len(records) == 245
    save(OUT / 'parquet-c5-open-tree-layers.json.gz', dict(
        scope='Compulsory first-layer spokes around a marked pentagon, before extra rim gluings',
        census_before_links_folds_and_lengths=True, totals=totals, belts=records))
    print(totals)


if __name__ == '__main__':
    main()
