"""Replay the existing pentagon rim tests with the spoke comparison filter.

Unaffected belts have no rejected words. On the other belts, test all saved
open boxes at the best available resolution for that branch. On H belts with
one five-link the discrete branch has already had an exact positive-length
test, so only its continuous, unanchored branch needs replay.
"""
from concurrent.futures import ProcessPoolExecutor
from flint import ctx
from parquet_c5_anchored_arc_rims import survey
from parquet_c5_five_no_anchor import tagged
from parquet_c5_five_rims import ADJACENT, LABELS, OUT, V, WORDS, Belt, cyclic_choices, load, save
from parquet_c5_spoke_size_cycles import compare


def accept(panels, corners):
    signs = {compare('wedge', w) for w in corners}
    signs.update(compare('panel', w) for w in panels)
    return '?' in signs or ('+' in signs) == ('-' in signs)


def station_words(edges, corners):
    return accept((e for e in edges if e), corners)


def arc_words(groups, corners):
    return accept((e for group in groups for e in group), corners)


def check(task):
    key, row, saved, single = task
    ring = tuple(map(tuple, row['fans']))
    if key[0] == 'U':
        old = set(map(tuple, saved['open']))
        new = survey((int(key[1:]), ring, saved['depth']), accept_words=arc_words)
        retained = set(map(tuple, new['open']))
        assert retained <= old
        return key, dict(before=len(old), after=len(retained), removed=sorted(old-retained),
                         survey='anchored', depth=saved['depth'])
    with ctx.workprec(128):
        j = ring.index(V)
        belt = Belt(ring[j:] + ring[:j])
        rows = tagged(belt.stations) if single else belt.stations
        removed = []
        for cell in saved['open_cells']:
            box = (tuple(cell),) if single else tuple(map(tuple, cell))
            hinges = belt.hinges(box)
            assert hinges is not None
            args = (rows, ((0,1),), hinges, WORDS, LABELS, ADJACENT)
            if not cyclic_choices(*args, accept_words=station_words):
                assert cyclic_choices(*args)
                removed.append(box)
    n = len(saved['open_cells'])
    return key, dict(before=n, after=n-len(removed), removed=removed,
                     survey='unanchored' if single else 'coupled')


def main():
    belts = load(OUT / 'parquet-pass-5.json')['belts']
    spoke = load(OUT / 'parquet-c5-spoke-size-cycles.json.gz')['belts']
    u = {r['id']: r for r in load(OUT / 'parquet-c5-arc-rims-6.json.gz')}
    h = {r['number']: r for r in load(OUT / 'parquet-c5-five-rims-coupled-8.json.gz')}
    single = {r['number']: r for r in load(OUT / 'parquet-c5-five-rim-no-anchors.json.gz')}
    jobs = []
    for key, result in spoke.items():
        if not result['rejected']:
            continue
        i = int(key[1:])
        if key[0] == 'U':
            finer = OUT.parent / 'tmp' / 'parquet-c5-arc-rims-12' / f'{i}.json.gz'
            saved = load(finer) if finer.exists() else u[i]
        else:
            assert key[0] == 'H'
            saved = single.get(i, h[i])
        jobs.append((key, belts[key], saved, key[0] == 'H' and i in single))
    with ProcessPoolExecutor(max_workers=4) as pool:
        rows = dict(pool.map(check, jobs))
    save(OUT / 'parquet-c5-spoke-rim-boxes.json.gz', rows)
    print(len(rows), sum(v['before'] for v in rows.values()), sum(v['after'] for v in rows.values()))
    print({k: len(v['removed']) for k, v in rows.items() if v['removed']})


if __name__ == '__main__':
    main()
