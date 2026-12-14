"""Exact seat test and attachment closure of the cut triangular cupola, layer 79.1."""
from collections import Counter, deque
from functools import cache
from flint import ctx
from parquet_c6_anchored import hinges, decode_fold
from parquet_c6_archive import BASE, N, canonical, physical_fans
from parquet_c20_collar import code
from parquet_gj_angle_checks import angle, fold_cosine, c, s
from parquet_hp_window import quad_domain
from parquet_mixed_chains import REAL
from parquet_z_3344_paired_anchors import load, save
from parquet_z_trivalent_totals import OUT

Q = (3, 3, 3)
QUAD = (Q,) * N
RECT = (4,) * 4
TRAP = (3, 3, 6, 6)
WALLS = fold_cosine(N, 3, 4), fold_cosine(N, 4, 3)
ANCHOR = load(OUT / 'parquet-c6-anchored-belts.json')['belts']
BELT = {canonical(tuple(map(tuple, r))): i for i, r in enumerate(ANCHOR, 1)}


@cache
def phases(r):
    if r == QUAD:
        lo, hi = quad_domain(N, Q)
        assert lo == -hi == -REAL(1)/3 and all(REAL.ge(lo + w, 0) for w in WALLS)
        return (0, 1)
    if all(len(f) == 3 for f in r):
        assert any(180 * sum(map(angle, f)) >= 210 for f in r)
        return ()
    folds = hinges(r)
    assert folds is not None
    return tuple(p for p in (0, 1) if all(REAL.gt(decode_fold(x) + WALLS[(j-p) % 2], 0)
                                        for j, x in enumerate(folds)))


def checks():
    f, r = WALLS
    assert f == REAL(1)/3 and r == 1/REAL(3).sqrt()
    assert f/(1-f*f).sqrt() == -c(N)*r/(1-r*r).sqrt()
    assert r*s(N) == REAL(1)/2
    yes = {i: phases(w) for w, i in BELT.items() if phases(w)}
    assert {i for i, p in yes.items() if len(p) == 2} == {1, 3, 41, 64, 77}
    assert {i for i, p in yes.items() if len(p) == 1} == {42, 45, 74, 78}
    assert phases(QUAD) == (0, 1)
    assert tuple(map(tuple, ANCHOR[78])) == ((4, 6), (6, 4)) * 3
    return yes


def cap(rim, phase, fresh):
    crown = tuple(range(fresh, fresh+N))
    disk = [(crown, BASE)]
    for i, v in enumerate(rim):
        j = (i+1) % N
        disk.append(((v, rim[j], crown[j], crown[i]), TRAP if i % 2 == phase else RECT))
    return disk


def attachments(fs):
    fresh = 1 + max(max(f) for f, _ in fs)
    for seat, r in physical_fans(fs, BASE):
        for p in phases(r):
            label = '333^6' if r == QUAD else str(BELT[canonical(r)])
            child = fs[:seat] + fs[seat+1:] + cap(fs[seat][0], p, fresh)
            yield seat, p, label, child


def is_free_mark(fs, idx):
    r = next(r for i, r in physical_fans(fs, BASE) if i == idx)
    if BELT.get(canonical(r)) != 79:
        return False
    face = set(fs[idx][0])
    sides = []
    for j, (vs, w) in enumerate(fs):
        if j == idx or not face.intersection(vs):
            continue
        pair = [a for v, a in zip(vs, w) if v in face]
        if tuple(w) == RECT and pair == [4, 4]:
            sides.append('R')
        elif sorted(w) == [3, 3, 6, 6] and pair == [6, 6]:
            sides.append('Z')
        else:
            return False
    return Counter(sides) == {'R': 3, 'Z': 3}


def run(source_names):
    angular = checks()
    parents = {}
    for src in source_names:
        data = load(OUT / f'parquet-c6-{src}.json.gz')
        for k, m in data.get('models', data).items():
            if m.get('status', 'realized') == 'realized':
                parents.setdefault(k, m['faces'])
    initial = set(parents)
    rim = tuple(range(N))
    fs = [(rim, BASE)] + cap(rim, 0, N)
    isolated = code(fs)
    assert is_free_mark(fs, 1)
    parents.setdefault(isolated, fs)
    queue = deque(parents)
    models = {isolated: dict(faces=fs, attachments=[dict(parent='basal face')])}
    incidence = Counter()
    nparents = 0
    while queue:
        k = queue.popleft()
        fs = parents[k]
        count = 0
        for seat, phase, label, child in attachments(fs):
            count += 1
            incidence[label] += 1
            assert is_free_mark(child, len(fs)-1)
            key = code(child)
            if key not in parents:
                parents[key] = child
                queue.append(key)
            rec = models.setdefault(key, dict(faces=child, attachments=[]))
            rec['attachments'].append(dict(parent=k, seat=seat, phase=phase, source_belt=label))
        nparents += bool(count)
    # Every supplied closed map with a free crown is reproduced by its cut
    # parent if the corresponding parent source is present.
    marked = {k for k in initial if any(is_free_mark(parents[k], i) for i, r in
              physical_fans(parents[k], BASE) if BELT.get(canonical(r)) == 79)}
    missing = sorted(marked - models.keys())
    return dict(anchored_phases=angular, all_333_phases=[0, 1], sources=source_names,
                initial_types=len(initial), tested_types=len(parents), eligible_types=nparents,
                physical_attachments=sum(incidence.values()), incidence_by_belt=dict(incidence),
                isolated=isolated, distinct=len(models), new_to_sources=len(models.keys()-initial),
                source_free_crowns=len(marked), source_without_parent=missing, models=models)


if __name__ == '__main__':
    import sys
    with ctx.workprec(224):
        result = run(sys.argv[1:] or ['archive', 'anchored-closures'])
    save(OUT / 'parquet-c6-cut-cupola.json.gz', result)
    print({k:v for k,v in result.items() if k != 'models'}, flush=True)
