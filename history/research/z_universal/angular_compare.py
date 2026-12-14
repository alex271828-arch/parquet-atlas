"""Optional comparison after the five-word enumeration. Never used in growth.

Compare complete, reflection-invariant dart codes at all three levels.
The two older lists supply types only. Recompute their cores and bases.
"""
import argparse
from collections import Counter
import json
from multiprocessing import get_context
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / 'research/b_universal'))
from census import load_maps, summary
from from_z import base
from wheels import contract
from parquet_rim10_search_topology import map_code

REFERENCE = ROOT / 'output/z-universal/strict/terminal-growth/sources'


from angular_summary import standards


def read_type(line):
    faces = json.loads(line)['faces']
    words = [w for _, w in faces]
    if any(len(w) == 4 and w[0] != w[2] for w in words):
        owner = 'Z'
    elif any(len(w) == 5 for w in words):
        owner = '5'
    elif any(6 in w for w in words):
        owner = 'A'
    else:
        owner = '4' if any(4 in w for w in words) else '3'
    return map_code(faces, None), owner


def core(code):
    return contract(code)[0]


def compare(folder, reference, pool):
    owners = {}
    for name, count, has_z in [('generation/types.jsonl', 6202, True),
                               ('boundary/no-z.jsonl', 123, False)]:
        with (reference / name).open() as f:
            rows = pool.map(read_type, f, chunksize=16)
        assert len(rows) == count
        for code, owner in rows:
            assert code not in owners and (owner == 'Z') == has_z
            owners[code] = owner

    standard = dict(standards())
    excluded = set(standard.values())
    assert len(excluded) == 6 and all(owners[c] != 'Z' for c in excluded)
    finite = Counter(p for c, p in owners.items() if c not in excluded)
    assert finite == {'Z': 6202, '5': 70, 'A': 13, '4': 27, '3': 7}
    indices = {c: i for i, c in enumerate(sorted(owners))}
    report = dict(outside_standard=sum(finite.values()), by_pass=finite,
                  standard_indices_zero_based_sorted={k: indices[c] for k, c in standard.items()})
    z = {c for c, p in owners.items() if p == 'Z'}
    other = owners.keys() - z
    # A standard may share its core or base with a nonstandard type.
    finite_ancestors = owners.keys() - excluded
    for name, operation in [('types', None), ('cores', core), ('bases', base)]:
        if operation:
            codes = sorted(z | other)
            parent = dict(zip(codes, pool.map(operation, codes, chunksize=12), strict=True))
            z, other, finite_ancestors = (
                {parent[c] for c in subset} for subset in (z, other, finite_ancestors))
            standard = {k: parent[c] for k, c in standard.items()}
        expected = z | other
        found = load_maps(folder / f'{name}.json.gz')
        if found != expected:
            raise ValueError(f'{name} differ. Missing {len(expected-found)}, extra {len(found-expected)}')
        report[name] = dict(equal_full_codes=True, total=len(found), from_Z=len(z),
                            from_no_Z=len(other), shared=len(z & other), from_standards=len(set(standard.values())),
                            shared_with_finite=sorted(k for k, c in standard.items() if c in finite_ancestors),
                            outside_standard=len(finite_ancestors))
    # Secondary, independent check on failed numerical proposals.
    # An equiangular map with a strict spherical fan has a unit realization.
    # Test membership in the ordinary regular-faced classification only here.
    failed=folder/'recognition/unresolved.json.gz'
    if failed.exists():
        from seed_small import ordinary
        pure=load_maps(failed)
        assert all(all(a in (3,4,5) for a,_,_ in b) for b in pure)
        regular={map_code(faces,None) for _,faces in ordinary()}
        assert not pure & regular
        report['regular_face_check']=dict(nonmatches=len(pure),regular_types=len(regular))
    return report


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('folder', type=Path)
    parser.add_argument('--reference', type=Path, default=REFERENCE)
    parser.add_argument('--workers', type=int, default=4)
    args = parser.parse_args()
    with get_context('fork').Pool(args.workers) as pool:
        summary(args.folder / 'five-comparison.json', compare(args.folder, args.reference, pool))
