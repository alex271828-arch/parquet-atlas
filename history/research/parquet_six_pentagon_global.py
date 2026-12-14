"""Classify six-pentagon PPs that have a pentagon without a degree-five corner.

The complete pass at a marked pentagon leaves one low-valence layer, Q932.2.
Its pentagon shares the short edge of a trapezoid. At the two ends there
are four triangular panels in total. Compare that precise trapezoid with the
current necessary Z frontier using the complete visible face words in both
orientations and all known folds. Every surviving marking fits an already
exhausted double-marked cap. The argument uses the project's prior certified
P and Z classifications, including the finite Q932/4455 cap calculation.
It does not assume completeness of the six-pentagon catalogue.
"""
from collections import Counter
import json

import numpy as np
from flint import ctx

from parquet_c5_quad_reroot import IntervalSurface, seed as q932_layer
from parquet_host_frontier import FINISH, read
from parquet_host_saved_exceptions import pending_sources
from parquet_rim10_search_topology import fold
from parquet_site_hull_catalogue import load_catalogue
from parquet_small_z_disk_partners import trace
from parquet_small_z_exterior_partners import Compatibility, index_edges, orientations, rays
from parquet_small_z_frontier_union import bits
from parquet_small_z_opening_ledger import seed as cap_role
from parquet_small_z_pent_cap_partners import inputs as short_cap_inputs
from parquet_small_z_pent_cap_q932_marking import inward
from parquet_small_z_shared_stars import FACE, OUT
from parquet_small_z_short_chain import patch
from parquet_six_pentagon_vertex_bounds import UNITS


def trapezoid_count_bounds(allowed, pentagons):
    """Corner-count certificates using only the 147 necessary whole Z layers.

    Write o,a for the numbers of obtuse and acute trapezoid angles at a
    vertex, m for its number of pentagons, and s for its residual defect.
    Summing 2o+a gives 6 per trapezoid. Summing m gives 30, and s gives 12.
    """
    for row in pentagons.values():
        if 'open' not in row['closure_status'] or row['id'] in ('H381', 'Q932'):
            continue
        for fan in row['fans']:
            m = 1 + fan.count(5)
            s = 12 - UNITS[5] - sum(UNITS[a] for a in fan)
            # Suffices at P-bearing vertices without a Z.
            assert 0 <= s <= 2*m
    equal_words = []
    for ring, word in sorted(allowed):
        faces = patch(ring, word)
        root, readings = next(trace(faces))
        assert root == 0
        all_equal = True
        obtuse_on_pentagon = True
        for angle, (head, tail, closed) in zip(FACE, readings[0]):
            assert closed and not tail
            corners = [q[0] for q in head] + [angle]
            trapezoid_angles = [angle] + [q[0] for q in head
                if len(q) == 4 and set(q) == {3, 6} and q[0] != q[2]]
            m = corners.count(5)
            s = 12 - sum(UNITS[a] for a in corners)
            o = trapezoid_angles.count(6)
            a = trapezoid_angles.count(3)
            assert o <= 1 and 2*o+a <= 2*m+3*s
            if m:
                assert 2*o+a+s <= 2*m
            all_equal &= 2*o+a == 2*m+3*s
            if angle == 6:
                obtuse_on_pentagon &= bool(m)
        if all_equal:
            equal_words.append(word)
            assert obtuse_on_pentagon
    assert len(equal_words) == 12
    # Equality in 6z <= 96 forces all four corners of every trapezoid to
    # saturate. Then the 32 obtuse corners would need 32 pentagon vertices.
    return dict(maximum_for_new_types=15, equality_words=len(equal_words),
                maximum_if_pentagons_cover_every_vertex=8)


def short_edge_candidates(frontier):
    """Outward fold boxes containing all completions of the short-edge mark."""
    menu = Compatibility(frontier, read('parquet-small-z-census.json.gz')['belts'])
    s = IntervalSurface(q932_layer())
    faces = [(face.ring, face.word) for face in s.facets]
    basal_edges = {frozenset((a,b)) for a,b in
                   zip(faces[0][0],faces[0][0][1:]+faces[0][0][:1])}
    known = {frozenset((a,b)): fold(s.facets[i].normal,s.facets[s.halfedges[b,a][0]].normal)
             for (a,b),(i,_) in s.halfedges.items() if (b,a) in s.halfedges}
    short_marks = []
    for i, readings in trace(faces):
        vs, word = faces[i]
        short = frozenset(v for v, angle in zip(vs, word) if angle == 6)
        if short in basal_edges:
            short_marks.append((i, readings))
    (i, readings), = short_marks
    angular, geometric = set(), set()
    for sector, oriented in zip(readings,orientations(*faces[i])):
        creases = rays(faces,i,oriented)
        for key, candidates in menu.candidates(sector):
            pairs = index_edges(menu.menu.rings[key],creases,known)
            boxes = menu.box_coords(key)
            viable = np.ones(len(boxes), dtype=bool)
            for hinge, j in pairs:
                low, high = inward(hinge)
                viable &= (boxes[:,j,0] <= high) & (boxes[:,j,1] >= low)
            columns = sum(1 << col for col, ok in zip(menu.columns[key],viable) if ok)
            for entry in bits(candidates):
                w = menu.menu.words[key][entry]
                angular.add((key, w))
                if frontier[key][w] & columns:
                    geometric.add((key, w))
    return angular, geometric


def audit():
    entries = load_catalogue(6)
    p_table = json.loads((OUT/'parquet-pass-5.json').read_text())['belts']
    low = [row for row in p_table.values() if max(map(len,row['fans'])) < 4]
    open_low = {row['id'] for row in low if 'open' in row['closure_status']}
    assert open_low == {'Q932'}
    assert read('parquet-c5-quad-totals.json.gz')['missing'] == [[932, 2]]
    closed_low = set().union(*(row['types'] for row in low if row['id'] not in open_low))
    groups = Counter()
    for uid, faces in entries.items():
        degree = Counter(v for ring,_ in faces for v in ring)
        profile = tuple(sorted(sum(degree[v]==5 for v in ring) for ring,_ in faces if len(ring)==5))
        groups[profile] += 1
        if profile[0] == 0:
            assert uid in closed_low
    assert len(entries) == sum(count for profile,count in groups.items() if profile[0] == 0)
    # The no-Z pass is separate from the 147-word outer list. The saved
    # exceptions must also be checked before using that list for an unknown.
    from parquet_host_no_z import maximal_maps
    from zipfile import ZipFile
    from parquet_icosa_archive import ARCHIVE, source_maps
    from parquet_host_frontier import dependencies
    allowed, registered, pending = dependencies()
    with ZipFile(ARCHIVE) as archive:
        all_archived = {uid for _, uid, _ in source_maps(archive)}
    assert (registered | closed_low) <= all_archived
    no_z = {uid for uid,faces in maximal_maps().values() if sum(len(r)==5 for r,_ in faces)==6}
    assert no_z <= entries.keys() and len(no_z)==7
    exceptions = list(pending_sources())
    assert pending == {uid for uid,_,_,_ in exceptions}
    assert all(sum(len(r)==5 for r,_ in faces)!=6 for _,_,_,faces in exceptions)
    frontier = read(FINISH)['frontier']
    assert len(allowed)==sum(map(len,frontier.values()))==147
    with ctx.workprec(200):
        angular, geometric = short_edge_candidates(frontier)
    assert (len(angular),len(geometric))==(56,41)
    old = short_cap_inputs()[0]
    for key, word in geometric:
        assert cap_role(key,word)=='pentagon'
        assert word in old[key] and not frontier[key][word] & ~old[key][word]
    # The older Q932.2 cap calculation is exhaustive for this specific
    # partner and applies independent of the total pentagon count.
    finite = read('parquet-small-z-pent-cap-q932-finite.json.gz')['catalogue']
    survivors = {(k,w) for k,row in finite.items() for w in row}
    assert survivors <= geometric and len(survivors)==3
    roots = read('parquet-small-z-pent-cap-q932-root-tests.json.gz')
    assert set(roots) == set(finite)
    assert all(len(finite[k][w])==1 and w==roots[k]['w'] for k,w in survivors)
    open_roots = {(k,w) for k,w in survivors if roots[k]['complete_rim_possible']}
    assert open_roots=={('4455.54','5050000000')}
    walks = read('parquet-small-z-pent-cap-interval-932-4455.54.json.gz')['records']
    assert len(walks)==2
    for rec in walks:
        run=rec['interval_walk']
        assert (rec['belt'],rec['word']) in open_roots and not run['open']
        assert run['stats']=={'nodes':53,'angular':28,'pending':0} and len(run['dead'])==28
    return dict(p=6,archived_types=len(entries),
                pentavalent_corner_profiles={','.join(map(str,k)):n for k,n in sorted(groups.items())},
                open_low_pentagon_mark='Q932.2', matching_short_edge_words=len(angular),
                after_known_folds=len(geometric),all_survivors_in_exhausted_cap=True,
                root_words_after_cap_fold_matching=sorted(survivors),
                words_after_full_rim_test=sorted(open_roots),
                boundary_search_nodes=[r['interval_walk']['stats']['nodes'] for r in walks],
                trapezoid_bounds=trapezoid_count_bounds(allowed,p_table),
                additional_types_with_a_pentagon_lacking_a_degree_five_corner=0)


if __name__=='__main__':
    print(json.dumps(audit(),indent=2))
