"""Compare complete connected contact-graph families under a single pentagonal tip cut.

An inverse search restores every eligible active pentagon. An independent
forward search cuts fivefold tips and selects subsets of their reachable
endpoints. Both searches use full canonical face maps, including reflections.
"""
from collections import Counter, defaultdict
from itertools import combinations
import json

import igraph

from parquet_pass_b_connected_contacts import LABELS, cards, graph_key, host_graph
from parquet_pass_b_empty_decagons import face_word
from parquet_pass_b_genetics import OUT, darts, read_gz
from parquet_pass_b_ridge_parents import remove_bevel
from parquet_pass_b_vertex_parents import candidates, clip, remove_caps
from parquet_sixty_q27_contract_maps import canonical
from parquet_sixty_q27_core_geometry import CoreTopology
from parquet_sixty_trivalent_sweep import fingerprint


def families():
    host = host_graph()
    names = {graph_key(host.induced_subgraph(subset)): ''.join(LABELS[i] for i in subset)
             for _, subset, *_ in cards()}
    groups = {}
    sites = {}
    codes = read_gz(OUT / 'residual-core-codes.json.gz')
    for row in json.loads((OUT / 'contact-atlas.json').read_bytes())['classes']:
        if row['components'] == 1:
            name = names[graph_key(igraph.Graph(row['pentagons'], row['canonical_edges']))]
            sites[name] = row['sites']
            groups[name] = {darts(codes[k]) for k in row['cores']}
    assert len(groups) == 56 and sum(map(len, groups.values())) == 2383
    return groups, sites, names


def exterior_masks(names):
    """Place a hub at N and its five neighbours at ABCDE, using the atlas labels."""
    host = host_graph()
    masks = ('', 'a', 'ab', 'ac', 'abc', 'abd', 'abcd', 'abcde')
    result = {}
    for suffix in ('', 'S'):
        for mask in masks:
            x = mask + suffix
            if x == 'S':  # S would have no contact.
                continue
            pair = []
            for rim in ('ABCDE', 'NABCDE'):
                graph = host.induced_subgraph([LABELS.index(i) for i in rim + x])
                assert graph.is_connected()
                pair.append(names[graph_key(graph)])
            assert tuple(pair) not in result
            result[tuple(pair)] = x or '-'
    assert len(result) == 15
    return result


def forward_choices(t):
    """A cut can reach the end of a ray between two 120-degree sectors."""
    stars = {s[0]: s for s in t.stars}
    for v, star in stars.items():
        if any(t.label[d] != 3 for d in star) or len(star) != 5:
            continue
        ends = []
        for d in star:
            end = t.vid[t.twin[d]]
            s = stars[end]
            if len(s) == 3 and t.label[t.twin[d]] == t.label[t.follow[d]] == 6:
                other, = [t.label[e] for e in s if t.label[e] != 6]
                ends.append((end, other))
        for size in range(1, len(ends) + 1):
            for chosen in combinations(ends, size):
                hits = sum(k == 5 for _, k in chosen)
                if hits:
                    yield hits, dict(tips=[v], contacts=[sorted((v, end)) for end, _ in chosen])


def compare(groups, sites, masks):
    owner = {c: name for name, cs in groups.items() for c in cs}
    # Equality of fibre sizes and an increase of 1--5 sites are necessary
    # for a bijection. Include the two unequal full-rim controls explicitly.
    wanted = {(a, b) for a in groups for b in groups
              if len(groups[a]) == len(groups[b]) and 1 <= sites[b] - sites[a] <= 5}
    wanted.update(masks)
    reverse, forward = defaultdict(set), defaultdict(set)
    deltas = defaultdict(set)
    for a, b in wanted:
        deltas[a].add(sites[b] - sites[a])
    uppers = {b for _, b in wanted}

    for name, cs in groups.items():
        if name not in deltas and name not in uppers:
            continue
        for code in cs:
            t = CoreTopology(code)
            if name in uppers:
                degree = Counter(p for ends in t.optional.values() for _, p in ends)
                for f in candidates(t, {5}):
                    if degree[f] == 0:
                        continue
                    parent, recipe = remove_caps(t, [f])
                    pair = (owner.get(parent), name)
                    if pair not in wanted:
                        continue
                    assert clip(parent, recipe) == code
                    assert degree[f] == sites[name] - sites[pair[0]]
                    if degree[f] == 5:
                        assert all(face_word(t, t.faces[t.fid[t.twin[d]]]) == (3, 3, 3)
                                   for d in t.faces[f])
                        rim = {t.vid[t.follow[t.follow[t.twin[d]]]] for d in t.faces[f]}
                        assert len(rim) == 5 and rim <= t.optional.keys()
                        assert rim.isdisjoint(t.vid[d] for d in t.faces[f])
                    reverse[pair].add((parent, code))
            if name in deltas:
                for hits, recipe in forward_choices(t):
                    if hits in deltas[name]:
                        child = clip(code, recipe)
                        pair = (name, owner.get(child))
                        if pair in wanted:
                            forward[pair].add((code, child))
    assert forward == reverse
    return reverse


def check_doublets(groups, full):
    pairs = [(a, b) for a, b in full if len(groups[a]) == 2]
    names = {n for ab in pairs for n in ab}
    plain = set()
    ico = json.loads((OUT / 'icosahedral-vertex-families.json').read_bytes())
    icosahedral = set(ico['core_of_subset_orbit'].values())
    for n in names:
        rectangles = {}
        for c in groups[n]:
            t = CoreTopology(c)
            rectangles[c] = [f for f in t.faces if face_word(t, f) == (4,) * 4]
        a, = (c for c, fs in rectangles.items() if not fs)
        b, = (c for c, fs in rectangles.items() if fs)
        face, = rectangles[b]
        valid = []
        for i in (0, 1):
            raw, _ = remove_bevel(b, list(face), i)
            p = canonical(*zip(*raw))
            try:
                CoreTopology(p)
            except ValueError:
                continue
            valid.append(p)
        assert valid == [a]
        assert fingerprint(a) in icosahedral and fingerprint(b) not in icosahedral
        plain.add(a)
    assert len(names) == 8 and len(pairs) == 9
    assert all((p in plain) == (c in plain) for pair in pairs for p, c in full[pair])


def connected_blocks(groups, pairs):
    order = {name: i for i, name in enumerate(groups)}
    graph = igraph.Graph(n=len(order), edges=[(order[a], order[b]) for a, b in pairs])
    return sorted(map(len, graph.connected_components()))


def run():
    groups, sites, names = families()
    masks = exterior_masks(names)
    relations = compare(groups, sites, masks)
    full = {}
    for (a, b), pairs in relations.items():
        sources = {p for p, _ in pairs}
        targets = {c for _, c in pairs}
        if sources == groups[a] and targets == groups[b] and len(pairs) == len(sources) == len(targets):
            full[a, b] = pairs
        elif len(groups[a]) == len(groups[b]):
            # Missing vertices on at least one side rule out even a selected matching.
            assert sources < groups[a] or targets < groups[b]
    assert len(full) == 17 and sum(sites[b] - sites[a] == 5 for a, b in full) == 13
    assert connected_blocks(groups, full) == [1] * 35 + [2] * 4 + [5, 8]
    assert len(connected_blocks(groups, [pair for pair in full if pair in masks])) == 43
    check_doublets(groups, full)
    print('Pointed family -> capped family | cores per family | new pentagon contacts | exterior mask')
    for a, b in sorted(full, key=lambda pair: (-len(groups[pair[0]]), len(pair[0]), pair)):
        print(a, '->', b, '|', len(groups[a]), '|', sites[b] - sites[a], '|', masks.get((a, b), 'n/a'))
    print('Incomplete comparisons with at least one match:')
    for (a, b), pairs in sorted(relations.items()):
        if (a, b) not in full:
            print(a, '->', b, '|', len({p for p, _ in pairs}), 'of', len(groups[a]), '|',
                  len({c for _, c in pairs}), 'of', len(groups[b]), '|', len(pairs), 'pairs')
    return groups, sites, full, masks


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Enable verification assertions')
    run()
