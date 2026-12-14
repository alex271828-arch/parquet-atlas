"""Classify the 5,517 remaining pass-B cores by rectangular edge insertions.

Run python3.10 research/parquet_remaining_cores.py from the CRP working tree.
The rectangular families are generated without the target list. The final join
compares complete canonical maps with the archived census. The census supplies
the realization certificates and counts, including those from later passes.
"""
from collections import Counter, defaultdict
import csv
import json

from flint import ctx
import numpy as np
from scipy.optimize import linprog

from parquet_pass_b_genetics import BOOK, OUT, named, read_gz, replay
from parquet_pass_b_pentagon_clipping import possible_b
from parquet_pass_b_vertex_parents import clip
from parquet_rim10_realization import echelon, kernel_proposal, REAL
from parquet_sixty_q27_contract_maps import canonical
from parquet_sixty_q27_core_geometry import CoreTopology
from parquet_sixty_q27_core_lengths import _system, _obstruction
from parquet_sixty_trivalent_sweep import fingerprint


def parents():
    families, _ = named()
    # The pass-B generator omits the five independent cut sets. Add them
    # because inserting rectangles can create B on an initially B-free map.
    ico = families['icosahedron']
    from igraph import Graph
    from parquet_rim10_search_topology import map_code
    triangles = Graph.Famous('Icosahedron').cliques(min=3, max=3)
    bare = map_code([(tuple(f),(3,3,3)) for f in triangles], None)
    t = CoreTopology(bare)
    tips = [s[0] for s in t.stars]
    edges = [(t.vid[d], t.vid[e]) for d, e in enumerate(t.twin) if d < e]
    for mask in range(1 << 12):
        cuts = {v for i,v in enumerate(tips) if mask >> i & 1}
        if any(u in cuts and v in cuts for u,v in edges):
            continue
        c = clip(bare, dict(tips=sorted(cuts), contacts=[]))
        ico[fingerprint(c)] = c
    assert len(ico) == 82 and len(families['paired_rotundas']) == 779
    return families


def matching_edges(t):
    tips = {s[0] for s in t.stars if len(s) == 5 and all(t.label[d] == 3 for d in s)}
    return [(d,t.vid[d],t.vid[e]) for d,e in enumerate(t.twin)
            if d < e and {t.vid[d], t.vid[e]} <= tips]


def matchings(edges, used=frozenset()):
    for i, (d,p,q) in enumerate(edges):
        if p not in used and q not in used:
            yield (d,)
            for tail in matchings(edges[i+1:], used | {p,q}):
                yield (d,) + tail


def bevel(code, matching):
    """Replace each chosen edge by a rectangle, splitting both 3^5 tips.

    At an endpoint there are three sectors off the chosen edge. Split the
    middle one (3 -> 66). The two new stars are 4,3,3,6 up to reversal.
    No intermediate core needs to be in the census.
    """
    a, n, o = map(list, zip(*code))
    turn = [n[t] for t in o]
    prev = {j:i for i,j in enumerate(n)}
    for d in matching:
        e = o[d]
        g, h = turn[turn[n[d]]], turn[turn[n[e]]]
        x,y,z,w,u,v = range(len(n), len(n)+6)
        for c,i in [(g,u), (h,v)]:
            assert a[c] == 3
            n[prev[c]] = i
            a[c] = 6
        n.extend((y,z,w,x,g,h))
        a.extend((4,4,4,4,6,6))
        o.extend((u,d,v,e,x,z))
        o[d],o[e] = y,w
    return canonical(a,n,o)


def actions(t, edges):
    """Permutations of eligible edges by all angle-preserving map symmetries."""
    n, o, prev = t.follow, t.twin, t.prev
    rev = [n[o[prev[d]]] for d in range(len(o))]
    ids = {tuple(sorted((p,q))): d for d,p,q in edges}
    assert len(ids) == len(edges)
    for nxt, across in [(n,o),(prev,rev)]:
        for root in range(len(n)):
            g, queue = {0:root}, [0]
            for d in queue:
                j = g[d]
                if t.label[d] != t.label[j]:
                    break
                for x,y in ((n[d],nxt[j]), (o[d],across[j])):
                    if x in g and g[x] != y:
                        break
                    if x not in g:
                        g[x] = y
                        queue.append(x)
                else:
                    continue
                break
            else:
                assert len(set(g.values())) == len(n)
                yield {d: ids[tuple(sorted((t.vid[g[p]],t.vid[g[q]])))] for d,p,q in edges}


def candidates(families):
    seen = {}
    for name, family in families.items():
        for uid, code in sorted(family.items()):
            t = CoreTopology(code)
            edges = matching_edges(t)
            if not edges:
                continue
            perms = list(actions(t, edges))
            # Check that two matching choices give the same full map exactly
            # when related by a symmetry of this same parent.
            for ds in matchings(edges):
                first = min(tuple(sorted(g[d] for d in ds)) for g in perms)
                child = bevel(code,ds)
                recipe = (name,uid,first)
                assert seen.setdefault(child,recipe) == recipe
    assert len(set(seen.values())) == len(seen)
    return seen


def passes_length_test(code):
    """Return a certified decision for A l = 0, old l > 0, split l >= 0."""
    names, _, columns, A = _system(CoreTopology(code))
    required = {i for i,(kind,_) in enumerate(names) if kind == 'edge'}
    trial = linprog(np.ones(len(names)), A_eq=A, b_eq=np.zeros(len(A)),
                    bounds=[(int(i in required),None) for i in range(len(names))],
                    method='highs')
    if trial.success:
        rows = [{} for _ in A]
        for j,col in enumerate(columns):
            for i,value in col.items():
                rows[i][j] = value
        equations = rows + [{j:REAL(1)} for j,x in enumerate(trial.x) if x < 1e-7]
        pivots = echelon(equations)
        for den in (1,4,100,10**6,10**10):
            w = kernel_proposal(trial.x,pivots,den)
            if all(REAL.cmp(v,0) >= int(i in required) for i,v in enumerate(w)):
                assert all(sum((v*w[j] for j,v in row.items()),REAL(0)) == 0 for row in rows)
                return True
    # If the first numerical basis is ill conditioned, change column order.
    # Only exact sign checks in _obstruction can certify rejection.
    rng = np.random.default_rng(662)
    order = list(range(len(names)))
    for _ in range(12):
        strict = {i for i,j in enumerate(order) if j in required}
        if _obstruction([columns[j] for j in order], A[:,order], strict, set()):
            return False
        rng.shuffle(order)
    raise ArithmeticError('No exact certificate for '+fingerprint(code))

def generate():
    """Decide the two matching families before consulting the census."""
    families = parents()
    stats = Counter()
    selected = {}
    for code, recipe in candidates(families).items():
        name, parent, ds = recipe
        if name == 'icosahedron':
            if not possible_b(code):
                stats['no_B'] += 1
                continue
            if not passes_length_test(code):
                stats['no_lengths'] += 1
                continue
        stats[name] += 1
        selected[code] = recipe
    assert stats == dict(no_B=84, no_lengths=1286, icosahedron=986, paired_rotundas=1292), stats
    print('Matching tests', stats, flush=True)
    return families, selected


def write_index(rows):
    """Cross-reference each full core with the illustrated graph catalogue."""
    from igraph import Graph
    from parquet_pass_b_connected_contacts import cards, graph_key, LABELS
    from parquet_remaining_contact_graphs import host_graph, shapes, LETTERS
    steps = read_gz(BOOK)['steps']
    connected = {graph_key(Graph(len(ss),es)): ident+' '+''.join(LABELS[i] for i in ss)
                 for ident,ss,_,es,_,_ in cards()}
    wheel = shapes(host_graph().induced_subgraph(range(6)))
    letters = dict(zip(sorted(wheel,key=lambda k:(k[0],len(k[1]))),LETTERS))
    for r in rows:
        g = Graph(int(r['active_pentagons']),json.loads(r['graph_edges']))
        parts = [graph_key(g.induced_subgraph(s)) for s in g.connected_components()]
        assert len(parts) == int(r['components'])
        r['diagram'] = (connected[parts[0]] if len(parts) == 1 else
                        ''.join(sorted(letters[p] for p in parts)) or 'empty')
        k, moves = r['core'], []
        while k in steps:
            moves.append(steps[k]['move'])
            k = steps[k]['parent']
        assert k == r['register_founder'] and len(moves) == int(r['register_steps'])
        r['register_moves'] = ' '.join(reversed(moves))
    assert len(rows) == 5517 and len({r['diagram'] for r in rows}) == 86
    order = ['diagram','construction','types','pass_B','later','components',
             'active_pentagons','contacts','matching_size','core','parent',
             'parent_edge_darts','register_founder','register_steps','register_moves','graph_edges']
    with (OUT.parent/'parquet-remaining-cores.csv').open('w',newline='') as stream:
        writer = csv.DictWriter(stream,fieldnames=order)
        writer.writeheader()
        writer.writerows(rows)


def audit():
    families, selected = generate()
    codes = {k:tuple(map(tuple,c)) for k,c in read_gz(OUT/'residual-core-codes.json.gz').items()}
    original, traces = replay(read_gz(BOOK))
    assert codes == original
    ids = {code:k for k,code in codes.items()}
    assert len(ids) == len(codes) == 6373
    rest = set(codes)
    for family in families.values():
        for k,c in family.items():
            if k in rest:
                assert codes[k] == c
                rest.remove(k)
    assert len(rest) == 5517
    assert all(c in ids and ids[c] in rest for c in selected)
    recipes = {ids[c]:r for c,r in selected.items()}
    nonmatching = rest - recipes.keys()
    print('Starting maps in the register', len({traces[k][0] for k in rest}),
          'of which', len({traces[k][0] for k in nonmatching}), 'used outside the matching families')
    atlas = json.loads((OUT/'contact-atlas.json').read_text())['classes']
    contacts = {k:r for r in atlas for k in r['cores']}
    B = json.loads((OUT/'ordinary-core-union.json').read_text())['fibers']
    later = Counter(row['core'] for row in read_gz(OUT.parent/'parquet-construction-roots.json.gz')['types'].values())
    assert sum(B[k]['types'] for k in rest) == 2507850 and sum(later[k] for k in rest) == 3040
    rows = []
    counts = defaultdict(Counter)
    for k in sorted(rest):
        r = contacts[k]
        components = r['components']
        b, extra = B[k]['types'], later[k]
        name, uid, matching = recipes.get(k, ('other', '', ()))
        founder, depth = traces[k]
        for key in [(name,len(matching)), (name,'total'), ('components',components)]:
            counts[key].update(cores=1, pass_B=b, later=extra, types=b+extra)
        rows.append(dict(core=k, components=components, active_pentagons=r['pentagons'],
                         contacts=r['sites'], graph_edges=json.dumps(r['canonical_edges'],separators=(',',':')),
                         construction=name, parent=uid, matching_size=len(matching),
                         parent_edge_darts=' '.join(map(str,matching)),
                         register_founder=founder, register_steps=depth,
                         pass_B=b, later=extra, types=b+extra))
    for key,row in sorted(counts.items(),key=str):
        print(key, dict(row))
    assert [counts[name,'total']['types'] for name in ('icosahedron','paired_rotundas','other')] == [1094436,1361433,55021]
    for j,expected in enumerate([(1,1823,1823), (51,2280,1167704), (34,1414,1341363)]):
        graph_count = sum(r['components']==j and not rest.isdisjoint(r['cores']) for r in atlas)
        c = counts['components',j]
        assert (graph_count,c['cores'],c['types']) == expected
    rows.sort(key=lambda r: (r['construction'],r['matching_size'],-r['types'],r['core']))
    write_index(rows)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Enable verification assertions')
    with ctx.workprec(192):
        audit()

