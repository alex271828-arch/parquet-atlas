"""Terminal test for a realizable labelled map. No parent catalogue needed.

First contract logical equalities and find the minimal binary zero sets.
For each seed, enlarge the zero set only where a dual certificate forces
this. One feasible support with four area faces proves reducibility.
"""
from collections import Counter
import gzip
import json
from pathlib import Path

import networkx as nx
from flint import fmpz_mat

from reduce_maps import kind, edges, signature
from lengths import _phase_one, _verified, _coefficients


def variables(faces):
    """True length equalities and the remaining face equations."""
    graph = nx.Graph()
    pent, traps = [], []
    for vs, w in faces:
        e = edges(vs)
        graph.add_nodes_from(e)
        k = kind(w)
        if k == "T":
            nx.add_path(graph, e)
        elif k in "RA":
            graph.add_edges_from(zip(e[:2], e[2:]))
        elif k == "P":
            pent.append(e)
        else:
            i, = [j for j in range(4) if w[j] == w[(j+1)%4] == 3]
            graph.add_edge(e[i-1], e[i-3])
            traps.append([e[i], e[i-2], e[i-1]])
    c = {x:i for i,g in enumerate(nx.connected_components(graph)) for x in g}
    return c, [[c[x] for x in row] for row in traps], [[c[x] for x in row] for row in pent]


def compress(c, traps, pent):
    """Merge equal bits, retaining separate length variables."""
    graph = nx.Graph()
    graph.add_nodes_from(c.values())
    for row in pent:
        nx.add_path(graph, row)
    sizes = []
    while True:
        bits = {v:min(g) for g in nx.connected_components(graph) for v in g}
        dag = nx.DiGraph()
        dag.add_nodes_from(bits.values())
        prior = sizes and sizes[-1] == len(dag)
        for triple in traps:
            l,s,a = map(bits.get, triple)
            if s == a:
                graph.add_edge(l,s)
            dag.add_edges_from((l,t) for t in (s,a) if l != t)
        if prior:
            break
        sizes.append(len(dag))
        for g in nx.strongly_connected_components(dag):
            nx.add_path(graph, sorted(g))
    # Every sink can vanish by itself.
    return bits, sorted(x for x in dag if not dag.out_degree(x)), sizes


def signed_nullity(c, traps, pent, boundary=()):
    """Dimension of the exact space of variations holding P-edges fixed."""
    free = sorted(set(c.values()).difference(*pent).difference(c[e] for e in boundary))
    a = fmpz_mat(len(traps),len(free))
    for i,t in enumerate(traps):
        for j,sign in zip(t,(1,-1,-1)):
            if j in free:
                a[i,free.index(j)] += sign
    return len(free)-a.rank()


def patch_nullity(faces):
    """An open patch of complete faces, with the boundary fixed.

    Positive nullity precludes a terminal completion with R and Z, apart
    from the two-triangle exception. Edges use actual known vertex IDs.
    """
    multiplicity = Counter(e for vs,w in faces for e in edges(vs))
    boundary = {e for e,n in multiplicity.items() if n==1}
    if not boundary or max(multiplicity.values())>2:
        raise ValueError("expected a patch with boundary")
    return signed_nullity(*variables(faces),boundary=boundary)


def lifted_columns(bits, traps, pent):
    # One scalar per true length class. Each contributes two rational
    # coordinates in the basis 1,t, t^2=1-t. Aggregate repeated variables.
    rows = [list(zip(z, ((1,0),(-1,0),(-1,0)))) for z in traps]
    rows += [list(zip(p, coeff)) for p in pent for coeff in _coefficients((5,)*5)]
    result = {v:[[0]*(2*len(rows)) for _ in range(2)] for v in bits}
    for i,row in enumerate(rows):
        for v,(a,b) in row:
            for j,pair in enumerate(((a,b),(b,a-b))):
                for k,t in enumerate(pair):
                    result[v][j][2*i+k] += t
    return result


def forced(bits, traps, cols, seed):
    """Smallest metrically forced zero set, starting from one sink."""
    off = {seed}
    while True:
        before = len(off)
        for z in traps:
            l,s,a = map(bits.get,z)
            if l in off or (s in off and a in off):
                off.update((l,s,a))
        if len(off) != before:
            continue
        ids = [(v,col) for v,rows in cols.items() if bits[v] not in off
               for col in rows if any(col)]
        if not ids:
            return off
        matrix = [col for v,col in ids]
        yes, w = _phase_one(matrix)
        if not _verified(matrix, yes, w):
            raise ArithmeticError("uncertified separation")
        if yes:
            return off
        for v,col in ids:
            if sum(a*b for a,b in zip(w,col)) > 0:
                off.add(bits[v])
        if len(off) == before:
            raise ArithmeticError("empty forced set")


def inspect(faces,keep_p=False):
    """If keep_p, allow arbitrary positive pentagon lengths but no pentagon loss.

    The least feasible zero set containing a given sink is forced inside
    every zero set containing that sink. Thus discard the sink altogether
    if this forced set reaches a protected side.
    """
    c, traps, pent = variables(faces)
    bits, sinks, sizes = compress(c, traps, pent)
    result = dict(classes=sizes, sinks=len(sinks), nullity=signed_nullity(c,traps,pent),
                  reason="binary" if sizes[-1]==1 else "metric", terminal=True)
    if sizes[-1] == 1:
        return result
    cols = lifted_columns(bits,traps,pent)
    protected={bits[e] for row in pent for e in row} if keep_p else set()
    for seed in sinks:
        off = forced(bits,traps,cols,seed)
        if protected.intersection(off):
            continue
        zero = sorted(e for e,v in c.items() if bits[v] in off)
        area = sum(sum(e not in zero for e in edges(v)) >= 3 for v,w in faces)
        if area >= 4:
            result.update(terminal=False, reason="parent", zero=zero)
            break
        if len(off) < sizes[-1]:
            result.update(reason="flat")
    return result


def compare(out):
    """Compare to the prior support enumeration only after testing each map."""
    from compare import ARCHIVE, audit
    from reduce_maps import quotient, direct_length_test
    roots = [json.loads(line) for line in (out/"roots.jsonl").read_text().splitlines()]
    reference = {r['catalogue_id']:r['root'] for r in roots if r['catalogue_id']}
    with gzip.open(ARCHIVE,'rt') as stream:
        db = json.load(stream)['types']
    results = []
    reasons, by_d, sizes, rejected = Counter(), Counter(), Counter(), Counter()
    for name,record in sorted(db.items()):
        fs = record['faces']
        p,u,r = audit(fs)
        if not r or p+u > 9:
            continue
        row = inspect(fs)
        if row['terminal'] != (name in reference):
            raise ValueError(name)
        if row['terminal']:
            row['root'] = reference[name]
        else:
            parent = quotient(fs,row['zero'])
            if not parent or not direct_length_test(parent,{e for v,w in parent for e in edges(v)}):
                raise ValueError((name,'failed quotient check'))
        results.append(dict(id=name, d=12-p-u, p=p, **row))
        reasons[row['reason']] += 1
        if row['reason']=='binary':
            sizes[len(row['classes'])-1] += 1
        if row['terminal']:
            by_d[12-p-u] += 1
        # For p=0 allow the two-triangle exception.
        if row["nullity"] > (0 if p else 1) and signature(fs) != "RRTTZZ":
            if row['terminal']:
                raise ValueError((name,"rank theorem"))
            rejected["with_P" if p else "no_P"] += 1
    summary = dict(scope="Structural comparison on the recorded R,Z maps d >= 3",
                   maps=len(results), reasons=reasons, terminals_by_d=dict(sorted(by_d.items())),
                   binary_merger_rounds=sizes, reducible_by_rank=rejected,
                   max_sinks=max(r['sinks'] for r in results))
    print(summary)
    (out/"propagation.json").write_text(json.dumps(summary,indent=2)+"\n")
    with (out/"propagation.jsonl").open("w") as stream:
        for r in results:
            print(json.dumps(r,separators=(',',':')),file=stream)


if __name__ == "__main__":
    compare(Path(__file__).resolve().parents[4]/'output/z-universal/strict/reductions')
