"""Identify five-triangle fans and their full face collars from oriented cycles."""
import argparse
from collections import Counter, defaultdict
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path

from flint import arb, arb_mat, ctx


def edges(face):
    return [tuple(sorted((a,b))) for a,b in zip(face,face[1:]+face[:1])]


def edge_faces(faces, ids):
    result=defaultdict(list)
    for i in ids:
        for edge in edges(faces[i]):
            result[edge].append(i)
    return result


def fans(faces):
    incident=defaultdict(list)
    for i,face in enumerate(faces):
        for v in face:
            incident[v].append(i)
    bordering=edge_faces(faces,range(len(faces)))
    if any(len(pair)!=2 for pair in bordering.values()):
        raise ValueError('Expected two incident faces at each edge of the sphere.')
    found=[]
    for apex, ids in sorted(incident.items()):
        if len(ids)!=5 or any(len(faces[i])!=3 for i in ids):
            continue
        nxt={}
        across={}
        for i in ids:
            f=faces[i]
            j=f.index(apex)
            a,b=f[(j+1)%3],f[j-1]
            nxt[a]=b
            across[a],=set(bordering[tuple(sorted((a,b)))])-{i}
        rim=[min(nxt)]
        while len(rim)<5:
            rim.append(nxt[rim[-1]])
        if len(set(rim))!=5 or nxt[rim[-1]]!=rim[0]:
            raise ValueError('Vertex link is not a simple five-cycle.')
        corners=[sorted(set(incident[v])-set(ids)-{across[rim[j-1]],across[v]})
                 for j,v in enumerate(rim)]
        outer=sorted(set(across.values()).union(*corners))
        found.append(dict(apex=apex,fan_faces=sorted(ids),rim=rim,
                          edge_faces=[across[v] for v in rim],corner_faces=corners,
                          full_collar_faces=outer,collar_sizes=dict(Counter(len(faces[i]) for i in outer))))
    return found


def panel_cycles(faces, length, pentagons):
    """Enumerate all simple unoriented dual cycles of exactly the specified face composition."""
    adjacency=defaultdict(set)
    for a,b in edge_faces(faces,range(len(faces))).values():
        adjacency[a].add(b)
        adjacency[b].add(a)
    found=[]
    def extend(path):
        if len(path)==length:
            if path[0] in adjacency[path[-1]] and path[1]<path[-1] and sum(
                    len(faces[j])==5 for j in path)==pentagons:
                found.append(path)
            return
        for b in adjacency[path[-1]]:
            if b>path[0] and b not in path:
                extend(path+[b])
    for a in adjacency:
        extend([a])
    return found


def ranks(faces, fan, bank):
    ids=fan['full_collar_faces']+fan['fan_faces']
    incidences=edge_faces(faces,ids)
    interior_edges=sorted(e for e,rows in incidences.items() if len(rows)==2)
    patch_vertices=set().union(*(set(faces[i]) for i in ids))
    boundary=set().union(*(set(e) for e,rows in incidences.items() if len(rows)==1))
    interior=sorted(patch_vertices-boundary)
    candidates=list(combinations([i for i,e in enumerate(interior_edges) if fan['apex'] in e],2))
    report=dict(vertices=sorted(patch_vertices),interior_vertices=interior,
                interior_edges=interior_edges,nominal_dimension=len(interior_edges)-3*len(interior))
    if len(interior_edges)!=3*len(interior)+2:
        return report
    choices={pair:[] for pair in candidates}
    for placement in bank['placements']:
        points={v:[arb(el) for el in pos] for v,pos in zip(placement['vertex_labels'],placement['coordinate_intervals'])}
        if not patch_vertices.issubset(points):
            continue
        columns=[]
        for a,b in interior_edges:
            d=[q-p for p,q in zip(points[a],points[b])]
            col=[(int(v==a)-int(v==b))*x for v in interior for x in d]
            columns.append(col)
        for pair,values in choices.items():
            matrix=arb_mat([list(row) for row in zip(*(c for j,c in enumerate(columns) if j not in pair))])
            values.append(matrix.det())
    report['fold_charts']=[]
    for pair,values in choices.items():
        if values:
            report['fold_charts'].append(dict(hinges=[interior_edges[j] for j in pair],
                tested=len(values),nonzero=sum(not v.contains(0) for v in values),
                minimum_absolute_lower=str(min(v.abs_lower() for v in values)),
                determinants=[str(v) for v in values]))
    return report


def main():
    cli=argparse.ArgumentParser(description=__doc__)
    for arg in ('input','bank','out'):
        cli.add_argument('--'+arg,type=Path,required=True)
    args=cli.parse_args()
    fb=args.input.read_bytes()
    bb=args.bank.read_bytes()
    faces=json.loads(fb)['faces']
    bank=json.loads(bb)
    result=dict(face_sha256=sha256(fb).hexdigest(),bank_sha256=sha256(bb).hexdigest(),
                dual_3pent_4triangle_cycles=panel_cycles(faces,7,3),fans=fans(faces))
    with ctx.workprec(200):
        for fan in result['fans']:
            fan['rigidity']=ranks(faces,fan,bank)
    with args.out.open('x') as f:
        json.dump(result,f,indent=2)


if __name__=='__main__':
    main()
