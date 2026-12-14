"""Independent small-stratum audit from the NetworkX atlas of all graphs through V=7.

Count angular assignments by Burnside's lemma and check raw records by graph
isomorphism and their complete corner-colour orbits, independently of the
generator's canonical traversal and project IDs.
"""
import argparse
from collections import Counter, defaultdict
from functools import cached_property
import gzip
import itertools
import json
from pathlib import Path

import networkx as nx


DEGREES = {3: 60, 4: 90, 5: 108, 6: 120}
WORD_SET = {(4,)*4, (3,6,3,6), (6,3,6,3)}
WORD_SET.update(tuple(3 if (i-j) % 4 < 2 else 6 for i in range(4)) for j in range(4))
WORDS = tuple(sorted(WORD_SET))


def skeleton(faces):
    graph = nx.Graph()
    for vs, _ in faces:
        graph.add_edges_from(zip(vs, vs[1:]+vs[:1]))
    return graph


class Shape:
    def __init__(self, graph, embedding):
        self.graph = graph
        seen = set()
        self.faces = []
        for a,b in embedding.edges:
            if (a,b) not in seen:
                self.faces.append(tuple(embedding.traverse_face(a,b,seen)))
        self.quads = [vs for vs in self.faces if len(vs)==4]
        self.slots = [(frozenset(vs),v) for vs in self.quads for v in vs]
        self.allowed = all(3<=len(vs)<=5 for vs in self.faces)

    @cached_property
    def permutations(self):
        out = []
        gm = nx.isomorphism.GraphMatcher(self.graph, self.graph)
        for g in gm.isomorphisms_iter():
            out.append(tuple(self.slots.index((frozenset(g[v] for v in vs), g[q])) for vs,q in self.slots))
        return out

    def intrinsic_key(self, colours):
        return min(tuple(colours[j] for j in p) for p in self.permutations)

    def count(self):
        base = {v:0 for v in self.graph}
        for vs in self.faces:
            if len(vs)!=4:
                for v in vs:
                    base[v] += DEGREES[len(vs)]
        valid = set()
        for words in itertools.product(WORDS,repeat=len(self.quads)):
            sums = dict(base)
            for vs,w in zip(self.quads,words):
                for v,k in zip(vs,w):
                    sums[v] += DEGREES[k]
            if max(sums.values())<360:
                valid.add(tuple(itertools.chain.from_iterable(words)))
        fixed_sum = sum(sum(all(w[j]==w[i] for i,j in enumerate(p)) for w in valid)
                        for p in self.permutations)
        n, remainder = divmod(fixed_sum,len(self.permutations))
        assert remainder==0
        self.keys = {self.intrinsic_key(w) for w in valid}
        assert n==len(self.keys)
        return n

    def external_key(self, faces, g):
        colours = {}
        for vs,w in faces:
            assert len(vs)==len(w)
            if len(vs)==4:
                assert tuple(w) in WORD_SET
                face = frozenset(g[v] for v in vs)
                colours.update({(face,g[v]):k for v,k in zip(vs,w)})
            else:
                assert list(w)==[len(vs)]*len(vs)
        return self.intrinsic_key(tuple(colours[s] for s in self.slots))


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--through',type=int,choices=range(4,8),default=7)
    parser.add_argument('--raw',type=Path,help='directory with vNN.jsonl.gz for full comparison')
    args=parser.parse_args()
    atlas=nx.graph_atlas_g()
    for n in range(4,args.through+1):
        shapes=defaultdict(list)
        counts=Counter()
        for graph in atlas:
            if len(graph)!=n or min(dict(graph.degree()).values())<3 or max(dict(graph.degree()).values())>5:
                continue
            planar,emb=nx.check_planarity(graph)
            if not planar or nx.node_connectivity(graph)<3:
                continue
            shape=Shape(graph,emb)
            if not shape.allowed:
                continue
            counts['maps'] += 1
            counts['decorations'] += shape.count()
            shapes[tuple(sorted(dict(graph.degree()).values()))].append(shape)
        if args.raw:
            path=args.raw/f'v{n:02d}.jsonl.gz'
            seen=set()
            with gzip.open(path,'rt') as f:
                for line in f:
                    r=json.loads(line)
                    graph=skeleton(r['faces'])
                    d=tuple(sorted(dict(graph.degree()).values()))
                    for shape in shapes[d]:
                        gm=nx.isomorphism.GraphMatcher(graph,shape.graph)
                        if gm.is_isomorphic():
                            k=shape.external_key(r['faces'],gm.mapping)
                            assert k in shape.keys
                            item=(shape,k)
                            assert item not in seen
                            seen.add(item)
                            break
                    else:
                        raise ValueError('unknown skeleton',r['id'])
            assert len(seen)==counts['decorations']
            counts['raw_records_verified']=len(seen)
        print(n,dict(counts),flush=True)


if __name__=='__main__':
    main()
