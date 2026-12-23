"""Necessary local hinge signs for an embedded sphere with strictly exposed vertices."""
import argparse
from itertools import combinations
from fractions import Fraction
from functools import lru_cache
from math import ceil
import json
from pathlib import Path
import sys

import networkx as nx

HERE=Path(__file__).resolve().parent
sys.path.append(str(HERE.parent/'regular-face-algebraic-v10/frames'))
from holonomy import topology


def edge(v,w):return tuple(sorted((v,w)))


def restrictions(faces,stars):
    """The star uses positively oriented corners (next ray, previous ray, face)."""
    caps={}
    isograms=[]
    for v,star in stars.items():
        sizes=[len(faces[f]) for _,_,f in star]
        if len(sizes)==4 and sizes[:2]==sizes[2:]:
            isograms.append(v)
            caps[v]=0
        else:caps[v]=len(sizes)-3
    forced={edge(v,a) for v,star in stars.items() if caps[v]==0 for a,_,_ in star}
    return caps,isograms,forced


def matching_bound(edges, caps, forced):
    # In a maximum matching each unused edge gadget can be matched internally.
    # Every edge consuming two endpoint slots contributes one excess match.
    graph=nx.Graph()
    eligible=[e for e in edges if e not in forced]
    for i,(v,w) in enumerate(eligible):
        a,b=('e',i,0),('e',i,1)
        graph.add_edge(a,b)
        for k in range(caps[v]):graph.add_edge(a,('s',v,k))
        for k in range(caps[w]):graph.add_edge(b,('s',w,k))
    matched=nx.algorithms.matching.max_weight_matching(graph,maxcardinality=True)
    return len(matched)-len(eligible)


def forbidden_pairs(faces,stars):
    pairs=set()
    for v,star in stars.items():
        if len(star)!=5:continue
        arcs=[Fraction(len(faces[f])-2,len(faces[f])) for _,_,f in star]
        for i in range(5):
            run=sum(arcs[(i+j)%5] for j in (-1,0,1))
            if 2*run>sum(arcs):
                pairs.add(tuple(sorted((edge(v,star[i][0]),edge(v,star[(i+1)%5][0])))))
    return pairs


def dual_bound(faces,forced,excluded_pairs):
    incidence={}
    caps={}
    for i,f in enumerate(faces):
        cycle=[edge(a,f[j-1]) for j,a in enumerate(f)]
        for e in cycle:
            if e not in forced:incidence.setdefault(e,[]).append(i)
        # Enumerate the small cycle only when all adjacent unforced hinges conflict.
        if all(a in forced or b in forced or tuple(sorted((a,b))) in excluded_pairs
               for a,b in zip(cycle,cycle[1:]+cycle[:1])):
            caps[i]=len(f)//2
        else:caps[i]=len(f)
    dual_edges=[tuple(ids) for ids in incidence.values()]
    return matching_bound(dual_edges,caps,set())


def independent_bound(edges,pairs,state_limit=50000):
    """Maximum independent set of the pair-conflict graph, with a bounded optional search."""
    if len(edges)>180:return None,0
    index={e:i for i,e in enumerate(edges)}
    adj=[0]*len(edges)
    for a,b in pairs:
        if a in index and b in index:
            adj[index[a]] |= 1<<index[b]
            adj[index[b]] |= 1<<index[a]
    visits=0
    @lru_cache(None)
    def solve(mask):
        nonlocal visits
        visits+=1
        if visits>state_limit:raise TimeoutError
        if not mask:return 0
        component=0
        pending=mask&-mask
        while pending:
            bit=pending&-pending
            component |= bit
            i=bit.bit_length()-1
            neighbors=adj[i]&mask
            # An isolated or pendant vertex belongs to some optimum.
            if neighbors.bit_count()<=1:
                return 1+solve(mask&~(bit|neighbors))
            pending=(pending|neighbors)&~component
        if component!=mask:return solve(component)+solve(mask&~component)
        vertices=[i for i in range(len(edges)) if mask>>i&1]
        for i in vertices:
            neighbors=adj[i]&mask
            if neighbors.bit_count()==2:
                a=neighbors&-neighbors
                # If the two neighbors are adjacent, replace either by i.
                if adj[a.bit_length()-1]&(neighbors^a):
                    return 1+solve(mask&~((1<<i)|neighbors))
        i=max(vertices,key=lambda j:(adj[j]&mask).bit_count())
        keep=1+solve(mask&~((1<<i)|adj[i]))
        omit=solve(mask&~(1<<i))
        return max(keep,omit)
    try:
        result=solve((1<<len(edges))-1)
    except TimeoutError:
        result=None
    return result,visits


@lru_cache(None)
def cosine_ceiling(perimeter,degree):
    """A strict rational upper bound on cos(sqrt(4 pi² - L²)/degree)."""
    if perimeter>=2:return None
    from flint import arb,ctx
    with ctx.workprec(128):
        q=arb(str(perimeter))
        cutoff=(arb.pi()*(4-q*q).sqrt()/degree).cos()
        denominator=2**20
        num=ceil(float(cutoff.upper())*denominator)+1
        rational=Fraction(num,denominator)
        if rational>=1 or not cutoff<arb(str(rational)):return None
        return rational


def perimeter(faces,star):
    return sum((Fraction(len(faces[i])-2,len(faces[i])) for _,_,i in star),Fraction())


def analyze(cycles):
    faces,stars,edges=topology(cycles)
    caps,isograms,forced=restrictions(faces,stars)
    pairs=forbidden_pairs(faces,stars)
    primal=matching_bound(edges,caps,forced);dual=dual_bound(faces,forced,pairs)
    independent,visits=independent_bound(sorted(set(edges)-forced),pairs)
    return dict(edge_count=len(edges),alternating_four_stars=sorted(isograms),forced_strictly_convex=sorted(forced),
                forced_strictly_convex_count=len(forced),remaining_edges=len(edges)-len(forced),
                maximum_flat_or_reflex=min(x for x in [primal,dual,independent] if x is not None),
                conflict_graph_bound=independent,conflict_graph_states=visits,vertex_matching_bound=primal,face_matching_bound=dual,
                forbidden_adjacent_pairs=len(pairs),
                cosine_upper_for_some_convex_edge={str(v):str(cosine_ceiling(perimeter(faces,star),len(star)))
                    for v,star in stars.items() if cosine_ceiling(perimeter(faces,star),len(star)) is not None},
                nonconvex_capacity={str(v):c for v,c in sorted(caps.items())},
                scope='Necessary sign conditions under strict exposure and proper embedding; counts do not establish a full-body pose.')


def predicates(faces,stars,sines,cosines=None):
    """SMT-LIB lines for a full or partial edge→signed-fold-sine expression map.

    matches the holonomy convention axis . (previous_normal cross next_normal).
    One common orientation choice is essential. This accepts both reflected poses.
    """
    capacity,_,forced=restrictions(faces,stars)
    clauses=[(e,) for e in sorted(forced & sines.keys())]
    for v,star in stars.items():
        if capacity[v]==0:continue
        # A strictly convex edge is already a witness in every clause containing it.
        edges=[edge(v,a) for a,_,_ in star if edge(v,a) in sines and edge(v,a) not in forced]
        clauses.extend(combinations(edges,capacity[v]+1))
    out=['(declare-const srp_faces_outward Bool)',
         '(define-fun srp_convex ((s Real)) Bool (ite srp_faces_outward (< s 0) (> s 0)))']
    for group in clauses:
        terms=[f'(srp_convex {sines[e]})' for e in group]
        expr=terms[0] if len(terms)==1 else '(or '+' '.join(terms)+')'
        out.append(f'(assert {expr})')
    for a,b in sorted(forbidden_pairs(faces,stars)):
        if a in forced or b in forced or a not in sines or b not in sines:continue
        out.append(f'(assert (or (srp_convex {sines[a]}) (srp_convex {sines[b]})))')
    if cosines is not None:
        for v,star in stars.items():
            incident=[edge(v,a) for a,_,_ in star]
            if not all(e in cosines and e in sines for e in incident):continue
            cut=cosine_ceiling(perimeter(faces,star),len(star))
            if cut is None:continue
            numerator=str(cut.numerator) if cut>=0 else f'(- {-cut.numerator})'
            ceiling=f'(/ {numerator} {cut.denominator})'
            terms=[f'(and (srp_convex {sines[e]}) (< {cosines[e]} {ceiling}))' for e in incident]
            out.append('(assert (or '+' '.join(terms)+'))')
    return out if len(out)>2 else []


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    source=parser.add_mutually_exclusive_group(required=True)
    source.add_argument('--case');source.add_argument('--input',type=Path)
    options=parser.parse_args()
    if options.case:
        i=int(options.case.upper().removeprefix('C'))-1
        cases=HERE.parent/'srp-census-realizer-v12/inputs/pass81-candidates.jsonl'
        faces=json.loads(cases.read_text().splitlines()[i])['faces']
    else:faces=json.loads(options.input.read_text())['faces']
    print(json.dumps(analyze(faces),indent=2))

if __name__=='__main__':main()
