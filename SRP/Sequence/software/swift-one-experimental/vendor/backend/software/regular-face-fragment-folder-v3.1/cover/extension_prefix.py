"""Necessary whole-body tests using at most two simultaneously unplaced vertices.

If three placed vertices prescribe the radii to an outside vertex, its position
lies in the union of two interval balls/boxes returned by trilateration. Thus
every further prescribed chord from it to a placed vertex, or to another such
outside vertex, must meet at least one remaining combination of signs. Ambiguous
pivots impose no restriction. No compatibility assumption across different pairs
is needed, and a surviving box is never a proof of an extension.
"""
from itertools import combinations, permutations

from flint import arb, ctx

from geometric import edge, literal, whole_body_disk_map


_PREAMBLE = r"""
struct OutsideLifts {
    Vec<I> points[2];
    unsigned signs;
    bool bounded;
};
static OutsideLifts outside_spheres(Vec<I> a,Vec<I> b,Vec<I> c,
        I ab,I ac,I bc,I ra,I rb,I rc,bool symmetric,bool balanced) {
    I dot_bc=(ab+ac-bc)*C(.5);
    I gram=ab*ac-sq(dot_bc);
    if(!finite(gram)||gram.l<=0)return {{},3,false};
    auto q=lift(a,b,c,ab,ac,bc,ra,rb,rc,symmetric,balanced);
    if(!q.possible)return {{},0,true};
    return {{q.base+q.offset,q.base-q.offset},3,true};
}
static void outside_chord(OutsideLifts& s,Vec<I> p,I chord) {
    if(!s.bounded)return;
    for(int i=0;i<2;i++)if(chord_miss(s.points[i],p,chord))s.signs&=~(1u<<i);
}
static bool outside_pair(const OutsideLifts& a,const OutsideLifts& b,I chord) {
    if(!a.bounded||!b.bounded)return true;
    for(int i=0;i<2;i++)for(int j=0;j<2;j++)
        if((a.signs&(1u<<i))&&(b.signs&(1u<<j))&&
                !chord_miss(a.points[i],b.points[j],chord))return true;
    return false;
}
"""


def compile_prefix(plan, body_faces):
    """Return standalone C++ prefix_possible(p) for a fully placed disk and metadata."""
    body, local = whole_body_disk_map(plan['disk_faces'], dict(plan, whole_body_faces=body_faces))
    neighbors = {}
    for face in body:
        n = len(face)
        for j, k in combinations(range(n), 2):
            gap = min(k-j, n+j-k)
            key = (3, 1) if gap == 1 else (n, gap)
            a, b = face[j], face[k]
            neighbors.setdefault(a, {})[b] = key
            neighbors.setdefault(b, {})[a] = key

    with ctx.workprec(160):
        values = {(3,1):'C(1)'}
        for row in neighbors.values():
            for key in row.values():
                if key not in values:
                    n, gap = key
                    values[key] = literal(((arb.pi()*gap/n).sin()/(arb.pi()/n).sin())**2)

    def target(a,b):
        if b in neighbors[a]:
            return values[neighbors[a][b]]
        return f'norm(position({local[a]})-position({local[b]}))'

    selected = {}
    for vertex in sorted(neighbors.keys()-local.keys()):
        known = sorted(neighbors[vertex].keys() & local.keys())
        if len(known) < 3:
            continue

        def score(anchors):
            a,b,c = anchors
            sides = [neighbors[i].get(j) for i,j in combinations(anchors,2)]
            symmetric = sides[0] is not None and sides[0] == sides[1]
            return (-sum(x is not None for x in sides), -int(symmetric), anchors)

        a,b,c = min(permutations(known,3), key=score)
        selected[vertex] = (a,b,c), sorted(set(known)-{a,b,c})

    body_pairs = [edge(u,v) for u,v in combinations(selected,2) if v in neighbors[u]]
    lines = [_PREAMBLE, 'template<class S> bool prefix_possible(const Vec<S>* p){',
             'struct Restore { bool saved=bad; ~Restore(){bad=saved;} } restore;',
             'auto position=[&](int v){return Vec<I>{value(p[v].x),value(p[v].y),value(p[v].z)};};']
    for v, (anchors, extra) in selected.items():
        a,b,c = anchors
        symmetric = neighbors[a].get(b) is not None and neighbors[a].get(b)==neighbors[a].get(c)
        balanced = neighbors[v][b] == neighbors[v][c]
        args = [f'position({local[k]})' for k in anchors]
        args += [target(i,j) for i,j in combinations(anchors,2)]
        args += [target(v,i) for i in anchors] + [str(symmetric).lower(), str(balanced).lower()]
        lines.append(f'auto e{v}=outside_spheres('+','.join(args)+');')
        for other in extra:
            lines.append(f'outside_chord(e{v},position({local[other]}),{target(v,other)});')
        lines.append(f'if(!e{v}.signs)return false;')
    for v,w in body_pairs:
        lines.append(f'if(!outside_pair(e{v},e{w},{target(v,w)}))return false;')
    lines.append('return true;}')
    return '\n'.join(lines)+'\n', {'pivots':selected,'mutual_chords':body_pairs}
