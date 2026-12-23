"""Unsigned edge flanking-dot constraints and their link to each signed fold."""
from functools import lru_cache
from standard_support import local_gram as g
from standard_support.folds import FoldCover, div_positive, indices
from .phase import phase_bins
from .star_model import model

COVER = FoldCover(32)


@lru_cache(maxsize=512)
def ternary(word):
    """Four consecutive rays A,B,C,D, with prescribed AB, BC, CD scalar products."""
    a,b,c = (g.cosine(k) for k in word)
    den = g.sub(g.ONE, g.square(b))
    # A and D have determined planar projections onto (B,C) and two normal signs.
    # The middle rays enclose a regular polygon angle strictly between 0 and pi.
    if den[0] <= 0:
        return (COVER.full_mask,) * (COVER.bins*COVER.bins)
    cells = [(-g.S+i*COVER.step, -g.S+(i+1)*COVER.step) for i in range(COVER.bins)]
    rows = []
    first = [g.det3(a,b,x) for x in cells]
    last = [g.det3(b,c,y) for y in cells]
    ac = g.mul(a,c)
    for x, left in zip(cells, first):
        for y, right in zip(cells, last):
            if left[1] < 0 or right[1] < 0:
                rows.append(0)
                continue
            rad = g.sqrt(g.mul((max(0,left[0]),left[1]), (max(0,right[0]),right[1])))
            centre = g.sub(g.add(g.mul(a,y),g.mul(x,c)), g.mul(b,g.add(ac,g.mul(x,y))))
            rows.append(COVER.cells(div_positive(g.add(centre,rad),den))
                        | COVER.cells(div_positive(g.sub(centre,rad),den)))
    return tuple(rows)


@lru_cache(maxsize=256)
def hinge(p, q, m):
    """Map closed signed dihedral bins to unsigned flanking-ray dot bins."""
    cp, sp = g.trig(p)
    cq, sq = g.trig(q)
    a,b = g.mul(cp,cq),g.mul(sp,sq)
    return tuple(COVER.cells(g.sub(a,g.mul(b,x))) for x,z in phase_bins(m))


@lru_cache(maxsize=16384)
def restrict_two(rows, d1, d2):
    active1 = active2 = 0
    for i in indices(d1):
        mask = rows[i] & d2
        if mask:
            active1 |= 1 << i
            active2 |= mask
    return active1,active2


@lru_cache(maxsize=8192)
def restrict_three(word, d1, d2, d3):
    rows = ternary(word)
    a = b = c = 0
    for i in indices(d1):
        offset = i*COVER.bins
        for j in indices(d2):
            mask = rows[offset+j] & d3
            if mask:
                a |= 1<<i
                b |= 1<<j
                c |= mask
    return a,b,c


class StarNetwork:
    def __init__(self, stars, edges, belts, bins):
        edges_to_vars, pairs, self.triples, pins = model(stars, edge_variables=True)
        self.domains = [COVER.full_mask]*(1+max(edges_to_vars.values()))
        for var,n in pins:
            self.domains[var] &= COVER.cells(g.cosine(n))
        self.pairs = [(i,j,COVER.embedded_relation(sizes)[0]) for i,j,sizes in pairs]
        face_sizes = [[] for edge in edges]
        for variables, words in belts:
            for e in variables:
                face_sizes[e].append(words[0][0])
        self.hinges = [(edges_to_vars[edge],hinge(*sorted(face_sizes[e]),bins))
                       for e,edge in enumerate(edges)]

    def narrow(self, signed, unsigned):
        """One sweep. All returned domains still cover every geometric solution."""
        updates = set()
        for e,(x,rows) in enumerate(self.hinges):
            a,b = restrict_two(rows,signed[e],unsigned[x])
            if a != signed[e]:
                signed[e] = a
                updates.add(e)
            unsigned[x] = b
        for x,y,rows in self.pairs:
            a,b = restrict_two(rows,unsigned[x],unsigned[y])
            unsigned[x] &= a
            unsigned[y] &= b
        for x,y,z,word in self.triples:
            a,b,c = restrict_three(word,unsigned[x],unsigned[y],unsigned[z])
            unsigned[x] &= a
            unsigned[y] &= b
            unsigned[z] &= c
        return updates
