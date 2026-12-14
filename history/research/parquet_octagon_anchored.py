"""Trivalent-anchored angle belts of the octagon (6^2,12^2,6^2,12^2).

The returned indexed cycles include the three fully trivalent belts. Every
other returned cycle has a trivalent corner fixing both incident dihedrals.
"""

from collections import Counter

from flint import ctx

from parquet_hp_outer import neighbors
from parquet_hp_window import quad_domain
from parquet_mixed_chains import REAL, anchored_rings as join_chains, build_chains, four_states, tri_cos
from parquet_trivalent_ring import stars
from parquet_trivalent_survey import FACES


FACE = (6, 6, 12, 12)*2


def certify_label_bound():
    # A sector n>30 can appear only on an equiangular panel, hence has the
    # same label at both ends. It cannot meet a 12: 150 + 60 + 150 already
    # exhausts the defect. Its basal edge must join two 6s, both trivalent
    # with a 3 beside n. On the adjoining 6--12 edge its cosine C(6,3,n)
    # decreases strictly with n. Compare the far end, allowing either valence.
    assert max(max(word) for word in FACES) == 30
    threshold = tri_cos(6, 3, 30, True)
    assert neighbors(3) == {3, 6, 12, 30}
    tri_twelve = [(a,b) for a,b in stars(12) if a in neighbors(3)]
    assert tri_twelve == [(3,b) for b in range(5,12)] + [(6,3)]
    assert all(REAL.gt(tri_cos(12,a,b,True), threshold) for a,b in tri_twelve)
    assert four_states(12) == [(3,3,3)]
    lower, _ = quad_domain(12, (3,3,3))
    assert REAL.gt(lower, threshold)


def anchored_rings():
    ctx.prec = 192
    certify_label_bound()
    chains, _ = build_chains(FACE)
    rings = join_chains(chains, FACE)
    assert Counter(sum(len(s) == 3 for s in r) for r in rings) == {0:3, 2:6, 4:57, 6:12}
    return rings


if __name__ == '__main__':
    rings = anchored_rings()
    print('Indexed rings by number of quadrivalent vertices:',
          sorted(Counter(sum(len(s) == 3 for s in r) for r in rings).items()))
