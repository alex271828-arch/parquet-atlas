"""Count the angular belts of a marked C16 after pass 20, modulo D16."""
from parquet_c20_belts import (QUAD, closed_rings, dihedral_counts, oriented_stars,
                              representatives, transitions)
from parquet_face_domains import get_catalogue
from parquet_z_3344_paired_anchors import save
from parquet_z_trivalent import A, FACE, ORDINARY, RETIRED
from parquet_z_trivalent_totals import OUT

SEED = 16
LABELS = tuple(k for k in ORDINARY if k <= SEED)


def census():
    catalogue = get_catalogue(RETIRED | {(20,)*20})
    assert not catalogue.admits_edge(20, 20)
    fans = oriented_stars(SEED, LABELS)
    raw = transitions(fans, False, SEED, catalogue)
    folded = transitions(fans, True, SEED, catalogue)
    # Mixed degrees would need a trivalent fold strictly inside the
    # quadrivalent interval on a compatible edge.
    for fan, next_fans in folded.items():
        assert next_fans == (fan[::-1],)
    sizes = {min(fan, fan[::-1]) for fan in fans}
    assert sizes == {(3,5),(3,6),(3,8),(4,4),(4,5),QUAD}
    for n in (4,6):
        for graph in (raw, folded):
            assert dihedral_counts(graph,n)['up_to_dihedral'] == len(representatives(closed_rings(graph,n)))
    cycles = closed_rings(folded, SEED)
    rings = representatives(cycles)
    counts = dihedral_counts(folded, SEED)
    assert counts['labelled'] == len(cycles) and counts['up_to_dihedral'] == len(rings)
    return dict(pass_name='16',follows='20',seed=SEED,ordinary=LABELS,mixed=(FACE,A),
                oriented_fans=fans,edges_before_folds=dihedral_counts(raw,SEED),
                edges_after_folds=counts,angular_rings=rings,
                transitions=[dict(fan=fan,following=fs) for fan,fs in folded.items()])


if __name__=='__main__':
    data = census()
    save(OUT/'parquet-c16-belts.json',data)
    print(data['edges_before_folds'], data['edges_after_folds'])
