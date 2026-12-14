"""The entirely trivalent marked octagonal rims in the B census."""
from parquet_rim8_cupola import octagonal_arcs
from parquet_rim8_incidence import rim_orbits


def trivalent_rims(arcs=None):
    """Canonical one-based arc triples, up to reflection fixing the marked B."""
    if arcs is None:
        arcs = octagonal_arcs()
    trivalent = {i for i, arc in enumerate(arcs) if all(len(state) == 2 for state in arc)}
    rims = [tuple(i + 1 for i in triple) for triple in rim_orbits(arcs)
            if all(i in trivalent for i in triple)]
    assert len(trivalent) == 4 and len(rims) == 36
    return rims
