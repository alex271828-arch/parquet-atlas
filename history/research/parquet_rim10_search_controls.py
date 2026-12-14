"""Closed-map controls for the independent search on decagonal rim (17,17,17).

Family geometry is used only to construct the comparison set.  A map key uses
the cyclic corner labels and the two dart permutations, independently of all
vertex numbering, facet ordering, normals and edge lengths.
"""
from collections import defaultdict
from hashlib import sha256
from itertools import product

from flint import ctx

from parquet_rim8_control_closures import read_mark
from parquet_rim10_search_topology import map_code
from parquet_rim10_arc_witnesses import add_cupolas, regular_parent
from parquet_rim10_family_geometry import cut_crowns
from parquet_rim10_family_markings import marked_frame, seat_extensions
from parquet_sixty_ncap_witnesses import bevel


def map_hash(faces, seed=0):
    """Compact digest for displaying or serializing an exact canonical code."""
    return sha256(repr(map_code(faces,seed)).encode("ascii")).hexdigest()


def control_maps(marked_codes=False):
    """Group marked-to-unmarked codes by first layer; default to serialized digests."""
    encode = map_code if marked_codes else map_hash
    with ctx.workprec(192):
        frame = marked_frame()
        seats = frozenset(j for i,(_,j) in enumerate(frame[2]) if i%3 == 1)
        setup, = seat_extensions(*frame)[seats]
        assert not setup["deep"] and not setup["required_D_positions"] and len(setup["free_edges"])==6
        points, faces, edges, seed_edges = regular_parent()
        points, faces = add_cupolas(points,faces,seats)
        result = defaultdict(dict)
        expected_path = ((3,10),(10,3),(3,4,3),(3,4,3),(3,10),(10,3))
        for bits in product((False,True),repeat=6):
            chosen = seed_edges[:2]+[e for e,b in zip(setup["free_edges"],bits) if b]
            p,f = bevel(points,faces,[edges[e] for e in chosen])
            crowns = [r for r,w in f if w==(5,)*5]
            assert len(crowns)==3
            for cut in product((False,True),repeat=3):
                _, fs = cut_crowns(p,f,[r for r,b in zip(crowns,cut) if b])
                arcs, edge_faces, _ = read_mark(fs,0,n=10)
                assert arcs == (expected_path,)*3
                center_words = [edge_faces[j][1] for j in (2,8,14)]
                ids = tuple({(3,3,3):1,(3,3,6,6):2}[w] for w in center_words)
                group = result[min(ids,ids[::-1])]
                key = encode(fs)
                if key not in group:
                    group[key] = encode(fs,seed=None)
    assert len(result)==6 and sum(map(len,result.values()))==288
    return dict(sorted(result.items()))


if __name__ == "__main__":
    import json
    control = control_maps()
    print(json.dumps([{"strip_assignment":key, "marked_to_unmarked":value}
                      for key,value in control.items()], indent=2))
