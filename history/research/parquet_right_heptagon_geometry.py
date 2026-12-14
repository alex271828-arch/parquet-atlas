"""Exact prism cap obstruction and tiled witness for G=(4,12,12,4,12,6,12)."""
from hashlib import sha256

from flint import ctx

from parquet_decagon_333_closures import verified_code
from parquet_eleven_333_witnesses import verify_tiling
from parquet_mixed_chains import REAL, trig
from parquet_right_octagon_closures import check_prism_cap

FACE = (4, 12, 12, 4, 12, 6, 12)


def prism():
    # The earlier cap obstruction uses just one pair of neighboring corners
    # with labels 4 and 12 on the upper rim of an upright rectangular belt.
    assert FACE[:2] == (4, 12)
    check_prism_cap()

    lengths = (1, 1, 1, 0, 0, 1, 1, 0, 1, 1, 0, 0)
    certificate = 'STTTS'
    verify_tiling(lengths, certificate)
    dirs = [i for i, length in enumerate(lengths) if length]
    assert tuple(12 // ((j-i) % 12) for i,j in zip(dirs[-1:]+dirs[:-1], dirs)) == FACE

    c,s = trig(12, True)
    dx,dy = REAL(1),REAL(0)
    x = y = REAL(0)
    base = []
    for length in lengths:
        if length:
            base.append((x,y))
        x,y = x+length*dx, y+length*dy
        dx,dy = -c*dx-s*dy, s*dx-c*dy
    assert x == y == 0
    n = len(base)
    points = [(x,y,REAL(h)) for h in (0,1) for x,y in base]
    faces = [(list(range(n)), FACE), (list(range(n,2*n)), FACE)]
    for i in range(n):
        j = (i+1) % n
        faces.append(([i,j,j+n,i+n], (4,)*4))
    angles = {120//k: (-trig(k, True)[0],trig(k, True)[1]) for k in set(FACE)}
    code = verified_code(points,faces,angles)
    return {
        'name': 'right heptagonal prism',
        'base_word': FACE, 'base_lengths_in_30_degree_directions': lengths,
        'base_unit_tiling': certificate, 'height': 1,
        'vertices': len(points), 'edges': sum(len(ring) for ring,_ in faces)//2,
        'facet_count': len(faces),
        'unmarked_map_sha256': sha256(repr(code).encode()).hexdigest(),
        'faces': [{'vertices': ring, 'angle_labels': labels} for ring,labels in faces],
    }


if __name__ == '__main__':
    import json
    with ctx.workprec(192):
        print(json.dumps(prism(), indent=2))
