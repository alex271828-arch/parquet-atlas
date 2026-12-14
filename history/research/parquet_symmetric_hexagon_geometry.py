"""Cap obstruction and exact prism witness for the symmetric hexagon S."""
from hashlib import sha256
from itertools import product

from flint import ctx

from parquet_decagon_333_closures import verified_code
from parquet_eleven_333_witnesses import verify_tiling
from parquet_layer_links import angle
from parquet_mixed_chains import REAL, tri_cos, trig


FACE = (3,12,12,3,12,12)


def prism():
    """Test the two split rim links and certify a square-and-triangle model."""
    pairs = {f: [(a,b) for a,b in product((3,4,5),repeat=2)
                 if angle(f)<angle(a)+angle(b)<1] for f in (3,12)}
    assert set(pairs[12]) == {(3,5),(5,3)}
    assert set(pairs[3]) == {(3,3),(3,4),(3,5),(4,3),(5,3)}
    cosines = {f: [tri_cos(f,a,b,True) for a,b in options] for f,options in pairs.items()}
    assert all(x!=y for x,y in product(cosines[3],cosines[12]))

    # Successive directions are measured in units of 30 degrees.
    lengths = (1,1,1,0,0,0)*2
    tiles = verify_tiling(lengths,'TTS')
    assert sorted(n for _,_,n in tiles) == [3,3,4]
    dirs = [i for i,n in enumerate(lengths) if n]
    assert tuple(12//((j-i)%12) for i,j in zip(dirs[-1:]+dirs[:-1],dirs)) == FACE
    co,si = trig(12,True)
    u,v = REAL(1),REAL(0)
    x=y=REAL(0)
    base=[]
    for length in lengths:
        if length:
            base.append((x,y))
        x,y=x+length*u,y+length*v
        u,v=-co*u-si*v,si*u-co*v
    assert x==y==0
    n=len(FACE)
    vertices = [(x,y,REAL(h)) for h in (0,1) for x,y in base]
    faces = [(list(range(n)),FACE),(list(range(n,2*n)),FACE)]
    for i in range(n):
        j=(i+1)%n
        faces.append(([i,j,j+n,i+n],(4,)*4))
    angles = {120//k:(-trig(k,True)[0],trig(k,True)[1]) for k in (3,4,12)}
    code = verified_code(vertices,faces,angles)
    return {
        'name':'right prism over the symmetric hexagon', 'base_word':FACE,
        'height':1, 'base_lengths_in_30_degree_directions':lengths,
        'base_unit_tiling':'TTS', 'vertices':len(vertices), 'edges':3*n, 'facet_count':len(faces),
        'unmarked_map_sha256':sha256(repr(code).encode()).hexdigest(),
        'faces':[{'vertices':cycle,'angle_labels':word} for cycle,word in faces],
    }


if __name__=='__main__':
    import json
    with ctx.workprec(192):
        print(json.dumps(prism(),indent=2))
