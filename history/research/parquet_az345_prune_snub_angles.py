"""Test the first switched Z in the snub lower-bound family using only local folds."""
from collections import Counter
from contextlib import redirect_stdout
from io import StringIO
from itertools import product

from flint import ctx
from parquet_az345_audit_snub import references, verify
from parquet_small_z_models import OUT, load, marked_rings
from parquet_z_4444_transfer_check import test as four_quad_folds
from parquet_z_degree_five import anchored, degree_word, reflect
from parquet_z_degree_five_free import free


def merged(pair, triangles, switched_edge=()):
    first, second = [triangles[i] for i in pair]
    seam = set(first) & set(second)
    boundary = {a:b for v in (first, second) for a,b in zip(v,v[1:]+v[:1])
                if {a,b} != seam}
    v = [min(boundary)]
    for _ in range(3):
        v.append(boundary[v[-1]])
    assert len(set(v)) == 4 and boundary[v[-1]] == v[0]
    # The diagonal joins the two obtuse corners of the ordinary A.
    w = [6 if x in seam else 3 for x in v]
    return tuple(v), tuple(9-k if x in switched_edge else k for x,k in zip(v,w))


def fold(ring):
    degrees = degree_word(ring)
    if 3 in degrees:
        return anchored(ring)
    if 5 in degrees:
        # Put the only five-link last, as in the free-transfer classifier.
        ring = ring if degrees[-1] == 5 else reflect(ring)
        assert degree_word(ring) == (4,4,4,5)
        return free(ring)[0]
    assert degrees == (4,4,4,4)
    return four_quad_folds(ring,20,256)['status']


def main():
    with redirect_stdout(StringIO()):
        matching, (first,second,e,stabilizer) = verify()
    assert stabilizer == 1
    snub = next(fs for _,name,fs,_ in references() if name == 'Snub Dodecahedron (laevo)')
    triangles = [tuple(f) for f in snub]
    fixed = [merged(p,triangles,e) for p in (first,second)]
    sites = set().union(*(set(v) for v,w in fixed))
    nearby = [p for p in matching if p not in (first,second)
              and any(set(triangles[i]) & sites for i in p)]
    fixed += [(v,(5,)*5) for v in triangles if len(v)==5 and set(v) & sites]
    first_vertices = set(fixed[0][0])
    influential = [p for p in nearby if first_vertices.intersection(*[triangles[i] for i in p])]
    assert len(nearby) == 5 and len(influential) == 2
    rings = Counter()
    by_choice = {}
    for flags in product((False,True),repeat=len(nearby)):
        patch = list(fixed)
        for pair,chosen in zip(nearby,flags):
            patch.extend([merged(pair,triangles)] if chosen else
                         [(triangles[i],(3,3,3)) for i in pair])
        ring = dict(marked_rings(patch))[0]
        rings[ring] += 1
        choice = tuple(flags[nearby.index(p)] for p in influential)
        assert by_choice.setdefault(choice,ring) == ring
    assert len(rings) == 4 and set(rings.values()) == {8}
    for ring in sorted(rings):
        result = fold(ring)
        assert result in ('empty','failed_quad')
        print(degree_word(ring),ring,result)
    print('Relevant pairs on the first Z:',influential)
    print('All',2**(len(matching)-2),'members are excluded by this face.')
    # The exclusion above only uses the snub map and the spherical fold equations.
    # Exercise each of the same three routines on an archived realized belt.
    controls = load(OUT/'parquet-small-z-census.json.gz')['belts']
    for label,status in [('3444.1','strict'),('4444.248','isolated'),('4445.20','strict')]:
        row = controls[label]
        assert row['known_type_count'] and fold(tuple(map(tuple,row['ring']))) == status
    print('Three positive controls passed.')


if __name__ == '__main__':
    with ctx.workprec(192):
        main()
