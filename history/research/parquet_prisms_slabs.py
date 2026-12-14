"""The 33 slab types in Prisms and Slabs. Run with python3.10.

T/Z describes the six shrinking panels of the first band, in the seed
pass's original order. Only TTTTTT can continue above its hexagonal rim.
Its optional second band is recorded in rim order (R = rectangle). The
unmarked angle map identifies equivalent phases and previously owned
types, including those seen again from the opposite horizontal face.
"""
import json
from collections import Counter
from hashlib import sha256
from pathlib import Path

from flint import ctx

import parquet_decagon_333_witnesses as symmetric
import parquet_eleven_333_witnesses as eleven
import parquet_nonagon_333_witnesses as nonagon
import parquet_octagon_tz_layers as octagon
import parquet_unequal_decagon_witnesses as unequal
from parquet_decagon_333_closures import first_slab, verified_code
from parquet_decagon_333_ends import hex_band_at_length
from parquet_eleven_333_layer import canonical_face
from parquet_f_cap_witnesses import oriented_faces
from parquet_hp_outer import ball
from parquet_mixed_chains import REAL, trig
from parquet_octagon_closures import model as octagon_model


OUT = Path(__file__).resolve().parents[1] / 'output'
PASSES = (
    ('mixed eleven-gon', 'eleven-333', eleven, 7),
    ('mixed octagon', 'octagon', octagon, 8),
    ('symmetric decagon', 'decagon-333', symmetric, 6),
    ('unequal decagon', 'unequal-decagon', unequal, 6),
    ('mixed nonagon', 'nonagon-333', nonagon, 6),
)


def certificates(source):
    """Return six-letter words, the two edge walks and their dissection proofs."""
    if source is octagon:
        # The octagon census uses the opposite orientation of the slab.
        a = (0, 1, 0, 0, 1, 0)
        for pattern, (b, top, base) in source.CERTIFICATES.items():
            lower = eleven.interleave(a, tuple(x + 1 for x in b))
            upper = eleven.interleave(tuple(x + 1 for x in a), b)
            yield pattern, lower, upper, base, top
        return
    if source is eleven:
        proofs = {''.join('Z' if v else 'T' for v in w): (base, top)
                  for w, base, top in source.CERTIFICATES}
    else:
        proofs = {k: v[-2:] for k, v in source.CERTIFICATES.items()}
    for witness in source.verify():
        pattern = witness.get('pattern') or witness['panels']
        yield (pattern, witness['lower_direction_lengths'],
               witness['upper_direction_lengths'], *proofs[pattern])


def xyz(point):
    return [float(ball(v)) for v in point]


def dissection(points, cycle, lengths, proof):
    """Replay exact unit tiles and match their boundary to this actual face."""
    p, q, z = points[cycle[0]]
    root = REAL(3).sqrt()

    def lift(coefficients):
        # 1, exp(i*pi/6), exp(i*pi/3), i form the certificate basis.
        a, b, c, d = coefficients
        return p + a + (b*root+c)/2, q + d + (c*root+b)/2, z

    corner = eleven.ORIGIN
    vertices = []
    for direction, size in enumerate(lengths):
        if size:
            vertices.append(lift(corner))
        for _ in range(size):
            corner = eleven.walk(corner, direction)
    assert vertices == [points[i] for i in cycle]
    polygons = []
    for start, direction, n in eleven.verify_tiling(lengths, proof):
        corner = start
        polygon = []
        for i in range(n):
            polygon.append(xyz(lift(corner)))
            corner = eleven.walk(corner, (direction + i*(12//n)) % 12)
        assert corner == start
        polygons.append(polygon)
    return polygons


def completions(points, faces, upper, source):
    yield points, faces
    if faces[-1][1] != (6,)*6:
        return
    # In a second band the three nonrectangles lose the same width s.
    # There are just two incidences for each phase, s strictly below or
    # equal to the shortest of the three widths. Use the census metrics.
    widths = [REAL(x) for x in upper if x]
    for phase in (0, 1):
        limit = REAL(min([x for x in upper if x][phase::2]))
        interior = REAL(1)/2 if source is eleven else limit/2
        for s in (interior, limit):
            extended, band = hex_band_at_length(points, faces[-1][0], widths, phase, s)
            yield extended, faces[:-1] + band


def signature(r):
    # The eleven-gon register predates the use of full map fingerprints.
    return (r['first_layer'], r['extra_band'], tuple(r.get('shrinking_rim_edges', ())),
            tuple(r.get('triangular_rim_edges', ())), r['vertices'], r['edges'],
            r['faces'], canonical_face(tuple(r['terminal_face_word'])))


def check_register(source, register, records):
    if source is eleven:
        def key(r):
            upper = r['upper']
            return signature(dict(first_layer=r['pattern'], extra_band=bool(upper),
                shrinking_rim_edges=[i for i,c in enumerate(upper) if c != 'R'],
                triangular_rim_edges=[i for i,c in enumerate(upper) if c == 'T'],
                vertices=len(r['vertices']), edges=sum(map(len, r['faces']))//2,
                faces=len(r['faces']), terminal_face_word=r['angles'][-1]))
        assert Counter(map(key, records)) == Counter(map(signature, register['types']))
    else:
        expected = {r['unmarked_map_sha256']: r['pattern'] for r in register['types']
                    if r.get('pattern') and not r.get('excluded_face_words_present')}
        assert {r['hash']: r['pattern'] for r in records} == expected


def slabs():
    """Return outward faces, matching angle labels, parameters and mixed-face tiles."""
    records, seen = [], set()
    with ctx.workprec(192):
        angles = {120//n: (-trig(n, True)[0], trig(n, True)[1]) for n in (3, 4, 6, 12)}
        for name, slug, source, count in PASSES:
            register = json.loads((OUT/f'parquet-{slug}-closures.json').read_text())
            seed = tuple(register.get('seed') or register['marked_face'])
            group = []
            # The octagon word begins on direction 11, then 1, 3, 5, 7, 9.
            sites = [i+1 for i in (octagon.ODD if source is octagon else range(0, 12, 2))]
            for pattern, lower, upper, base_proof, top_proof in sorted(certificates(source)):
                if source is octagon:
                    points, faces = octagon_model(pattern)
                else:
                    witness = dict(lower_direction_lengths=lower, upper_direction_lengths=upper)
                    points, faces = first_slab(witness, seed)
                assert canonical_face(faces[0][1]) == canonical_face(seed)
                assert ''.join('T' if len(faces[i][0]) == 3 else 'Z' for i in sites) == pattern
                tiles = {0: dissection(points, faces[0][0], lower, base_proof)}
                if len(set(faces[-1][1])) > 1:
                    tiles[13] = dissection(points, faces[-1][0], upper, top_proof)
                for pts, fs in completions(points, faces, upper, source):
                    code = verified_code(pts, fs, angles)
                    if code in seen:
                        continue
                    seen.add(code)
                    band = list(range(13, len(fs)-1))
                    panels = ''.join('R' if fs[i][1] == (4,)*4 else
                                     'T' if len(fs[i][0]) == 3 else 'Z' for i in band)
                    assert not panels or (pattern == 'TTTTTT' and panels.count('R') == 3)
                    # The seed walks counterclockwise as seen from above, so
                    # reverse it and propagate the outward orientation.
                    outward = oriented_faces([(fs[0][0][::-1], fs[0][1][::-1])] + fs[1:])
                    group.append({
                        'pass': name, 'pattern': pattern, 'upper': panels,
                        'shrinkingFaces': sites, 'upperFaces': band,
                        'vertices': list(map(xyz, pts)),
                        'faces': [v for v, _ in outward],
                        'angles': [list(w) for _, w in outward],
                        'tiles': tiles, 'hash': sha256(repr(code).encode()).hexdigest(),
                    })
            assert len(group) == count
            check_register(source, register, group)
            records.extend(group)
    assert len({(r['pass'], r['pattern'], r['upper']) for r in records}) == len(records) == 33
    return records


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Enable Python assertions')
    result = slabs()
    for name, _, _, _ in PASSES:
        rows = [r for r in result if r['pass'] == name]
        print(name, len(rows), [(r['pattern'], r['upper']) for r in rows])
