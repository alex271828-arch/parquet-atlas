"""Native/reference differential checks on generated face complexes.

When invoked as a script with one or more candidate JSONL paths, compare a
deterministic sample of fresh inputs and report native and Python Gram times.
"""
import itertools
import json
from pathlib import Path
import random
import sys
import time
import unittest
from unittest.mock import patch

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import standard


def prism(n, anti=False):
    faces = [list(range(n))[::-1], list(range(n, 2*n))]
    for i in range(n):
        j = (i+1) % n
        if anti:
            faces.extend([[i,j,n+i],[n+i,j,n+j]])
        else:
            faces.append([i,j,n+j,n+i])
    return faces


def coplanar():
    # Add a regular tetrahedron to one face of an octahedron. The outward
    # dihedral has three coplanar seams, all kept as prescribed edges.
    faces = [[0,2,6], [2,3,6], [3,0,6]]
    for i in range(2,6):
        j = 2+(i-1)%4
        if i!=2:
            faces.append([0,i,j])
        faces.append([1,j,i])
    return faces


def truncated_cube():
    # Opposite dots on a new edge extending toward an old neighbour
    # would have to be both cos(pi/3) and cos(pi/2).
    return [[3,2,1,0,8], [4,5,6,7], [9,0,1,5,4], [1,2,6,5],
            [2,3,7,6], [3,8,9,4,7], [8,0,9]]


def same(faces):
    a = standard.native_gram.check(faces)
    b = standard._gram_reference(faces)
    b.pop('seconds')
    if a != b:
        raise AssertionError((faces,a,b))
    return a


class StandardTests(unittest.TestCase):
    def test_native_all_sizes(self):
        self.assertTrue(standard.prewarm())
        randomizer = random.Random(4321)
        for n in range(3,12):
            for anti in (True,False):
                faces = prism(n,anti)
                labels = list(range(2*n))
                for _ in range(3):
                    randomizer.shuffle(labels)
                    faces = [[labels[v] for v in f[::-1]] for f in faces]
                    randomizer.shuffle(faces)
                    self.assertFalse(same(faces)['excluded'])

    def test_coplanar_seams(self):
        faces = coplanar()
        self.assertFalse(same(faces)['excluded'])
        self.assertFalse(standard.evaluate(faces)['excluded'])

    def test_closed_kernel_on_plane(self):
        # Test the kernel predicate in isolation. An oriented tetrahedral
        # complex flattened into z=0 forces z=0, with no positive margin.
        from standard_support.certificates import S
        from standard_support.star_kernel_filter import impossible_kernel
        faces = [[0,1,2],[0,3,1],[1,3,2],[2,3,0]]
        points = {i: ((x*S,x*S),(y*S,y*S),(0,0))
                  for i,(x,y) in enumerate(((0,0),(1,0),(0,1),(1,1)))}
        self.assertFalse(impossible_kernel(faces,points))

    def test_bad_numeric_proposal(self):
        import numpy as np
        for failure in (np.linalg.LinAlgError('no solution'), ArithmeticError('unresolved')):
            with patch('numpy.linalg.lstsq', side_effect=failure):
                result = standard._linear(prism(4))
                self.assertFalse(result['excluded'])
                self.assertFalse(result['filtering_complete'])

    def test_incompatible_pins(self):
        faces = truncated_cube()
        self.assertTrue(same(faces)['excluded'])
        names = [name for name, _ in standard.STAGES]
        self.assertTrue(standard.evaluate(faces, order=names)['excluded'])
        with self.assertRaises(ValueError):
            standard.evaluate(faces, order=names[1:])


if __name__=='__main__':
    if len(sys.argv)==1:
        unittest.main()
    else:
        if not standard.prewarm():
            raise RuntimeError('no native Gram engine')
        for path in sys.argv[1:]:
            with open(path) as f:
                data = [json.loads(line)['faces'] for line in itertools.islice(f,0,50000,11)]
            start = time.perf_counter()
            native = [standard.native_gram.check(row) for row in data]
            mid = time.perf_counter()
            py = [standard._gram_reference(row) for row in data]
            end = time.perf_counter()
            for row, a, b in zip(data, native, py):
                b.pop('seconds')
                if a != b:
                    raise AssertionError((row,a,b))
            print(path,len(native),'matched in',round(mid-start,4),'native vs',
                  round(end-mid,4),'Python seconds',flush=True)
