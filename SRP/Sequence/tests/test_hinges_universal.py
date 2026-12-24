"""Check the hinge count independently by exhaustive edge marking on small maps."""

import json
import unittest
from itertools import combinations

from srp.maps import Map
from srp.swift.hinges import Surface


def classify(faces):
    return Surface(Map.read(json.dumps(faces).encode())).marking()


def capped_antiprism(n):
    faces = []
    for a in range(n):
        b = (a + 1) % n
        faces.extend(
            [
                [a, b, 2 * n],
                [a, b, n + a],
                [n + a, n + b, b],
                [n + a, n + b, 2 * n + 1],
            ]
        )
    return faces


def edges(faces):
    return {frozenset((a, b)) for f in faces for a, b in zip(f, f[1:] + f[:1])}


def sufficient(vertices, unknown):
    while unknown:
        before = len(unknown)
        for v in vertices:
            incident = {e for e in unknown if v in e}
            if len(incident) <= 3:
                unknown -= incident
        if len(unknown) == before:
            return False
    return True


class TestHinges(unittest.TestCase):
    def check_plan(self, faces, k):
        result = classify(faces)
        self.assertEqual(result["k"], k)
        vertices = {v for f in faces for v in f}
        self.assertCountEqual(result["order"], vertices)
        all_edges = edges(faces)
        seeds = set(map(frozenset, result["seeds"]))
        self.assertEqual(len(seeds), k)
        self.assertLessEqual(seeds, all_edges)
        unknown = all_edges - seeds
        for v in result["order"]:
            incident = {e for e in unknown if v in e}
            self.assertLessEqual(len(incident), 3)
            unknown -= incident
        self.assertFalse(unknown)
        for size in range(k):
            for subset in combinations(all_edges, size):
                self.assertFalse(sufficient(vertices, all_edges - set(subset)))

    def test_four_counts(self):
        tetrahedron = list(combinations(range(4), 3))
        octahedron = [[a, b, v] for a in range(4) for b in [(a + 1) % 4] for v in (4, 5)]
        self.check_plan(tetrahedron, 0)
        self.check_plan(octahedron, 1)
        self.check_plan(capped_antiprism(4), 2)
        self.check_plan(capped_antiprism(5), 3)

    def test_labels_and_orientation(self):
        faces = [[f"vertex {v}" for v in f] for f in capped_antiprism(4)]
        faces[0].reverse()
        self.check_plan(faces, 2)
        faces = [[7 - 13 * v for v in f] for f in faces_of_cube()]
        self.check_plan(faces, 0)

    def test_invalid_maps(self):
        faces = capped_antiprism(4)
        disjoint = faces + [[100 + v for v in f] for f in faces]
        for bad in (
            [],
            [[0, 1, 0]],
            faces[:-1],
            faces + faces[:1],
            disjoint,
            capped_antiprism(6),
        ):
            with self.subTest(size=len(bad)), self.assertRaises(ValueError):
                classify(bad)


def faces_of_cube():
    return [
        [0, 1, 2, 3],
        [4, 5, 6, 7],
        [0, 1, 5, 4],
        [1, 2, 6, 5],
        [2, 3, 7, 6],
        [3, 0, 4, 7],
    ]


if __name__ == "__main__":
    unittest.main()
