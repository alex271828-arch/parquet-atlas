"""Compare checked native distance certificates with the original integer loop."""

import random
import unittest
from itertools import combinations
from unittest.mock import patch

from srp.filter import certificates as c


def faces():
    # A connected chain of polygons. The verifier needs no closed-map
    # hypothesis. Reversals exercise both orders of the off-diagonal entries.
    result = []
    start = 0
    for n in range(11, 2, -1):
        face = list(range(start, start + n))
        result.append(face[::-1] if n % 2 == 0 else face)
        start += n - 1
    return result


def certificate(fs, pair, seed=None):
    n = max(map(max, fs))
    rng = random.Random(seed)

    def weight():
        return 0 if seed is None else rng.randint(-(1 << 28), 1 << 28)

    return {
        "input_sha256": c.fingerprint(fs),
        "vertices": pair,
        "lambda": [weight() for f in fs for _ in combinations(f, 2)],
        "Y": [[weight() for _ in range(n)] for _ in c.affine_rows(fs)],
    }


def reference(fs, proof):
    with patch.object(c, "native_bound", return_value=None):
        return c.distance_bound(fs, proof)


class DistanceTests(unittest.TestCase):
    def compare(self, fs, proof, accepted):
        expected = reference(fs, proof)
        got = c.native_bound(fs, *proof["vertices"], proof["lambda"], proof["Y"])
        self.assertEqual(got, expected if accepted else None)
        with patch.object(c, "native_bound", wraps=c.native_bound) as native:
            self.assertEqual(c.distance_bound(fs, proof), expected)
            native.assert_called_once()

    def test_native_matches_integer_loop(self):
        self.assertIsNotNone(c.native())
        fs = faces()
        for seed, pair in enumerate(((0, 1), (0, 54), (4, 5), (21, 52))):
            with self.subTest(pair=pair):
                self.compare(fs, certificate(fs, pair, seed), True)

    def test_exact_and_signed(self):
        fs = faces()
        proof = certificate(fs, (0, 1))
        for coefficient in (0, c.T, -c.T, 1, -1, 1 << 52):
            proof["lambda"][0] = coefficient
            self.compare(fs, proof, True)
        proof["lambda"][0] = c.T
        self.assertEqual(c.distance_bound(fs, proof), (c.S, c.S))

    def test_fallback_on_overflow(self):
        fs = faces()
        proof = certificate(fs, (0, 1))
        # A single admissible term has residual cost (4+5)^2 * 2^122,
        # too large to store in signed 128 bits after hop weighting.
        k = list(combinations(fs[0], 2)).index((4, 5))
        for coefficient in (1 << 52, -(1 << 52), 1 << 53, 1 << 120):
            proof["lambda"][k] = coefficient
            self.compare(fs, proof, False)
        proof["lambda"][k] = 0
        proof["Y"][0][-1] = -(1 << 100)
        self.compare(fs, proof, False)

    def test_fallback_and_input_binding(self):
        fs = faces()
        proof = certificate(fs, (1, 4), 777)
        with patch.object(c, "native_bound", return_value=None):
            self.assertEqual(c.distance_bound(fs, proof), reference(fs, proof))
        with self.assertRaises(ValueError):
            c.distance_bound(fs[::-1], proof)


if __name__ == "__main__":
    unittest.main()
