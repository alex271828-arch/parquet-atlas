"""Cyclic adjacency and invariance under arbitrary face winding."""
import unittest

from vertex_configuration import _cyclic_word, vertex_configuration


class VertexConfigurationTests(unittest.TestCase):
    def test_cycles_up_to_rotation_and_reversal(self):
        def word(sizes):
            link = {}
            for i in range(len(sizes)):
                j = (i + 1) % len(sizes)
                link.setdefault(i, []).append((j, i, sizes[i]))
                link.setdefault(j, []).append((i, i, sizes[i]))
            return _cyclic_word(link)

        cycle = [3, 3, 4, 3, 5]
        self.assertEqual(word(cycle), word(cycle[2:] + cycle[:2]))
        self.assertEqual(word(cycle), word(cycle[::-1]))
        self.assertNotEqual(word(cycle), word([3, 3, 3, 4, 5]))

    def test_square_pyramid_counts_and_winding(self):
        faces = [[0,1,2,3],[0,1,4],[1,2,4],[2,3,4],[3,0,4]]
        config = vertex_configuration(faces, 5)
        self.assertEqual(config["formula"], "(3^4) + 4(3^2·4)")
        self.assertEqual(config, vertex_configuration([f if i%2 else f[::-1] for i,f in enumerate(faces)], 5))


if __name__ == "__main__":
    unittest.main()
