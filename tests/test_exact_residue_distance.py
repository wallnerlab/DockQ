import unittest

import numpy as np

from DockQ.operations import residue_distances


class ResidueDistanceTests(unittest.TestCase):
    def test_atom_order(self):
        first = np.array([[40, 0, 0], [0, 0, 0]], dtype=np.float32)
        second = np.array([[3, 0, 0]], dtype=np.float32)
        first_count, second_count = np.array([2]), np.array([1])

        for order in (first, first[::-1]):
            with self.subTest(order=order.tolist()):
                distances = residue_distances(order, second, first_count, second_count)
                self.assertEqual(np.asarray(distances)[0, 0], 9)
