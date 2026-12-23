"""The neighbour search against a plain double loop, and its refusals."""
import math
import random
import unittest

import numpy as np

from sasa_spread.errors import Refusal
from sasa_spread.geometry import neighbours


def brute(xyz, radii):
    n = len(radii)
    out = []
    for i in range(n):
        out.append([j for j in range(n) if j != i and math.dist(xyz[i], xyz[j]) < radii[i] + radii[j]])
    return out


class AgainstTheDoubleLoop(unittest.TestCase):
    def check(self, seed, n, box):
        rng = random.Random(seed)
        xyz = np.array([[rng.uniform(0, box) for _ in range(3)] for _ in range(n)])
        radii = np.array([rng.uniform(1.0, 4.5) for _ in range(n)])
        got = neighbours(xyz, radii)
        want = brute(xyz, radii)
        for i in range(n):
            self.assertEqual(got[i].tolist(), want[i], (seed, i))

    def test_dense_cluster(self):
        self.check(1, 120, 12.0)

    def test_sparse_cluster(self):
        self.check(2, 120, 80.0)

    def test_a_cluster_that_is_flat_and_one_that_is_a_line(self):
        rng = random.Random(3)
        flat = [[1.2 * i + rng.uniform(-0.2, 0.2), 1.2 * j + rng.uniform(-0.2, 0.2), 0.0] for i in range(9) for j in range(9)]
        line = [[1.2 * i + rng.uniform(-0.2, 0.2), 0.0, 0.0] for i in range(80)]
        for points in (flat, line):
            xyz = np.array(points)
            radii = np.full(len(points), 2.5)
            got = neighbours(xyz, radii)
            self.assertEqual([g.tolist() for g in got], brute(xyz, radii))

    def test_negative_and_large_coordinates(self):
        rng = random.Random(4)
        xyz = np.array([[rng.uniform(-9000, -8980), rng.uniform(5000, 5020), rng.uniform(-3, 17)] for _ in range(60)])
        radii = np.full(60, 3.0)
        self.assertEqual([g.tolist() for g in neighbours(xyz, radii)], brute(xyz, radii))

    def test_one_atom_has_no_neighbours(self):
        got = neighbours(np.zeros((1, 3)), np.array([2.0]))
        self.assertEqual(len(got), 1)
        self.assertEqual(len(got[0]), 0)

    def test_spheres_that_only_touch_are_not_neighbours_and_slightly_overlapping_ones_are(self):
        radii = np.array([1.0, 1.0])
        self.assertEqual(len(neighbours(np.array([[0.0, 0, 0], [2.0, 0, 0]]), radii)[0]), 0)
        self.assertEqual(neighbours(np.array([[0.0, 0, 0], [1.999999, 0, 0]]), radii)[0].tolist(), [1])

    def test_the_lists_are_symmetric_and_sorted(self):
        rng = random.Random(5)
        xyz = np.array([[rng.uniform(0, 15) for _ in range(3)] for _ in range(100)])
        got = neighbours(xyz, np.full(100, 2.0))
        for i, row in enumerate(got):
            self.assertEqual(row.tolist(), sorted(row.tolist()))
            for j in row:
                self.assertIn(i, got[j].tolist())


class Refusals(unittest.TestCase):
    def test_two_atoms_at_the_same_place_are_refused(self):
        with self.assertRaises(Refusal) as c:
            neighbours(np.array([[0.0, 0, 0], [5.0, 0, 0], [5.0, 0, 0]]), np.full(3, 2.0))
        self.assertEqual(c.exception.code, 'atoms-coincide')
        self.assertEqual((c.exception.detail['first'], c.exception.detail['second']), (2, 3))

    def test_two_atoms_a_little_closer_than_a_tenth_of_an_angstrom_are_refused_and_a_little_farther_are_not(self):
        with self.assertRaises(Refusal):
            neighbours(np.array([[0.0, 0, 0], [0.0999, 0, 0]]), np.full(2, 2.0))
        self.assertEqual(len(neighbours(np.array([[0.0, 0, 0], [0.1001, 0, 0]]), np.full(2, 2.0))[0]), 1)


if __name__ == '__main__':
    unittest.main()
