"""
The exact mode against an independent numerical integration (latitude circles, written in tests/helpers.py) for seeded random
clusters of spheres, and the integration against closed forms so that it can be trusted.
"""
import math
import unittest

from . import helpers as h

PROBE = 1.4
TOLERANCE = 2e-6          # of the area of the whole sphere; the integration with 20000 slices is measured to be within 2e-7


class ReferenceIntegration(unittest.TestCase):
    def test_it_gives_a_whole_sphere_when_nothing_touches_it(self):
        self.assertAlmostEqual(h.slice_area([(0, 0, 0), (20, 0, 0)], [2.0, 2.0], 0) / (4 * math.pi * 4.0), 1.0, delta=1e-12)

    def test_it_gives_the_cap_formula_for_two_spheres(self):
        want = h.two_spheres(3.1, 2.9, 3.0)
        self.assertAlmostEqual(h.slice_area([(0, 0, 0), (0, 3.0, 0)], [3.1, 2.9], 0) / want[0], 1.0, delta=1e-6)
        self.assertAlmostEqual(h.slice_area([(0, 0, 0), (1.5, 1.5, 1.5 * 2 ** 0.5)], [3.1, 2.9], 1) / h.two_spheres(2.9, 3.1, 3.0)[0], 1.0, delta=1e-6)

    def test_it_gives_zero_for_a_sphere_inside_another(self):
        self.assertEqual(h.slice_area([(0, 0, 0), (0.5, 0, 0)], [1.0, 3.0], 0), 0.0)


class ExactAgainstTheIntegration(unittest.TestCase):
    def check(self, seed, count, **cluster):
        spheres = h.random_spheres(seed, count, **cluster)
        report, d = h.areas_of(spheres, probe=PROBE)
        centres = [s[:3] for s in spheres]
        radii = [s[3] + PROBE for s in spheres]
        worst = 0.0
        for i in range(len(spheres)):
            ref = h.slice_area(centres, radii, i)
            worst = max(worst, abs(ref - d['areas'][i, 0]) / (4 * math.pi * radii[i] ** 2))
        self.assertLess(worst, TOLERANCE, (seed, count))

    def test_small_clusters(self):
        for seed in range(1, 7):
            self.check(seed, 6)

    def test_clusters_of_ten(self):
        for seed in range(11, 17):
            self.check(seed, 10)

    def test_dense_clusters_where_most_of_every_sphere_is_buried(self):
        for seed in range(21, 25):
            self.check(seed, 12, spread=3.0, apart=1.0)

    def test_loose_clusters_where_most_of_every_sphere_is_free(self):
        for seed in range(31, 35):
            self.check(seed, 8, spread=14.0, apart=0.9)

    def test_clusters_of_spheres_with_very_different_radii(self):
        for seed in range(41, 45):
            self.check(seed, 9, low=0.5, high=4.5)


if __name__ == '__main__':
    unittest.main()
