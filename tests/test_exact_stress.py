"""
The exact mode on configurations that are hard for an analytic method: lattices where three or more circles meet in one point
and where circles touch, atoms at the same direction, neighbours on both sides of an axis, one big sphere with very many small
ones, and spheres whose caps are nearly the whole sphere. The reference is the slicing integration of tests/helpers.py.
"""
import math
import unittest

import numpy as np

from sasa_spread import exact

from . import helpers as h


def lattice(kind, n, a, r):
    pts = []
    for i in range(n):
        for j in range(n):
            for k in range(n):
                if kind == 'sc':
                    pts.append((i * a, j * a, k * a, r))
                else:
                    for off in ((0, 0, 0), (0.5, 0.5, 0), (0.5, 0, 0.5), (0, 0.5, 0.5)):
                        pts.append(((i + off[0]) * a, (j + off[1]) * a, (k + off[2]) * a, r))
    return pts


class Lattices(unittest.TestCase):
    TOLERANCE = 5e-5            # of the sphere; the integration itself converges slowly where circles touch

    def check(self, spheres, indexes):
        report, d = h.areas_of(spheres, probe=0.0)
        c = [s[:3] for s in spheres]
        r = [s[3] for s in spheres]
        for i in indexes:
            ref = h.slice_area(c, r, i)
            self.assertLess(abs(ref - d['areas'][i, 0]) / (4 * math.pi * r[i] ** 2), self.TOLERANCE, (i, len(spheres)))
        return d

    def test_simple_cubic_lattice_with_circles_that_meet_in_fours(self):
        for radius in (1.6, 2.2, 2.4):
            self.check(lattice('sc', 3, 3.0, radius), (0, 13, 26))

    def test_face_centred_lattice_with_circles_that_meet_in_sixes(self):
        for radius in (1.6, 2.2, 2.6):
            self.check(lattice('fcc', 3, 4.2, radius), (0, 20, 100))

    def test_spheres_of_a_lattice_that_exactly_touch_keep_their_whole_area(self):
        d = self.check(lattice('sc', 2, 3.0, 1.5), (0, 7))
        self.assertAlmostEqual(d['areas'][0, 0] / (4 * math.pi * 2.25), 1.0, delta=1e-9)

    def test_symmetric_lattice_atoms_get_the_same_area_by_symmetry(self):
        d = self.check(lattice('sc', 3, 3.0, 2.2), (13,))
        corners = [0, 2, 6, 8, 18, 20, 24, 26]
        values = d['areas'][corners, 0]
        self.assertLess(float((values.max() - values.min()) / values.max()), 1e-9)


class Awkward(unittest.TestCase):
    def check(self, spheres, indexes=None, tolerance=5e-6, slices=100000):
        report, d = h.areas_of(spheres, probe=0.0)
        c = [s[:3] for s in spheres]
        r = [s[3] for s in spheres]
        for i in (indexes if indexes is not None else range(len(spheres))):
            ref = h.slice_area(c, r, i, slices=slices)
            self.assertLess(abs(ref - d['areas'][i, 0]) / (4 * math.pi * r[i] ** 2), tolerance, i)
        return d

    def test_neighbours_in_one_direction_at_different_distances_have_nested_caps(self):
        d = self.check([(0, 0, 0, 2.0), (2.5, 0, 0, 1.5), (3.2, 0, 0, 1.5), (3.9, 0, 0, 1.5)], (0,))
        self.assertGreater(d['areas'][0, 0], 0)

    def test_neighbours_on_a_ring_around_an_axis(self):
        ring = [(3.0 * math.cos(2 * math.pi * k / 6), 3.0 * math.sin(2 * math.pi * k / 6), 0.0, 1.8) for k in range(6)]
        self.check([(0, 0, 0, 2.0)] + [(round(x, 3), round(y, 3), z, r) for x, y, z, r in ring], (0,))

    def test_neighbours_on_both_poles_and_the_equator(self):
        arms = [(0, 0, 2.6), (0, 0, -2.6), (2.6, 0, 0), (-2.6, 0, 0), (0, 2.6, 0), (0, -2.6, 0), (1.84, 1.84, 0), (-1.84, 1.84, 0)]
        self.check([(0, 0, 0, 2.0)] + [x + (1.5,) for x in arms], (0,), slices=400000)

    def test_a_big_sphere_with_many_small_ones_on_it(self):
        rng = np.random.default_rng(3)
        spheres = [(0.0, 0.0, 0.0, 5.0)]
        while len(spheres) < 40:
            v = rng.normal(size=3)
            v = v / np.linalg.norm(v) * 5.2
            p = tuple(round(float(x), 3) for x in v)
            if all(math.dist(p, s[:3]) > 1.4 for s in spheres[1:]):
                spheres.append(p + (1.2,))
        self.check(spheres, (0,), tolerance=2e-5)

    def test_a_sphere_that_is_almost_entirely_covered(self):
        d = self.check([(0, 0, 0, 1.0), (0.65, 0, 0, 1.6)], (0, 1))
        self.assertGreater(d['areas'][0, 0], 0.0)
        self.assertAlmostEqual(d['areas'][0, 0], 2 * math.pi * (1 + (1 + 0.65 ** 2 - 1.6 ** 2) / (2 * 0.65)), places=9)

    def test_a_sphere_that_is_just_not_inside_another_and_one_that_is_just_inside(self):
        d = self.check([(0, 0, 0, 1.0), (0.55, 0, 0, 1.5)], (0, 1))
        self.assertGreater(d['areas'][0, 0], 0.0)
        report, d = h.areas_of([(0, 0, 0, 1.0), (0.5, 0, 0, 1.5)], probe=0.0)          # the two spheres touch from inside
        self.assertEqual(d['areas'][0, 0], 0.0)

    def test_four_spheres_at_the_corners_of_a_tetrahedron_with_overlapping_caps(self):
        s = 1.6
        corners = [(s, s, s), (s, -s, -s), (-s, s, -s), (-s, -s, s)]
        self.check([x + (2.4,) for x in corners], None, tolerance=5e-6)

    def test_many_random_spheres_around_one_in_the_middle(self):
        rng = np.random.default_rng(8)
        spheres = [(0.0, 0.0, 0.0, 2.0)]
        while len(spheres) < 30:
            p = tuple(round(float(x), 3) for x in rng.uniform(-4.5, 4.5, size=3))
            if all(math.dist(p, s[:3]) > 1.2 for s in spheres) and math.dist(p, (0, 0, 0)) > 1.5:
                spheres.append(p + (round(float(rng.uniform(1.0, 2.2)), 2),))
        self.check(spheres, (0, 1, 2, 3), tolerance=1e-5)


class Touching(unittest.TestCase):
    def test_a_sphere_that_touches_a_larger_one_from_inside_has_no_area_and_leaves_the_larger_whole(self):
        r, d = h.areas_of([(0.0, 0.0, 0.0, 2.0), (1.0, 0.0, 0.0, 1.0)], probe=0.0, method='exact')
        self.assertEqual(r['verdict'], 'computed')
        self.assertAlmostEqual(d['areas'][0, 0], 16.0 * math.pi, delta=1e-9)
        self.assertEqual(d['areas'][1, 0], 0.0)

    def test_the_exact_totals_and_groups_are_added_without_rounding_error(self):
        from sasa_spread import api
        areas = np.array([[1e16], [1.0], [-1e16], [2.0]])                  # a plain sum of these four is 2.0, the right sum is 3.0
        out = api._result('exact', areas, [('A', [0, 1, 2]), ('B', [3])], 'chain', 1, 2000, 6)
        self.assertEqual(out['total']['value'], 3.0)
        self.assertEqual([e['value'] for e in out['groups']['items']], [1.0, 2.0])


class Refusing(unittest.TestCase):
    def test_a_configuration_with_no_point_far_enough_from_every_circle_is_refused_with_its_code(self):
        saved = exact._MIN_MARGIN
        try:
            exact._MIN_MARGIN = 10.0
            report, d = h.areas_of_refused([(0, 0, 0, 2.0), (2.5, 0, 0, 1.5), (0, 2.5, 0, 1.5)])
        finally:
            exact._MIN_MARGIN = saved
        self.assertEqual((report['verdict'], report['problems'][0]['code']), ('refused', 'degenerate-geometry'))


if __name__ == '__main__':
    unittest.main()
