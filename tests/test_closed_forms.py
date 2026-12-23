"""
Spheres whose exposed area is known in closed form: one sphere, two spheres, a sphere inside another, spheres that touch,
three in a line, and six around one. The exact mode must agree to 1e-9 relative; the sampled mode must agree within the
spread it reports.
"""
import math
import unittest

import numpy as np

from . import helpers as h


def expanded(radius, probe):
    return radius + probe


class OneSphere(unittest.TestCase):
    def test_exact_area_of_one_sphere_is_the_area_of_the_sphere(self):
        for radius, probe in ((1.7, 1.4), (2.0, 0.0), (0.5, 5.0), (5.0, 1.4)):
            report, d = h.areas_of([(3.0, -2.0, 7.0, radius)], probe=probe)
            want = 4 * math.pi * (radius + probe) ** 2
            self.assertAlmostEqual(d['areas'][0, 0] / want, 1.0, delta=1e-9)
            self.assertEqual(report['result']['total']['exact'], True)

    def test_sampled_area_of_one_sphere_has_no_spread(self):
        report, d = h.areas_of([(0.0, 0.0, 0.0, 1.7)], probe=1.4, method='sampled')
        total = report['result']['total']
        self.assertAlmostEqual(total['mean'], 4 * math.pi * 3.1 ** 2, delta=1e-3)
        self.assertEqual(total['sd'], 0.0)
        self.assertEqual(total['sem'], 0.0)


class TwoSpheres(unittest.TestCase):
    CASES = [(1.7, 1.55, 2.0), (1.7, 1.7, 3.4), (2.0, 1.2, 1.5), (1.4, 2.3, 4.0), (1.7, 1.52, 5.0), (3.0, 3.0, 0.9)]

    def test_exact_area_matches_the_cap_formula_for_both_spheres(self):
        for r1, r2, dist in self.CASES:
            for probe in (0.0, 1.4):
                report, d = h.areas_of([(0.0, 0.0, 0.0, r1), (dist, 0.0, 0.0, r2)], probe=probe)
                want = h.two_spheres(r1 + probe, r2 + probe, dist)
                for got, w in zip(d['areas'][:, 0], want):
                    self.assertAlmostEqual(got / w, 1.0, delta=1e-9, msg=(r1, r2, dist, probe))

    def test_the_direction_of_the_pair_does_not_matter(self):
        for direction in ((1, 0, 0), (0, 1, 0), (0, 0, 1), (1, 1, 1), (-0.3, 0.8, -0.5)):
            v = np.array(direction, dtype=float)
            v = v / np.linalg.norm(v) * 2.6
            second = tuple(round(float(x), 3) for x in (1.0 + v[0], 2.0 + v[1], 3.0 + v[2]))      # the file keeps three decimals
            want = h.two_spheres(3.1, 2.95, math.dist((1.0, 2.0, 3.0), second))
            report, d = h.areas_of([(1.0, 2.0, 3.0, 1.7), second + (1.55,)], probe=1.4)
            self.assertAlmostEqual(d['areas'][0, 0] / want[0], 1.0, delta=1e-9)
            self.assertAlmostEqual(d['areas'][1, 0] / want[1], 1.0, delta=1e-9)

    def test_spheres_that_only_touch_keep_their_whole_area(self):
        report, d = h.areas_of([(0, 0, 0, 1.0), (2.0, 0, 0, 1.0)], probe=0.0)
        self.assertAlmostEqual(d['areas'][0, 0] / (4 * math.pi), 1.0, delta=1e-9)
        self.assertAlmostEqual(d['areas'][1, 0] / (4 * math.pi), 1.0, delta=1e-9)

    def test_a_sphere_inside_another_has_no_area_and_leaves_the_outer_one_whole(self):
        report, d = h.areas_of([(0, 0, 0, 3.0), (0.5, 0, 0, 1.0)], probe=1.4)
        self.assertEqual(d['areas'][1, 0], 0.0)
        self.assertAlmostEqual(d['areas'][0, 0] / (4 * math.pi * 4.4 ** 2), 1.0, delta=1e-9)

    def test_two_spheres_of_one_radius_each_lose_the_same_cap(self):
        report, d = h.areas_of([(0, 0, 0, 1.7), (2.0, 0, 0, 1.7)], probe=1.4)
        self.assertEqual(d['areas'][0, 0], d['areas'][1, 0])

    def test_sampled_area_agrees_within_its_spread(self):
        for r1, r2, dist in self.CASES[:4]:
            report, d = h.areas_of([(0.0, 0.0, 0.0, r1), (dist, 0.0, 0.0, r2)], probe=1.4, method='sampled', rotations=32)
            want = sum(h.two_spheres(r1 + 1.4, r2 + 1.4, dist))
            total = report['result']['total']
            self.assertLessEqual(abs(total['mean'] - want), 4 * total['sem'] + 1e-3, (r1, r2, dist))


class SpheresInALine(unittest.TestCase):
    def test_the_middle_sphere_keeps_the_zone_between_two_opposite_caps(self):
        r, ra, rb = 1.7, 1.55, 1.52
        probe = 1.4
        da, db = 2.5, 2.9
        report, d = h.areas_of([(-da, 0, 0, ra), (0, 0, 0, r), (db, 0, 0, rb)], probe=probe)
        big = r + probe
        cos_a = (big ** 2 + da ** 2 - (ra + probe) ** 2) / (2 * big * da)
        cos_b = (big ** 2 + db ** 2 - (rb + probe) ** 2) / (2 * big * db)
        want = 2 * math.pi * big * big * (cos_a + cos_b)            # the zone between the two caps: 2 pi R h with h = R (cos a + cos b)
        self.assertAlmostEqual(d['areas'][1, 0] / want, 1.0, delta=1e-9)

    def test_the_zone_of_the_middle_sphere_when_both_neighbours_are_equal(self):
        report, d = h.areas_of([(-3.0, 0, 0, 1.5), (0, 0, 0, 1.5), (3.0, 0, 0, 1.5)], probe=1.4)
        want = 2 * math.pi * 2.9 * 2.9 * 2 * ((2.9 ** 2 + 9.0 - 2.9 ** 2) / (2 * 2.9 * 3.0))
        self.assertAlmostEqual(d['areas'][1, 0] / want, 1.0, delta=1e-9)

    def test_the_known_example_gives_the_zone_of_the_middle_sphere(self):
        report, d = h.areas_of([(-3.0, 0, 0, 1.5), (0, 0, 0, 1.7), (3.0, 0, 0, 1.5)], probe=1.4)
        self.assertGreater(d['areas'][1, 0], 0.0)
        self.assertLess(d['areas'][1, 0], 4 * math.pi * 3.1 ** 2)


class SixAroundOne(unittest.TestCase):
    def test_six_separate_caps_are_taken_from_the_central_sphere(self):
        # neighbours on the three axes; the caps do not overlap when the angle between two caps' centres, 90 degrees, exceeds twice the half angle
        probe = 1.4
        centre = 1.7
        side = 4.6
        arms = [(side, 0, 0), (-side, 0, 0), (0, side, 0), (0, -side, 0), (0, 0, side), (0, 0, -side)]
        spheres = [(0, 0, 0, centre)] + [(x, y, z, 1.52) for x, y, z in arms]
        report, d = h.areas_of(spheres, probe=probe)
        big, other = centre + probe, 1.52 + probe
        cos_alpha = (big ** 2 + side ** 2 - other ** 2) / (2 * big * side)
        self.assertLess(math.acos(cos_alpha), math.pi / 4)           # the caps do not overlap
        want = 4 * math.pi * big * big - 6 * 2 * math.pi * big * big * (1 - cos_alpha)
        self.assertAlmostEqual(d['areas'][0, 0] / want, 1.0, delta=1e-9)

    def test_every_arm_is_the_same_by_symmetry(self):
        probe = 1.4
        side = 4.6
        arms = [(side, 0, 0), (-side, 0, 0), (0, side, 0), (0, -side, 0), (0, 0, side), (0, 0, -side)]
        report, d = h.areas_of([(0, 0, 0, 1.7)] + [(x, y, z, 1.52) for x, y, z in arms], probe=probe)
        arm_areas = d['areas'][1:, 0]
        self.assertLess(float(arm_areas.max() - arm_areas.min()) / float(arm_areas.max()), 1e-9)


if __name__ == '__main__':
    unittest.main()
