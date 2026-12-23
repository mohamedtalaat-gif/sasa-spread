"""
The sampled mode: the point set, the rotations, the spread that is reported, the minimum numbers of points and rotations,
the preview marking, and the agreement with the exact mode in the units of the spread.
"""
import math
import os
import random
import unittest

import numpy as np

import sasa_spread
from sasa_spread import sampling
from sasa_spread.report import canonical

from . import helpers as h


# the fixtures of at most about 350 atoms: the statistics of the spread need many runs, and these are quick
SMALL = ['plain_01.pdb', 'plain_02.pdb', 'plain_03.pdb', 'plain_04.pdb', 'plain_05.pdb', 'ligand_01.pdb', 'ligand_04.pdb',
         'water_02.pdb', 'hydrogen_01.pdb', 'altloc_01.pdb', 'metal_01.pdb', 'metal_02.pdb', 'models_01.pdb', 'water_01.pdb']


def compute(name, **options):
    options.setdefault('radius', ['FE=2.0'])
    options.setdefault('groups', 'none')
    return sasa_spread.analyze(h.fixture('valid/' + name), **options)


class PointSet(unittest.TestCase):
    def test_the_points_are_on_the_unit_sphere(self):
        p = sampling.golden_points(2000)
        self.assertEqual(p.shape, (2000, 3))
        self.assertLess(float(abs(np.sqrt((p ** 2).sum(axis=1)) - 1).max()), 1e-14)

    def test_the_points_follow_the_golden_spiral_formula(self):
        p = sampling.golden_points(500)
        for i in (0, 1, 7, 250, 499):
            z = 1 - (2 * i + 1) / 500
            self.assertAlmostEqual(p[i, 2], z, places=14)
            phi = i * math.pi * (3 - math.sqrt(5))
            r = math.sqrt(1 - z * z)
            self.assertAlmostEqual(p[i, 0], r * math.cos(phi), places=12)
            self.assertAlmostEqual(p[i, 1], r * math.sin(phi), places=12)

    def test_the_points_are_spread_evenly(self):
        p = sampling.golden_points(2000)
        self.assertLess(float(abs(p.mean(axis=0)).max()), 1e-3)
        self.assertLess(float(abs(p.T @ p / 2000 - np.eye(3) / 3).max()), 1e-3)


class Rotations(unittest.TestCase):
    def test_every_matrix_is_a_proper_rotation(self):
        for m in sampling.rotations(3, 64):
            a = np.array(m)
            self.assertLess(float(abs(a @ a.T - np.eye(3)).max()), 1e-12)
            self.assertAlmostEqual(float(np.linalg.det(a)), 1.0, places=12)

    def test_the_same_seed_gives_the_same_matrices_and_another_seed_other_ones(self):
        self.assertEqual(sampling.rotations(5, 16), sampling.rotations(5, 16))
        self.assertNotEqual(sampling.rotations(5, 16), sampling.rotations(6, 16))

    def test_the_first_matrices_do_not_depend_on_how_many_are_asked_for(self):
        self.assertEqual(sampling.rotations(9, 32)[:16], sampling.rotations(9, 16))

    def test_the_rotations_turn_a_fixed_axis_to_every_direction_evenly(self):
        axes = np.array([np.array(m)[:, 2] for m in sampling.rotations(11, 256)])
        self.assertLess(float(abs(axes.mean(axis=0)).max()), 0.15)          # 1/sqrt(3 * 256) = 0.036 is the typical size
        self.assertLess(float(abs(axes.T @ axes / 256 - np.eye(3) / 3).max()), 0.1)

    def test_the_first_matrix_of_seed_one_is_this_one(self):
        want = [[-0.818188494553, -0.315252108922, -0.480815656153],
                [0.345219633848, -0.938114938405, 0.027636330193],
                [-0.459772761032, -0.143375277369, 0.876386066783]]
        got = sampling.rotations(1, 1)[0]
        for row_got, row_want in zip(got, want):
            for a, b in zip(row_got, row_want):
                self.assertAlmostEqual(a, b, places=9)

    def test_the_identity_is_the_identity(self):
        self.assertEqual(np.array(sampling.IDENTITY).tolist(), np.eye(3).tolist())


class CountsAgainstBruteForce(unittest.TestCase):
    def test_exposed_counts_equal_a_plain_loop_over_the_points_and_neighbours(self):
        spheres = h.random_spheres(5, 12)
        report, d = h.areas_of(spheres, probe=1.4, method='sampled', rotations=16, points=2000)
        mats = sampling.rotations(1, 2)
        pts = sampling.golden_points(300)
        xyz, radii, nb = d['xyz'], d['expanded'], d['neighbours']
        got = sampling.exposed_counts(xyz, radii, nb, mats, pts)
        for r, m in enumerate(mats):
            turned = pts @ np.array(m).T if False else np.array([[sum(m[a][b] * p[b] for b in range(3)) for a in range(3)] for p in pts])
            for i in range(len(radii)):
                count = 0
                for u in turned:
                    q = xyz[i] + radii[i] * u
                    if all(math.dist(q, xyz[j]) >= radii[j] for j in nb[i]):
                        count += 1
                self.assertAlmostEqual(count, got[i, r], delta=1, msg=(r, i))      # a point on a boundary may fall either way

    def test_the_area_of_an_atom_is_its_exposed_fraction_of_its_sphere(self):
        report, d = compute('plain_01.pdb')
        fractions = d['areas'] / (4 * math.pi * d['expanded'] ** 2)[:, None]
        self.assertTrue(((fractions >= 0) & (fractions <= 1)).all())
        self.assertTrue(np.allclose(fractions * 2000, np.round(fractions * 2000), atol=1e-6))


class TheSpread(unittest.TestCase):
    def test_the_standard_deviation_is_taken_over_the_rotations_with_n_minus_one(self):
        report, d = compute('plain_05.pdb', rotations=24)
        totals = [math.fsum(d['areas'][:, r]) for r in range(24)]
        t = report['result']['total']
        self.assertAlmostEqual(t['mean'], math.fsum(totals) / 24, places=3)
        self.assertAlmostEqual(t['sd'], float(np.std(totals, ddof=1)), places=3)
        self.assertAlmostEqual(t['sem'], t['sd'] / math.sqrt(24), places=3)
        self.assertEqual((t['rotations'], t['points']), (24, 2000))

    def test_a_group_has_its_own_spread_and_the_groups_add_up(self):
        report, d = compute('chains_01.pdb', groups='chain')
        items = report['result']['groups']['items']
        self.assertEqual(len(items), 2)
        self.assertAlmostEqual(sum(i['mean'] for i in items), report['result']['total']['mean'], places=2)
        self.assertEqual(sum(i['atoms'] for i in items), report['selection']['selected'])
        for item in items:
            self.assertGreater(item['sd'], 0.0)

    def test_every_atom_group_keeps_the_per_rotation_sums(self):
        report, d = compute('plain_02.pdb', groups='atom', rotations=16)
        items = report['result']['groups']['items']
        self.assertEqual(len(items), len(d['atoms']))
        for k in (0, 5, len(items) - 1):
            row = d['areas'][k]
            self.assertAlmostEqual(items[k]['mean'], float(row.mean()), places=3)
            self.assertAlmostEqual(items[k]['sd'], float(row.std(ddof=1)), places=3)

    def test_the_spread_shrinks_with_the_number_of_points(self):
        sd = []
        for points in (2000, 8000):
            report, d = compute('plain_02.pdb', points=points, rotations=24)
            sd.append(report['result']['total']['sd'])
        self.assertLess(sd[1], sd[0] * 0.75)          # the expected ratio is one half

    def test_a_different_seed_changes_the_mean_by_no_more_than_a_few_standard_errors(self):
        a = compute('plain_03.pdb', seed=1)[0]['result']['total']
        b = compute('plain_03.pdb', seed=2)[0]['result']['total']
        self.assertNotEqual(a['mean'], b['mean'])
        self.assertLess(abs(a['mean'] - b['mean']), 5 * math.hypot(a['sem'], b['sem']))


class AgainstTheExactMode(unittest.TestCase):
    def test_the_exact_area_lies_within_the_spread_of_the_sampled_one_for_every_fixture(self):
        zs = []
        for name in SMALL:
            exact = compute(name, method='exact')[0]['result']['total']['value']
            t = compute(name)[0]['result']['total']
            zs.append((exact - t['mean']) / t['sem'])
        self.assertGreaterEqual(len(zs), 12)
        self.assertLess(max(abs(z) for z in zs), 4.0)
        self.assertLess(abs(float(np.mean(zs))), 1.0)
        self.assertGreater(float(np.std(zs, ddof=1)), 0.4)           # the standard error is not wildly too wide either
        self.assertLess(float(np.std(zs, ddof=1)), 1.6)

    def test_many_rotations_bring_the_sampled_mean_to_the_exact_value(self):
        for name in ('plain_02.pdb', 'metal_01.pdb'):
            exact = compute(name, method='exact')[0]['result']['total']['value']
            t = compute(name, rotations=96, points=3000)[0]['result']['total']
            self.assertLess(abs(exact - t['mean']) / t['sem'], 4.0, name)
            self.assertLess(abs(exact - t['mean']) / exact, 2e-3, name)

    def test_the_per_atom_z_scores_of_one_structure_have_unit_scale(self):
        e = compute('plain_04.pdb', method='exact')[1]['areas'][:, 0]
        a = compute('plain_04.pdb', rotations=64, seed=7)[1]['areas']
        mean, sd = a.mean(axis=1), a.std(axis=1, ddof=1)
        ok = sd > 0
        z = (e[ok] - mean[ok]) / (sd[ok] / math.sqrt(64))
        self.assertLess(abs(float(z.mean())), 0.2)
        self.assertGreater(float(z.std()), 0.8)
        self.assertLess(float(z.std()), 1.3)
        self.assertLess(float(abs(z).max()), 5.5)


class MinimumsAndPreview(unittest.TestCase):
    def run_with(self, **options):
        return sasa_spread.compute(h.fixture('valid/plain_01.pdb'), groups='none', **options)

    def test_fewer_than_two_thousand_points_are_refused(self):
        r = self.run_with(points=1999)
        self.assertEqual((r['verdict'], r['problems'][0]['code'], r['problems'][0]['option']), ('refused', 'bad-option', 'points'))

    def test_fewer_than_sixteen_rotations_are_refused(self):
        r = self.run_with(rotations=15)
        self.assertEqual((r['verdict'], r['problems'][0]['option']), ('refused', 'rotations'))

    def test_the_minimum_itself_is_accepted_and_the_maximum_too(self):
        self.assertEqual(self.run_with(points=2000, rotations=16)['verdict'], 'computed')
        two, _ = h.spheres_pdb([(0, 0, 0, 1.7), (3.0, 0, 0, 1.7)])
        self.assertEqual(sasa_spread.compute(two, radius=_, points=100000, rotations=256)['verdict'], 'computed')
        self.assertEqual(sasa_spread.compute(two, radius=_, points=100001)['verdict'], 'refused')
        self.assertEqual(sasa_spread.compute(two, radius=_, rotations=257)['verdict'], 'refused')

    def test_preview_allows_fewer_and_the_report_says_preview(self):
        r = self.run_with(points=100, rotations=2, preview=True)
        self.assertEqual(r['verdict'], 'computed')
        self.assertIs(r['parameters']['preview'], True)
        self.assertEqual((r['result']['total']['points'], r['result']['total']['rotations']), (100, 2))

    def test_a_run_that_is_not_a_preview_says_so(self):
        self.assertIs(self.run_with()['parameters']['preview'], False)

    def test_two_rotations_have_a_spread(self):
        t = self.run_with(points=500, rotations=2, preview=True)['result']['total']
        self.assertGreater(t['sd'], 0.0)
        self.assertAlmostEqual(t['sem'], t['sd'] / math.sqrt(2), places=3)

    def test_one_rotation_has_no_spread_and_says_so_with_nulls(self):
        r = self.run_with(points=500, rotations=1, preview=True)
        t = r['result']['total']
        self.assertIsNone(t['sd'])
        self.assertIsNone(t['sem'])

    def test_the_default_is_at_least_two_thousand_points_and_sixteen_rotations(self):
        r = self.run_with()
        self.assertGreaterEqual(r['parameters']['points'], 2000)
        self.assertGreaterEqual(r['parameters']['rotations'], 16)
        self.assertEqual(r['parameters']['point_set'], 'golden-spiral')


class Summation(unittest.TestCase):
    def test_the_areas_of_a_group_are_added_without_rounding_error(self):
        from sasa_spread import api
        areas = np.array([[1e16, 3e16], [1.0, 2.0], [-1e16, -3e16], [0.5, 0.25]])       # a plain sum of the first column gives 0.5, not 1.5
        entry = api._sampled_entry(areas, [0, 1, 2, 3], 4)
        self.assertEqual(entry['mean'], 1.875)          # (1.5 + 2.25) / 2
        self.assertAlmostEqual(entry['sd'], math.sqrt(((1.5 - 1.875) ** 2 + (2.25 - 1.875) ** 2) / 1), places=4)

    def test_the_mean_over_the_rotations_is_added_without_rounding_error(self):
        from sasa_spread import api
        mean, sd, sem = api._stats([1e16, 1.0, -1e16])                      # a plain sum of the three is 0.0, the right sum is 1.0
        self.assertEqual(mean, 1.0 / 3.0)

    def test_the_total_does_not_depend_on_the_order_of_the_atoms_at_all(self):
        from sasa_spread import api
        rng = np.random.default_rng(1)
        areas = rng.uniform(0, 100, size=(400, 16)) * rng.choice([1.0, 1e-9, 1e9], size=(400, 1))
        base = api._sampled_entry(areas, list(range(400)), 4)
        for seed in range(5):
            order = list(np.random.default_rng(seed).permutation(400))
            self.assertEqual(api._sampled_entry(areas[order], list(range(400)), 4), base)


class Determinism(unittest.TestCase):
    def test_the_same_run_twice_gives_the_same_bytes(self):
        a = canonical(compute('plain_03.pdb')[0])
        b = canonical(compute('plain_03.pdb')[0])
        self.assertEqual(a, b)

    def test_the_seed_is_the_only_thing_that_makes_a_run_differ(self):
        a = canonical(compute('plain_03.pdb', seed=4)[0])
        b = canonical(compute('plain_03.pdb', seed=4)[0])
        c = canonical(compute('plain_03.pdb', seed=5)[0])
        self.assertEqual(a, b)
        self.assertNotEqual(a, c)

    def test_the_chunk_size_of_the_sampler_does_not_change_a_count(self):
        full = compute('plain_01.pdb')[1]['counts'].copy()
        old = sampling._CHUNK
        try:
            sampling._CHUNK = 5000
            small = compute('plain_01.pdb')[1]['counts']
        finally:
            sampling._CHUNK = old
        self.assertTrue((full == small).all())


if __name__ == '__main__':
    unittest.main()
