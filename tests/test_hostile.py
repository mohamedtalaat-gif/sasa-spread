"""
Files and options that are wrong in some way. Every one of them must end in a refusal with a code from the closed list, or in
a number that is right, and never in an exception or a repaired file.
"""
import json
import math
import os
import random
import unittest

import sasa_spread
from sasa_spread import exact, rules

from . import helpers as h
from . import synth

HOSTILE = os.path.join(h.FIX, 'hostile')


def read(path):
    with open(path, 'rb') as f:
        return f.read()


EXPECTED = json.loads(read(os.path.join(HOSTILE, 'expected.json')))


class TheFiles(unittest.TestCase):
    def test_there_are_at_least_twenty_hostile_files_and_the_list_is_complete(self):
        names = sorted(n for n in os.listdir(HOSTILE) if n != 'expected.json')
        self.assertGreaterEqual(len(names), 20)
        self.assertEqual(names, sorted(EXPECTED))

    def test_every_hostile_file_gives_what_the_list_says(self):
        for name, e in sorted(EXPECTED.items()):
            data = read(os.path.join(HOSTILE, name))
            r = sasa_spread.compute(data, **e['options'])
            self.assertEqual(r['verdict'], e['expect']['verdict'], name)
            if e['expect']['code'] is None:
                self.assertEqual(r['problems'], [], name)
                self.assertTrue(math.isfinite(r['result']['total']['mean']), name)
            else:
                self.assertEqual(r['problems'][0]['code'], e['expect']['code'], name)
                self.assertNotIn('result', r, name)

    def test_a_refused_report_has_one_problem_with_a_code_from_the_list_and_its_sentence(self):
        for name, e in EXPECTED.items():
            if e['expect']['verdict'] != 'refused':
                continue
            r = sasa_spread.compute(read(os.path.join(HOSTILE, name)), **e['options'])
            self.assertEqual(len(r['problems']), 1, name)
            p = r['problems'][0]
            self.assertIn(p['code'], rules.CODES)
            self.assertEqual(p['message'], rules.CODES[p['code']])

    def test_a_structure_that_the_reader_refuses_carries_the_report_of_the_reader(self):
        r = sasa_spread.compute(read(os.path.join(HOSTILE, 'refused_clash.pdb')))
        self.assertEqual(r['structure_report']['verdict'], 'refused')
        self.assertGreaterEqual(r['structure_report']['problem_count'], 1)

    def test_the_atoms_of_two_coincident_hydrogens_are_named_by_their_lines(self):
        r = sasa_spread.compute(read(os.path.join(HOSTILE, 'coincident_hydrogens.pdb')), hydrogens='keep')
        p = r['problems'][0]
        self.assertEqual((p['first'], p['second']), (3, 4))
        self.assertIs(p['lines'], True)

    def test_every_code_of_the_list_is_produced_by_some_input(self):
        seen = {e['expect']['code'] for e in EXPECTED.values()}
        seen |= {'bad-option', 'degenerate-geometry'}            # by the options below and by tests/test_exact_stress.py
        self.assertEqual(seen - {None}, set(rules.CODES))


class TheOptions(unittest.TestCase):
    DATA = h.fixture('valid/plain_01.pdb')

    def refused(self, option, **options):
        r = sasa_spread.compute(self.DATA, **options)
        self.assertEqual(r['verdict'], 'refused', options)
        self.assertEqual((r['problems'][0]['code'], r['problems'][0]['option']), ('bad-option', option), options)
        self.assertNotIn('result', r)

    def test_probe(self):
        for v in (-0.1, 5.1, float('nan'), float('inf'), '1.4', None, True):
            self.refused('probe', probe=v)

    def test_points(self):
        for v in (0, -1, 1999, 100001, 2000.0, '2000', None, True):
            self.refused('points', points=v)

    def test_rotations(self):
        for v in (0, 15, 257, 16.0, '16', None, True):
            self.refused('rotations', rotations=v)

    def test_seed(self):
        for v in (-1, 2 ** 63, 1.5, '1', None, True):
            self.refused('seed', seed=v)

    def test_model(self):
        for v in (0, -1, 2 ** 31, 1.0, '1', True):
            self.refused('model', model=v)

    def test_the_words(self):
        self.refused('method', method='fast')
        self.refused('altloc', altloc='all')
        self.refused('hydrogens', hydrogens='yes')
        self.refused('waters', waters=None)
        self.refused('groups', groups='molecule')
        self.refused('preview', preview='yes')
        self.refused('preview', preview=1)

    def test_radii_and_radius(self):
        self.refused('radii', radii=3)
        self.refused('radii', radii='bondi')
        self.refused('radius', radius='FE=2.0')
        self.refused('radius', radius=['FE=two'])
        self.refused('radius', radius=['FE=2.0', 'FE=2.1'])
        self.refused('radius', radius=[2.0])

    def test_a_text_for_the_radii_is_refused_for_what_it_is_and_not_for_its_letters(self):
        r = sasa_spread.compute(self.DATA, radius='FE=2.0')
        self.assertEqual(r['problems'][0]['reason'], 'a list of texts such as FE=2.0')
        r = sasa_spread.compute(self.DATA, radius=b'FE=2.0')
        self.assertEqual(r['problems'][0]['reason'], 'a list of texts such as FE=2.0')

    def test_limits(self):
        for v in ({'nope': 1}, {'max_atoms': 0}, {'max_atoms': True}, {'max_atoms': 1.5}, {'max_atoms': '5'}, {'max_groups': -2}):
            self.refused('limits', limits=v)

    def test_the_limits_of_the_reader(self):
        self.refused('structure_limits', structure_limits={'nope': 1})

    def test_a_probe_of_zero_and_of_five_are_accepted(self):
        for v in (0.0, 5.0, 0, 5):
            self.assertEqual(sasa_spread.compute(self.DATA, probe=v)['verdict'], 'computed')

    def test_a_text_is_not_a_structure_and_a_string_is_not_bytes(self):
        with self.assertRaises(TypeError):
            sasa_spread.compute('ATOM')
        with self.assertRaises(TypeError):
            sasa_spread.compute(None)

    def test_a_file_that_does_not_exist_raises_os_error_in_compute_file(self):
        with self.assertRaises(OSError):
            sasa_spread.compute_file(os.path.join(HOSTILE, 'there_is_no_such_file.pdb'))

    def test_compute_file_gives_the_report_of_the_bytes(self):
        path = os.path.join(h.FIX, 'valid', 'plain_01.pdb')
        a = sasa_spread.compute_file(path)
        b = sasa_spread.compute(read(path))
        self.assertEqual(a, b)


class Limits(unittest.TestCase):
    def test_a_selection_over_the_limit_is_refused_with_both_numbers(self):
        r = sasa_spread.compute(h.fixture('valid/plain_01.pdb'), limits={'max_atoms': 100})
        p = r['problems'][0]
        self.assertEqual((p['code'], p['atoms'], p['limit']), ('too-many-atoms', 134, 100))

    def test_a_run_that_needs_more_work_than_the_limit_is_refused_before_it_starts(self):
        r = sasa_spread.compute(h.fixture('valid/plain_03.pdb'), limits={'max_sampled_work': 1000})
        p = r['problems'][0]
        self.assertEqual((p['code'], p['limit']), ('too-much-work', 1000))
        self.assertGreater(p['work'], 1000)
        r = sasa_spread.compute(h.fixture('valid/plain_03.pdb'), method='exact', limits={'max_exact_work': 1000})
        self.assertEqual(r['problems'][0]['code'], 'too-much-work')

    def test_the_work_limit_is_exactly_the_work_the_run_needs(self):
        data = h.fixture('valid/plain_02.pdb')
        r, d = sasa_spread.analyze(data)
        work = sum(len(x) for x in d['neighbours']) * 2000 * 16
        self.assertEqual(sasa_spread.compute(data, limits={'max_sampled_work': work})['verdict'], 'computed')
        r = sasa_spread.compute(data, limits={'max_sampled_work': work - 1})
        self.assertEqual((r['verdict'], r['problems'][0]['work']), ('refused', work))
        r = sasa_spread.compute(data, method='exact')
        cubes = sum(len(x) ** 3 for x in d['neighbours'])
        self.assertEqual(sasa_spread.compute(data, method='exact', limits={'max_exact_work': cubes})['verdict'], 'computed')
        r = sasa_spread.compute(data, method='exact', limits={'max_exact_work': cubes - 1})
        self.assertEqual((r['verdict'], r['problems'][0]['work']), ('refused', cubes))

    def test_the_group_limit_is_exactly_the_number_of_groups(self):
        data = h.fixture('valid/plain_03.pdb')
        n = sasa_spread.compute(data, groups='residue', method='exact')['selection']['selected']
        groups = len(sasa_spread.compute(data, groups='residue', method='exact')['result']['groups']['items'])
        self.assertEqual(sasa_spread.compute(data, groups='residue', method='exact', limits={'max_groups': groups})['verdict'], 'computed')
        r = sasa_spread.compute(data, groups='residue', method='exact', limits={'max_groups': groups - 1})
        self.assertEqual(r['problems'][0]['code'], 'too-many-groups')
        self.assertGreater(n, groups)

    def test_too_many_groups_is_refused_and_says_which_kind(self):
        r = sasa_spread.compute(h.fixture('valid/plain_03.pdb'), groups='atom', limits={'max_groups': 50})
        self.assertEqual((r['problems'][0]['code'], r['problems'][0]['kind']), ('too-many-groups', 'atom'))

    def test_a_selection_exactly_at_the_limit_is_accepted(self):
        r = sasa_spread.compute(h.fixture('valid/plain_01.pdb'), limits={'max_atoms': 134})
        self.assertEqual(r['verdict'], 'computed')

    def test_a_configuration_that_the_exact_mode_cannot_treat_is_refused_and_not_guessed(self):
        saved = exact._MIN_MARGIN
        try:
            exact._MIN_MARGIN = 10.0
            r = sasa_spread.compute(h.fixture('valid/plain_01.pdb'), method='exact')
        finally:
            exact._MIN_MARGIN = saved
        self.assertEqual((r['verdict'], r['problems'][0]['code']), ('refused', 'degenerate-geometry'))
        self.assertNotIn('result', r)


class Mutations(unittest.TestCase):
    """Seeded damage to a valid file: bytes changed, lines dropped, swapped or doubled, the file cut short."""

    def mutate(self, data, rng):
        text = bytearray(data)
        kind = rng.randrange(7)
        if kind == 0:
            for _ in range(rng.randrange(1, 6)):
                text[rng.randrange(len(text))] = rng.randrange(256)
        elif kind == 1:
            del text[rng.randrange(len(text)):][:rng.randrange(1, 200)]
        elif kind == 2:
            return bytes(text[:rng.randrange(len(text))])
        else:
            lines = bytes(text).split(b'\n')
            i = rng.randrange(len(lines))
            if kind == 3:
                del lines[i]
            elif kind == 4:
                lines.insert(i, lines[rng.randrange(len(lines))])
            elif kind == 5:
                j = rng.randrange(len(lines))
                lines[i], lines[j] = lines[j], lines[i]
            else:
                lines[i] = lines[i][:rng.randrange(len(lines[i]) + 1)]
            return b'\n'.join(lines)
        return bytes(text)

    def test_four_hundred_damaged_files_never_raise_and_never_give_a_wrong_kind_of_answer(self):
        data = h.fixture('valid/ligand_01.pdb')
        rng = random.Random(20261223)
        counts = {'computed': 0, 'refused': 0}
        for n in range(400):
            damaged = self.mutate(data, rng)
            r = sasa_spread.compute(damaged, method='sampled', preview=True, points=50, rotations=1, radius=['FE=2.0'], groups='none')
            counts[r['verdict']] += 1
            if r['verdict'] == 'refused':
                self.assertEqual(len(r['problems']), 1, n)
                self.assertIn(r['problems'][0]['code'], rules.CODES, n)
                self.assertNotIn('result', r, n)
            else:
                total = r['result']['total']['mean']
                self.assertTrue(math.isfinite(total) and total >= 0, n)
                self.assertEqual(r['problems'], [], n)
        self.assertGreater(counts['refused'], 100)
        self.assertGreater(counts['computed'], 10)

    def test_a_damaged_file_that_still_reads_gives_an_area_that_is_possible(self):
        data = h.fixture('valid/plain_01.pdb')
        rng = random.Random(7)
        for n in range(60):
            damaged = self.mutate(data, rng)
            r = sasa_spread.compute(damaged, method='exact', groups='none')
            if r['verdict'] == 'computed':
                atoms = r['selection']['selected']
                self.assertLessEqual(r['result']['total']['value'], atoms * 4 * math.pi * 3.5 ** 2)

    def test_the_exact_mode_does_not_raise_on_damaged_files_either(self):
        data = h.fixture('valid/water_02.pdb')
        rng = random.Random(11)
        for n in range(80):
            r = sasa_spread.compute(self.mutate(data, rng), method='exact', groups='none', radius=['FE=2.0'])
            self.assertIn(r['verdict'], ('computed', 'refused'))


class StrangeButValid(unittest.TestCase):
    def test_atoms_far_apart_have_whole_spheres(self):
        r = sasa_spread.compute(read(os.path.join(HOSTILE, 'far_apart.pdb')), method='exact')
        self.assertAlmostEqual(r['result']['total']['value'] / (50 * 4 * math.pi * 3.1 ** 2), 1.0, delta=1e-9)

    def test_one_atom_has_the_area_of_its_sphere(self):
        r = sasa_spread.compute(read(os.path.join(HOSTILE, 'single_atom.pdb')), method='exact')
        self.assertAlmostEqual(r['result']['total']['value'] / (4 * math.pi * 3.1 ** 2), 1.0, delta=1e-7)       # the report keeps six decimals
        self.assertEqual(r['selection']['selected'], 1)

    def test_a_sphere_inside_a_sphere_leaves_the_outer_sphere_whole(self):
        r = sasa_spread.compute(read(os.path.join(HOSTILE, 'sphere_inside_sphere.pdb')), method='exact',
                                radius=['ALA:CB=5.0'], groups='atom')
        items = {i['id'].split(':')[-1]: i['value'] for i in r['result']['groups']['items']}
        self.assertEqual(items['CA'], 0.0)
        self.assertAlmostEqual(items['CB'] / (4 * math.pi * 6.4 ** 2), 1.0, delta=1e-9)


if __name__ == '__main__':
    unittest.main()
