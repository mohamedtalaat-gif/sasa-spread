"""The fixture files are what scripts/make_fixtures.py writes, every valid one passes the strict reader, and the reference file belongs to them."""
import importlib.util
import os
import unittest

import structure_check

from . import fixture_list
from . import helpers as h

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def load_script():
    spec = importlib.util.spec_from_file_location('make_fixtures', os.path.join(ROOT, 'scripts', 'make_fixtures.py'))
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


class Valid(unittest.TestCase):
    def test_the_valid_files_on_disk_are_the_files_the_list_defines(self):
        want = sorted(fixture_list.filename(n, f) for n, (_, _, formats) in fixture_list.VALID.items() for f in formats)
        self.assertEqual(sorted(os.listdir(os.path.join(h.FIX, 'valid'))), want)

    def test_every_valid_file_is_what_the_generator_writes(self):
        for name, (_, _, formats) in fixture_list.VALID.items():
            for fmt in formats:
                self.assertEqual(h.fixture('valid/' + fixture_list.filename(name, fmt)), fixture_list.text(name, fmt).encode('ascii'),
                                 (name, fmt))

    def test_every_valid_file_passes_the_strict_reader(self):
        for name in sorted(os.listdir(os.path.join(h.FIX, 'valid'))):
            report = structure_check.check_bytes(h.fixture('valid/' + name))
            self.assertEqual(report['verdict'], 'valid', (name, report['problems'][:1]))

    def test_there_are_at_least_twenty_valid_structures_and_both_formats(self):
        names = os.listdir(os.path.join(h.FIX, 'valid'))
        self.assertGreaterEqual(len([n for n in names if n.endswith('.pdb')]), 20)
        self.assertGreaterEqual(len([n for n in names if n.endswith('.cif')]), 5)

    def test_the_fixtures_cover_what_the_selection_rules_act_on(self):
        names = set(os.listdir(os.path.join(h.FIX, 'valid')))
        for need in ('plain_01.pdb', 'water_01.pdb', 'hydrogen_01.pdb', 'altloc_01.pdb', 'models_01.pdb', 'chains_01.pdb',
                     'ligand_04.pdb', 'metal_01.pdb', 'everything.pdb'):
            self.assertIn(need, names)

    def test_the_sizes_run_from_about_a_hundred_atoms_to_about_a_thousand(self):
        sizes = [len(fixture_list.build(n)[0]) for n in ('plain_01', 'plain_10', 'everything')]
        self.assertLess(sizes[0], 200)
        self.assertGreater(sizes[1], 700)


class Hostile(unittest.TestCase):
    def test_the_hostile_files_on_disk_are_the_files_the_script_defines(self):
        cases = load_script().hostile()
        on_disk = sorted(n for n in os.listdir(os.path.join(h.FIX, 'hostile')) if n != 'expected.json')
        self.assertEqual(on_disk, sorted(cases))
        for name, (data, options, expect) in cases.items():
            self.assertEqual(h.fixture('hostile/' + name), data, name)

    def test_the_list_of_expectations_is_the_one_the_script_defines(self):
        import json
        cases = load_script().hostile()
        stored = json.loads(h.fixture('hostile/expected.json').decode())
        self.assertEqual(stored, {n: {'options': o, 'expect': e} for n, (_, o, e) in cases.items()})


class Reference(unittest.TestCase):
    def test_the_reference_file_belongs_to_the_fixtures_on_disk(self):
        import sasa_spread
        from sasa_spread.sampling import IDENTITY
        ref = h.reference()
        case = [c for c in ref['cases'] if c['file'] == 'everything.pdb' and c['radii'] == 'bondi-mantina' and c['points'] == 2000][0]
        r, d = sasa_spread.analyze(h.fixture('valid/everything.pdb'), radius=case['radius'], rotations=1, preview=True,
                                   _matrices=[IDENTITY], groups='none')
        self.assertEqual(len(d['atoms']), case['atoms'])


if __name__ == '__main__':
    unittest.main()
