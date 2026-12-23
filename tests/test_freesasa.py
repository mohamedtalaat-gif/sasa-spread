"""
The sampled mode against FreeSASA, the Shrake and Rupley implementation of Mitternacht, whose areas for the fixtures are stored
in tests/reference/freesasa.json (made by scripts/make_reference_values.py; FreeSASA itself is not needed to run these tests).
Both are run on the same atoms and radii, with the same points, the same probe and no rotation of the point set, so that only
the area calculation is compared.
"""
import unittest

import sasa_spread
from sasa_spread.sampling import IDENTITY

from . import helpers as h

REFERENCE = h.reference()


_cache = {}


def run(case):
    key = (case['file'], case['radii'], case['probe'], case['points'])
    if key not in _cache:
        _cache[key] = _run(case)
    return _cache[key]


def _run(case):
    data = h.fixture('valid/' + case['file'])
    report, detail = sasa_spread.analyze(data, radius=case['radius'], radii=case['radii'], probe=case['probe'],
                                         points=case['points'], rotations=1, preview=True, groups='none', _matrices=[IDENTITY])
    assert report['verdict'] == 'computed', (case['file'], report['problems'])
    return report, detail


class Coverage(unittest.TestCase):
    def test_the_reference_names_its_program_and_version(self):
        self.assertEqual(REFERENCE['program'], 'FreeSASA')
        self.assertRegex(REFERENCE['version'], r'^\d+\.\d+\.\d+$')

    def test_at_least_twenty_structures_are_compared(self):
        files = {c['file'] for c in REFERENCE['cases']}
        self.assertGreaterEqual(len(files), 20)

    def test_every_fixture_has_a_case_with_the_default_settings(self):
        import os
        names = sorted(os.listdir(h.FIX + '/valid'))
        have = {c['file'] for c in REFERENCE['cases'] if c['radii'] == 'bondi-mantina' and c['points'] == 2000 and c['probe'] == 1.4}
        self.assertEqual(sorted(have), names)

    def test_other_table_probe_and_point_number_are_compared_too(self):
        settings = {(c['radii'], c['probe'], c['points']) for c in REFERENCE['cases']}
        self.assertIn(('protor', 1.4, 2000), settings)
        self.assertIn(('bondi-mantina', 1.0, 500), settings)

    def test_the_cases_cover_ligands_metals_waters_hydrogens_and_alternate_locations(self):
        files = {c['file'] for c in REFERENCE['cases']}
        for name in ('ligand_02.pdb', 'metal_01.pdb', 'metal_02.pdb', 'water_01.pdb', 'hydrogen_01.pdb', 'altloc_01.pdb', 'everything.pdb'):
            self.assertIn(name, files)


class AgainstFreeSASA(unittest.TestCase):
    def test_the_totals_agree_to_one_part_in_a_hundred_thousand(self):
        for case in REFERENCE['cases']:
            report, detail = run(case)
            mine = float(detail['areas'][:, 0].sum())
            self.assertLessEqual(abs(mine - case['total']) / case['total'], 1e-5, (case['file'], case['radii'], case['points']))

    def test_the_atom_counts_agree(self):
        for case in REFERENCE['cases']:
            report, detail = run(case)
            self.assertEqual(len(detail['atoms']), case['atoms'], case['file'])

    def test_the_area_of_every_atom_agrees(self):
        compared = 0
        for case in REFERENCE['cases']:
            if 'areas' not in case:
                continue
            report, detail = run(case)
            mine = detail['areas'][:, 0]
            self.assertEqual(len(mine), len(case['areas']))
            worst = max(abs(a - b) for a, b in zip(mine, case['areas']))
            self.assertLessEqual(worst, 2e-4, (case['file'], case['radii'], case['points']))       # the file keeps four decimals
            compared += len(mine)
        self.assertGreater(compared, 10000)

    def test_the_two_programs_differ_by_less_than_the_sampling_spread(self):
        # the spread of a sampled area is far larger than the difference to FreeSASA at one fixed point set
        case = [c for c in REFERENCE['cases'] if c['file'] == 'plain_10.pdb' and c['points'] == 2000 and c['radii'] == 'bondi-mantina'][0]
        data = h.fixture('valid/plain_10.pdb')
        rep = sasa_spread.compute(data, radius=case['radius'], groups='none')
        self.assertGreater(rep['result']['total']['sd'], 100 * abs(case['total'] - float(run(case)[1]['areas'][:, 0].sum())) + 1e-9)


if __name__ == '__main__':
    unittest.main()
