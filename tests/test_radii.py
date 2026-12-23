"""
The radius tables: what they hold, how they are hashed, how an override takes part, and that an atom without an entry is an
error and never gets a default.
"""
import copy
import unittest

import sasa_spread
from sasa_spread import radii
from sasa_spread.errors import Refusal
from sasa_spread.protor_data import PROTOR
from sasa_spread.report import canonical

from . import helpers as h
from . import synth

BONDI = {'H': 1.20, 'D': 1.20, 'C': 1.70, 'N': 1.55, 'O': 1.52, 'F': 1.47, 'P': 1.80, 'S': 1.80, 'CL': 1.75, 'BR': 1.85,
         'I': 1.98, 'NA': 2.27, 'MG': 1.73, 'K': 2.75, 'CA': 2.31, 'NI': 1.63, 'CU': 1.40, 'ZN': 1.39}
HASH = {
    'bondi-mantina': 'fc3a6a84253fbeb4145560c075ce0f50499337556344f3ceb55dd389f505de91',
    'protor': 'e1b9489c5ea2e445d4d9a8ec50bb62ca69139cd08a4589c7a4240a3d82ba6809',
}


def compute(name, **options):
    options.setdefault('groups', 'none')
    return sasa_spread.compute(h.fixture('valid/' + name), **options)


def one_atom(res, name, element, **options):
    atom = synth.Atom('HETATM', name, element, res, 'A', 1, [0.0, 0.0, 0.0])
    return sasa_spread.compute(synth.pdb_text([[atom]]).encode(), groups='none', method='exact', **options)


class TheTables(unittest.TestCase):
    def test_the_names_are_the_two_tables(self):
        self.assertEqual(sorted(radii.TABLES), ['bondi-mantina', 'protor'])

    def test_bondi_mantina_holds_these_radii_and_no_others(self):
        self.assertEqual(radii.BONDI_MANTINA, BONDI)

    def test_protor_covers_the_twenty_standard_residues_with_187_atoms_and_seven_values(self):
        self.assertEqual(len(PROTOR), 20)
        self.assertEqual(sum(len(v) for v in PROTOR.values()), 187)
        self.assertEqual(sorted({v for r in PROTOR.values() for v in r.values()}), [1.42, 1.46, 1.61, 1.64, 1.76, 1.77, 1.88])

    def test_protor_gives_the_published_class_of_some_atoms(self):
        self.assertEqual(PROTOR['ALA']['CA'], 1.88)
        self.assertEqual(PROTOR['ALA']['C'], 1.61)
        self.assertEqual(PROTOR['ALA']['N'], 1.64)
        self.assertEqual(PROTOR['ALA']['O'], 1.42)
        self.assertEqual(PROTOR['SER']['OG'], 1.46)
        self.assertEqual(PROTOR['CYS']['SG'], 1.77)
        self.assertEqual(PROTOR['PHE']['CZ'], 1.76)

    def test_every_table_has_a_version_and_a_source(self):
        for name, t in radii.TABLES.items():
            self.assertIsInstance(t['version'], int)
            self.assertGreater(len(t['source']), 20)

    def test_the_lookup_gives_the_radius_and_the_rule(self):
        t = radii.Table('protor')
        self.assertEqual(t.lookup('ALA', 'CA', 'C'), (1.88, 'typed'))
        self.assertEqual(t.lookup('LIG', 'C1', 'C'), (1.70, 'element'))
        self.assertIsNone(t.lookup('HEM', 'FE', 'FE'))

    def test_a_table_name_that_does_not_exist_is_refused(self):
        r = compute('plain_01.pdb', radii='amber')
        self.assertEqual((r['verdict'], r['problems'][0]['code'], r['problems'][0]['option']), ('refused', 'bad-option', 'radii'))


def restore(saved):
    """Put the contents of the tables back in the dictionaries that the package holds, not in new ones."""
    for name, t in radii.TABLES.items():
        t['element'].clear()
        t['element'].update(saved[name]['element'])
        for res in list(t['typed']):
            del t['typed'][res]
        for res, atoms in saved[name]['typed'].items():
            t['typed'][res] = dict(atoms)


class TheHash(unittest.TestCase):
    def test_an_override_that_is_not_a_plain_decimal_is_refused_and_never_raises(self):
        data = h.fixture('valid/plain_01.pdb')
        for text in ('FE=1.5.5', 'FE=2.', 'FE=.5', 'FE=1e1', 'FE=-1', 'FE= 2', 'FE=2,0', 'FE=2.12345', 'FE=100', 'FE=', '=2.0',
                     'FE2.0', 'XX=2.0', 'FEE=2.0', 'HEM:FE=1.5.5', 'HEM:=2.0', ':FE=2.0', 'HEMM:FE=2.0', 'FE=0x10', 'FE=\u0662'):
            r = sasa_spread.compute(data, radius=[text])
            self.assertEqual((r['verdict'], r['problems'][0]['code'], r['problems'][0]['option']), ('refused', 'bad-option', 'radius'), text)

    def test_an_override_with_one_or_four_decimals_or_none_is_accepted(self):
        data = h.fixture('valid/plain_01.pdb')
        for text in ('FE=2', 'FE=2.0', 'FE=2.1234', 'fe=2.0', 'HEM:FE=2.0', 'FE=0.5', 'FE=5.0', 'FE=5'):
            self.assertEqual(sasa_spread.compute(data, radius=[text], groups='none', rotations=16)['verdict'], 'computed', text)

    def test_the_hash_of_each_table_is_pinned(self):
        for name, want in HASH.items():
            self.assertEqual(radii.Table(name).sha256(), want, name)

    def test_the_report_carries_the_hash_of_the_table_it_used(self):
        r = compute('plain_01.pdb')
        self.assertEqual(r['radii']['sha256'], HASH['bondi-mantina'])
        self.assertEqual(r['provenance']['radii_sha256'], HASH['bondi-mantina'])
        self.assertEqual((r['radii']['table'], r['radii']['version']), ('bondi-mantina', 1))
        r = compute('plain_01.pdb', radii='protor')
        self.assertEqual(r['radii']['sha256'], HASH['protor'])

    def test_changing_the_table_changes_the_hash_and_the_output(self):
        a = compute('plain_01.pdb', method='exact')
        b = compute('plain_01.pdb', method='exact', radii='protor')
        self.assertNotEqual(a['radii']['sha256'], b['radii']['sha256'])
        self.assertNotEqual(a['result']['total']['value'], b['result']['total']['value'])
        self.assertNotEqual(canonical(a), canonical(b))

    def test_changing_one_radius_of_the_table_changes_its_hash(self):
        saved = copy.deepcopy(radii.TABLES)
        try:
            base = radii.Table('bondi-mantina').sha256()
            radii.TABLES['bondi-mantina']['element']['C'] = 1.71
            self.assertNotEqual(radii.Table('bondi-mantina').sha256(), base)
        finally:
            restore(saved)
        self.assertEqual(radii.Table('bondi-mantina').sha256(), HASH['bondi-mantina'])
        self.assertEqual(radii.BONDI_MANTINA, BONDI)

    def test_changing_the_table_changes_the_hash_of_the_rules_that_every_report_carries(self):
        from sasa_spread import report
        base = report.rules_sha256()
        saved = copy.deepcopy(radii.TABLES)
        try:
            radii.TABLES['protor']['typed']['ALA']['CA'] = 1.89
            self.assertNotEqual(report.rules_sha256(), base)
        finally:
            restore(saved)
        self.assertEqual(report.rules_sha256(), base)

    def test_an_override_becomes_part_of_the_hash_and_the_report(self):
        a = compute('ligand_04.pdb', radius=['FE=2.0'])
        b = compute('ligand_04.pdb', radius=['FE=2.04'])
        self.assertNotEqual(a['radii']['sha256'], b['radii']['sha256'])
        self.assertEqual(a['radii']['overrides'], {'FE': 2.0})
        self.assertEqual(b['radii']['overrides'], {'FE': 2.04})
        self.assertNotEqual(a['radii']['sha256'], HASH['bondi-mantina'])

    def test_the_order_of_the_overrides_does_not_change_the_hash(self):
        a = radii.Table('bondi-mantina', ['FE=2.0', 'MN=2.1', 'HEM:CHA=1.8']).sha256()
        b = radii.Table('bondi-mantina', ['HEM:CHA=1.8', 'MN=2.1', 'FE=2.0']).sha256()
        self.assertEqual(a, b)


class UnknownAtoms(unittest.TestCase):
    def test_iron_is_refused_without_a_radius_and_the_report_names_it(self):
        r = compute('ligand_04.pdb')
        self.assertEqual((r['verdict'], r['problems'][0]['code']), ('refused', 'no-radius'))
        self.assertEqual(r['problems'][0]['table'], 'bondi-mantina')
        self.assertTrue(any('FE' in e for e in r['problems'][0]['examples']))
        self.assertNotIn('result', r)

    def test_iron_is_refused_in_protor_too_and_there_is_no_default_radius(self):
        r = compute('ligand_04.pdb', radii='protor')
        self.assertEqual(r['problems'][0]['code'], 'no-radius')

    def test_an_element_that_is_not_in_the_table_is_refused_whatever_its_neighbours(self):
        for el, name in (('PT', 'PT'), ('SE', 'SE'), ('MN', 'MN'), ('CO', 'CO'), ('AU', 'AU')):
            r = one_atom('LIG', name, el)
            self.assertEqual((r['verdict'], r['problems'][0]['code']), ('refused', 'no-radius'), el)

    def test_an_override_for_the_element_lets_the_run_through(self):
        r = one_atom('HEM', 'FE', 'FE', radius=['FE=2.0'])
        self.assertEqual(r['verdict'], 'computed')
        self.assertAlmostEqual(r['result']['total']['value'], 4 * 3.141592653589793 * 3.4 ** 2, places=3)

    def test_an_override_for_the_residue_and_atom_lets_the_run_through_and_only_for_those(self):
        self.assertEqual(one_atom('HEM', 'FE', 'FE', radius=['HEM:FE=2.0'])['verdict'], 'computed')
        self.assertEqual(one_atom('XXX', 'FE', 'FE', radius=['HEM:FE=2.0'])['verdict'], 'refused')

    def test_the_other_atoms_of_a_refused_run_are_not_given_a_radius_either(self):
        r = compute('ligand_04.pdb')
        self.assertEqual(r['problems'][0]['atoms'], 1)

    def test_zinc_and_sodium_have_a_radius_and_the_hetero_atoms_are_counted_by_element(self):
        r = compute('metal_02.pdb')
        self.assertEqual(r['verdict'], 'computed')
        self.assertEqual(r['selection']['elements']['ZN'], 1)
        self.assertEqual(r['selection']['elements']['NA'], 1)

    def test_a_hydrogen_that_is_kept_has_the_radius_of_hydrogen(self):
        a = compute('hydrogen_01.pdb', method='exact', hydrogens='keep')
        self.assertEqual(a['verdict'], 'computed')
        self.assertEqual(a['radii']['assigned_by']['element'] + a['radii']['assigned_by']['typed'] + a['radii']['assigned_by']['override'],
                         a['selection']['selected'])

    def test_deuterium_takes_the_radius_of_hydrogen(self):
        self.assertEqual(radii.Table('bondi-mantina').lookup('LIG', 'D1', 'D'), (1.2, 'element'))


class Overrides(unittest.TestCase):
    def test_a_typed_override_beats_an_element_override_and_the_table(self):
        t = radii.Table('protor', ['C=1.5', 'ALA:CA=1.9'])
        self.assertEqual(t.lookup('ALA', 'CA', 'C'), (1.9, 'override'))
        self.assertEqual(t.lookup('ALA', 'CB', 'C'), (1.5, 'override'))
        self.assertEqual(t.lookup('GLY', 'CA', 'C'), (1.5, 'override'))

    def test_the_report_counts_the_atoms_by_the_rule_that_gave_the_radius(self):
        r = compute('ligand_04.pdb', radius=['FE=2.0'], radii='protor')
        a = r['radii']['assigned_by']
        self.assertEqual(a['override'], 1)
        self.assertGreater(a['typed'], 100)
        self.assertEqual(sum(a.values()), r['selection']['selected'])

    def test_the_forms_that_are_allowed(self):
        for text in ('FE=2.0', 'fe=2', 'FE=2.04', 'HEM:FE=2.0', 'hem:fe=2.0', 'ZN=0.5', 'ZN=5', 'LIG:C1=1.7123', "A:O5'=1.5"):
            radii.parse_override(text)

    def test_the_forms_that_are_not_allowed_are_refused_with_a_reason(self):
        for text in ('FE', 'FE=', '=2.0', 'FE=abc', 'FE=0.49', 'FE=5.01', 'FE=10', 'FE=-1', 'FE=nan', 'FE=inf', 'FE=2.00001',
                     'XX=1.5', 'HEM:=1.5', ':FE=1.5', 'HEMX:FE=1.5', 'HEM:FEFEF=1.5', 'FE=2,0', 'FE = 2.0', 'FE=1e0', '', 'FE=2.0=1'):
            with self.assertRaises(Refusal, msg=text) as c:
                radii.parse_override(text)
            self.assertEqual(c.exception.code, 'bad-option')

    def test_the_same_override_twice_is_refused(self):
        with self.assertRaises(Refusal):
            radii.Table('bondi-mantina', ['FE=2.0', 'FE=2.1'])

    def test_a_text_instead_of_a_list_is_refused_and_not_split_into_letters(self):
        r = compute('plain_01.pdb', radius='FE=2.0')
        self.assertEqual((r['verdict'], r['problems'][0]['option']), ('refused', 'radius'))

    def test_the_published_values_of_iron_give_different_areas(self):
        areas = {}
        for value in ('2.0', '2.04', '2.44'):
            areas[value] = compute('ligand_04.pdb', method='exact', radius=['FE=' + value])['result']['total']['value']
        self.assertEqual(len(set(areas.values())), 3)


if __name__ == '__main__':
    unittest.main()
