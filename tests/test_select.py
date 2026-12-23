"""
The selection rules: model, hydrogens, waters and alternate locations. Each atom that a rule takes out is counted, under the
first rule that takes it, and an empty selection is refused.
"""
import unittest

import sasa_spread

from . import helpers as h
from . import synth


def compute(name, **options):
    options.setdefault('groups', 'none')
    options.setdefault('method', 'exact')
    options.setdefault('radius', ['FE=2.0'])
    return sasa_spread.compute(h.fixture('valid/' + name), **options)


def from_atoms(models, **options):
    options.setdefault('groups', 'none')
    options.setdefault('method', 'exact')
    return sasa_spread.compute(synth.pdb_text(models).encode(), **options)


class Hydrogens(unittest.TestCase):
    def test_hydrogens_are_removed_and_counted_by_default(self):
        r = compute('hydrogen_01.pdb')
        self.assertEqual(r['selection']['removed']['hydrogen'], 40)
        self.assertEqual(r['selection']['selected'], r['selection']['atoms_in_model'] - 40)
        self.assertNotIn('H', r['selection']['elements'])

    def test_hydrogens_can_be_kept(self):
        r = compute('hydrogen_01.pdb', hydrogens='keep')
        self.assertEqual(r['selection']['removed']['hydrogen'], 0)
        self.assertEqual(r['selection']['elements']['H'], 40)

    def test_keeping_hydrogens_changes_the_area(self):
        a = compute('hydrogen_01.pdb')['result']['total']['value']
        b = compute('hydrogen_01.pdb', hydrogens='keep')['result']['total']['value']
        self.assertNotEqual(a, b)

    def test_deuterium_counts_as_hydrogen(self):
        atoms = [synth.Atom('ATOM', 'N', 'N', 'ALA', 'A', 1, [0, 0, 0]), synth.Atom('ATOM', 'D1', 'D', 'ALA', 'A', 1, [0.9, 0, 0])]
        r = from_atoms([atoms])
        self.assertEqual((r['selection']['selected'], r['selection']['removed']['hydrogen']), (1, 1))


class Waters(unittest.TestCase):
    def test_waters_are_removed_and_counted_by_default(self):
        r = compute('water_01.pdb')
        self.assertEqual(r['selection']['removed']['water'], 25)

    def test_waters_can_be_kept_and_then_change_the_area(self):
        a = compute('water_01.pdb')
        b = compute('water_01.pdb', waters='keep')
        self.assertEqual(b['selection']['removed']['water'], 0)
        self.assertEqual(b['selection']['selected'], a['selection']['selected'] + 25)
        self.assertNotEqual(a['result']['total']['value'], b['result']['total']['value'])

    def test_every_water_name_is_taken_for_water(self):
        for name in ('HOH', 'WAT', 'H2O', 'DOD', 'SOL'):          # TIP3 has four characters and does not fit a PDB residue name
            atoms = [synth.Atom('ATOM', 'N', 'N', 'ALA', 'A', 1, [0, 0, 0]), synth.Atom('HETATM', 'O', 'O', name, 'A', 2, [5.0, 0, 0])]
            self.assertEqual(from_atoms([atoms])['selection']['removed']['water'], 1, name)

    def test_an_oxygen_of_another_residue_is_not_a_water(self):
        atoms = [synth.Atom('ATOM', 'N', 'N', 'ALA', 'A', 1, [0, 0, 0]), synth.Atom('HETATM', 'O1', 'O', 'LIG', 'A', 2, [5.0, 0, 0])]
        self.assertEqual(from_atoms([atoms])['selection']['removed']['water'], 0)


class AlternateLocations(unittest.TestCase):
    def test_the_first_listed_location_of_a_residue_is_kept_and_the_others_counted(self):
        r = compute('altloc_01.pdb')
        self.assertEqual(r['selection']['altloc_residues'], 8)
        self.assertEqual(r['selection']['removed']['altloc'], 8)
        self.assertEqual(r['selection']['selected'], r['selection']['atoms_in_model'] - 8)

    def test_the_letter_that_comes_first_in_the_file_is_kept_even_when_it_is_not_a(self):
        a = synth.Atom('ATOM', 'CB', 'C', 'ALA', 'A', 1, [0, 0, 0], alt='B', occ=0.5)
        b = synth.Atom('ATOM', 'CB', 'C', 'ALA', 'A', 1, [0, 1.5, 0], alt='A', occ=0.5)
        r = from_atoms([[a, b]], groups='atom')
        self.assertEqual(r['selection']['removed']['altloc'], 1)
        self.assertEqual(r['result']['groups']['items'][0]['atoms'], 1)

    def test_the_two_choices_of_a_file_give_the_same_area_for_both_orders_of_letters(self):
        a = synth.Atom('ATOM', 'CB', 'C', 'ALA', 'A', 1, [0, 0, 0], alt='A', occ=0.5)
        b = synth.Atom('ATOM', 'CB', 'C', 'ALA', 'A', 1, [0, 1.5, 0], alt='B', occ=0.5)
        n = synth.Atom('ATOM', 'N', 'N', 'ALA', 'A', 1, [3.0, 0, 0])
        first = from_atoms([[a, b, n]])['result']['total']['value']
        swapped = from_atoms([[b, a, n]])['result']['total']['value']
        self.assertEqual(first, from_atoms([[a, n]])['result']['total']['value'])
        self.assertEqual(swapped, from_atoms([[b, n]])['result']['total']['value'])

    def test_the_first_listed_location_of_the_residue_decides_for_every_atom_of_it(self):
        atoms = [synth.Atom('ATOM', 'N', 'N', 'SER', 'A', 1, [0, 0, 0]),
                 synth.Atom('ATOM', 'CB', 'C', 'SER', 'A', 1, [1.6, 0, 0], alt='A'),
                 synth.Atom('ATOM', 'CB', 'C', 'SER', 'A', 1, [1.6, 1.0, 0], alt='B'),
                 synth.Atom('ATOM', 'OG', 'O', 'SER', 'A', 1, [3.4, 0, 0], alt='B')]            # this atom has only the location B
        r = from_atoms([atoms], groups='atom')
        self.assertEqual(r['selection']['removed']['altloc'], 2)
        self.assertEqual([i['id'].split(':')[-1] for i in r['result']['groups']['items']], ['N', 'CB'])

    def test_the_option_refuse_refuses_a_file_that_has_alternate_locations(self):
        r = compute('altloc_01.pdb', altloc='refuse')
        self.assertEqual((r['verdict'], r['problems'][0]['code']), ('refused', 'altloc-present'))
        self.assertEqual(r['problems'][0]['residues'], 8)

    def test_the_option_refuse_accepts_a_file_that_has_none(self):
        self.assertEqual(compute('plain_01.pdb', altloc='refuse')['verdict'], 'computed')


class Models(unittest.TestCase):
    def test_the_first_model_is_used_by_default_and_reported(self):
        r = compute('models_01.pdb')
        self.assertEqual(r['selection']['model'], 1)

    def test_another_model_can_be_asked_for_and_gives_another_area(self):
        a = compute('models_01.pdb')
        b = compute('models_01.pdb', model=2)
        self.assertEqual(b['selection']['model'], 2)
        self.assertNotEqual(a['result']['total']['value'], b['result']['total']['value'])

    def test_a_model_that_is_not_in_the_file_is_refused_and_the_models_are_listed(self):
        r = compute('models_01.pdb', model=3)
        self.assertEqual((r['verdict'], r['problems'][0]['code']), ('refused', 'model-not-found'))
        self.assertEqual(r['problems'][0]['models'], [1, 2])

    def test_a_cif_file_gives_the_same_area_as_the_pdb_file_of_the_same_atoms(self):
        for name in ('ligand_01', 'water_01', 'altloc_01', 'chains_01', 'models_01', 'everything'):
            a = compute(name + '.pdb')['result']['total']['value']
            b = compute(name + '.cif')['result']['total']['value']
            self.assertAlmostEqual(a / b, 1.0, delta=1e-9, msg=name)


class EmptyAndOrder(unittest.TestCase):
    def test_a_structure_of_only_water_is_refused_and_the_count_says_what_was_removed(self):
        atoms = [synth.Atom('HETATM', 'O', 'O', 'HOH', 'A', i + 1, [3.0 * i, 0, 0]) for i in range(4)]
        r = from_atoms([atoms])
        self.assertEqual((r['verdict'], r['problems'][0]['code']), ('refused', 'empty-selection'))
        self.assertEqual(r['problems'][0]['removed']['water'], 4)

    def test_an_atom_is_counted_under_the_first_rule_that_takes_it(self):
        atoms = [synth.Atom('ATOM', 'N', 'N', 'ALA', 'A', 1, [0, 0, 0]),
                 synth.Atom('HETATM', 'H1', 'H', 'HOH', 'A', 2, [5.0, 0, 0], alt='A'),
                 synth.Atom('HETATM', 'H2', 'H', 'HOH', 'A', 2, [5.5, 0, 0], alt='B')]
        r = from_atoms([atoms])
        self.assertEqual(r['selection']['removed'], {'hydrogen': 2, 'water': 0, 'altloc': 0})

    def test_the_counts_add_up_for_every_fixture(self):
        import os
        for name in sorted(os.listdir(h.FIX + '/valid')):
            if not name.endswith('.pdb'):
                continue
            s = compute(name, method='sampled', preview=True, points=10, rotations=1)['selection']
            self.assertEqual(s['selected'] + sum(s['removed'].values()), s['atoms_in_model'], name)


if __name__ == '__main__':
    unittest.main()
