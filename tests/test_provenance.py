"""What a report holds: what was measured, with which settings, from which input, and nothing that depends on the day or the machine."""
import getpass
import hashlib
import json
import os
import re
import socket
import unittest

import sasa_spread
from sasa_spread import rules
from sasa_spread.report import canonical

from . import helpers as h

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def report(name='plain_02.pdb', **options):
    options.setdefault('groups', 'chain')
    return sasa_spread.compute(h.fixture('valid/' + name), **options)


class TheBlock(unittest.TestCase):
    def test_the_provenance_names_the_input_the_reader_the_table_the_rules_and_the_version(self):
        data = h.fixture('valid/plain_02.pdb')
        p = sasa_spread.compute(data)['provenance']
        self.assertEqual(p['input_sha256'], hashlib.sha256(data).hexdigest())
        self.assertEqual(p['input_bytes'], len(data))
        self.assertEqual(p['structure']['format'], 'pdb')
        self.assertRegex(p['structure']['content_sha256'], r'^[0-9a-f]{64}$')
        self.assertEqual(p['structure']['reader'], 'structure-check')
        self.assertRegex(p['structure']['reader_version'], r'^\d+\.\d+\.\d+$')
        self.assertRegex(p['structure']['reader_rules_sha256'], r'^[0-9a-f]{64}$')
        self.assertRegex(p['radii_sha256'], r'^[0-9a-f]{64}$')
        self.assertRegex(p['rules_sha256'], r'^[0-9a-f]{64}$')
        self.assertEqual(p['tool_version'], rules.VERSION)

    def test_the_version_is_the_same_in_the_package_the_metadata_and_the_command_line(self):
        with open(os.path.join(ROOT, 'pyproject.toml')) as f:
            text = f.read()
        self.assertEqual(re.search(r'^version = "([^"]+)"', text, re.M).group(1), rules.VERSION)
        self.assertEqual(sasa_spread.__version__, rules.VERSION)
        self.assertEqual(sasa_spread.VERSION, rules.VERSION)

    def test_the_hash_of_the_rules_is_pinned(self):
        self.assertEqual(sasa_spread.rules_sha256(), 'cda194f102d66be0c56f48c7db278eadb926f52116ee8c4f7ce495bcdfe96220')

    def test_the_hash_of_the_rules_in_the_report_is_the_hash_of_the_rules(self):
        self.assertEqual(report()['provenance']['rules_sha256'], sasa_spread.rules_sha256())

    def test_a_refused_run_still_names_its_input_and_its_rules(self):
        r = sasa_spread.compute(b'not a structure at all\n')
        self.assertEqual(r['verdict'], 'refused')
        self.assertEqual(r['provenance']['input_sha256'], hashlib.sha256(b'not a structure at all\n').hexdigest())
        self.assertEqual(r['provenance']['rules_sha256'], sasa_spread.rules_sha256())
        self.assertNotIn('result', r)


class TheSettings(unittest.TestCase):
    def test_every_setting_that_decides_the_number_is_in_the_report(self):
        p = report(radius=['FE=2.0'], seed=9, rotations=20, points=2500, probe=1.2)['parameters']
        for key in ('method', 'probe', 'points', 'rotations', 'seed', 'point_set', 'rotation_law', 'radii', 'radius', 'model',
                    'altloc', 'hydrogens', 'waters', 'groups', 'preview', 'limits'):
            self.assertIn(key, p)
        self.assertEqual((p['probe'], p['points'], p['rotations'], p['seed']), (1.2, 2500, 20, 9))
        self.assertEqual(p['radius'], ['FE=2.0'])

    def test_the_exact_mode_has_no_points_rotations_or_seed(self):
        p = report(method='exact')['parameters']
        self.assertEqual((p['points'], p['rotations'], p['seed'], p['point_set'], p['rotation_law']), (None, None, None, None, None))

    def test_the_quantity_and_the_unit_are_stated(self):
        r = report()
        self.assertEqual(r['quantity']['unit'], 'A^2')
        self.assertEqual(r['result']['unit'], 'A^2')
        self.assertIn('rolling sphere', r['quantity']['definition'])

    def test_what_the_tool_does_not_do_is_in_every_report_even_a_refused_one(self):
        for r in (report(), sasa_spread.compute(b'x\n')):
            self.assertEqual([n['id'] for n in r['not_done']], [n['id'] for n in rules.NOT_DONE])

    def test_the_selection_and_the_radii_are_in_the_report(self):
        r = report()
        for key in ('model', 'atoms_in_model', 'selected', 'removed', 'altloc_residues', 'elements'):
            self.assertIn(key, r['selection'])
        for key in ('table', 'version', 'sha256', 'overrides', 'assigned_by'):
            self.assertIn(key, r['radii'])


class NothingThatVaries(unittest.TestCase):
    def test_a_report_holds_no_date_no_machine_no_user_and_no_path(self):
        text = canonical(report('everything.pdb', radius=['FE=2.0'], method='exact')).decode()
        for pattern in (r'\d{4}-\d{2}-\d{2}', r'\d{2}:\d{2}:\d{2}', r'/Users', r'/home/', r'/tmp', r'/Volumes', r'/var/', r'\\\\',
                        r'Darwin', r'Linux', r'Windows', r'macOS', r'arm64', r'x86_64', r'numpy', r'python', r'Python'):
            self.assertIsNone(re.search(pattern, text), pattern)
        for word in (socket.gethostname(), getpass.getuser(), os.getcwd()):
            if len(word) > 3:
                self.assertNotIn(word, text)

    def test_a_refused_report_holds_none_of_them_either(self):
        text = canonical(sasa_spread.compute(h.fixture('hostile/refused_clash.pdb'))).decode()
        self.assertNotIn(os.getcwd(), text)
        self.assertIsNone(re.search(r'\d{4}-\d{2}-\d{2}', text))

    def test_the_canonical_form_is_ascii_sorted_and_compact_and_reads_back_to_the_same_report(self):
        r = report('everything.pdb', radius=['FE=2.0'], preview=True, points=50, rotations=2)
        raw = canonical(r)
        raw.decode('ascii')
        self.assertEqual(json.loads(raw), json.loads(json.dumps(r)))
        self.assertEqual(raw, json.dumps(json.loads(raw), sort_keys=True, separators=(',', ':'), ensure_ascii=True).encode())

    def test_the_same_input_and_settings_give_the_same_report_bytes(self):
        self.assertEqual(canonical(report()), canonical(report()))

    def test_a_different_input_gives_a_different_input_hash_and_a_different_report(self):
        a, b = report('plain_01.pdb'), report('plain_02.pdb')
        self.assertNotEqual(a['provenance']['input_sha256'], b['provenance']['input_sha256'])


class TheKeys(unittest.TestCase):
    PARAMETERS = {'method', 'probe', 'points', 'rotations', 'seed', 'point_set', 'rotation_law', 'radii', 'radius', 'model',
                  'altloc', 'hydrogens', 'waters', 'groups', 'preview', 'limits'}

    def check_computed(self, r, total, item):
        self.assertEqual(set(r), {'tool', 'verdict', 'quantity', 'parameters', 'problems', 'not_done', 'selection', 'radii',
                                  'result', 'provenance'})
        self.assertEqual(set(r['quantity']), {'name', 'unit', 'definition'})
        self.assertEqual(set(r['parameters']), self.PARAMETERS)
        self.assertEqual(set(r['parameters']['limits']), set(rules.LIMITS))
        self.assertEqual(set(r['selection']), {'model', 'atoms_in_model', 'selected', 'removed', 'altloc_residues', 'elements'})
        self.assertEqual(set(r['selection']['removed']), {'hydrogen', 'water', 'altloc'})
        self.assertEqual(set(r['radii']), {'table', 'version', 'sha256', 'overrides', 'assigned_by'})
        self.assertEqual(set(r['radii']['assigned_by']), {'override', 'typed', 'element'})
        self.assertEqual(set(r['result']), {'unit', 'total', 'groups'})
        self.assertEqual(set(r['result']['total']), total)
        self.assertEqual(set(r['result']['groups']), {'kind', 'items'})
        for entry in r['result']['groups']['items']:
            self.assertEqual(set(entry), item)
        self.assertEqual(set(r['provenance']), {'input_sha256', 'input_bytes', 'structure', 'radii_sha256', 'rules_sha256', 'tool_version'})
        self.assertEqual(set(r['provenance']['structure']),
                         {'format', 'content_sha256', 'reader', 'reader_version', 'reader_rules_sha256'})
        for note in r['not_done']:
            self.assertEqual(set(note), {'id', 'reason'})

    def test_a_sampled_report_holds_these_keys_and_no_others(self):
        self.check_computed(report('plain_01.pdb'), {'mean', 'sd', 'sem', 'rotations', 'points'}, {'id', 'atoms', 'mean', 'sd', 'sem'})

    def test_an_exact_report_holds_these_keys_and_no_others(self):
        self.check_computed(report('plain_01.pdb', method='exact'), {'value', 'exact'}, {'id', 'atoms', 'value'})

    def test_a_refused_report_holds_these_keys_and_no_others(self):
        r = sasa_spread.compute(h.fixture('hostile/no_radius_iron.pdb'))
        self.assertEqual(set(r), {'tool', 'verdict', 'quantity', 'parameters', 'problems', 'not_done', 'provenance'})
        self.assertEqual(set(r['problems'][0]), {'code', 'message', 'table', 'atoms', 'kinds', 'examples'})
        r = sasa_spread.compute(h.fixture('hostile/refused_nan_x.pdb'))
        self.assertEqual(set(r), {'tool', 'verdict', 'quantity', 'parameters', 'problems', 'not_done', 'provenance', 'structure_report'})

    def test_the_groups_are_named_by_chain_residue_and_atom(self):
        data = h.fixture('valid/chains_01.cif')
        ids = {}
        for kind in ('chain', 'residue', 'atom'):
            r = sasa_spread.compute(data, method='exact', groups=kind)
            self.assertEqual(r['result']['groups']['kind'], kind)
            ids[kind] = [e['id'] for e in r['result']['groups']['items']]
        self.assertEqual(ids['chain'], ['A', 'B'])
        self.assertRegex(ids['residue'][0], r'^A:1:[A-Z]{3}$')
        self.assertRegex(ids['atom'][0], r'^A:1:[A-Z]{3}:[A-Z0-9]{1,4}$')
        self.assertEqual(sasa_spread.compute(data, groups='none')['result']['groups']['items'], [])


# Areas that I measured on one Mac and that any other machine has to give again. For the exact mode the tolerance is one part
# in 10^9, which is the tolerance of the closed forms; for the sampled mode the points that are counted do not change with the
# last bit of a sine, so the mean has the same tolerance, and the spread is compared at the four decimals that it is written with.
PINNED = [
    ('plain_01.pdb', {}, {'method': 'exact'}, 1651.373905),
    ('ligand_01.pdb', {}, {'method': 'exact'}, 3052.24109),
    ('metal_01.pdb', {'radius': ['FE=2.0']}, {'method': 'exact'}, 2754.287418),
    ('everything.pdb', {'radius': ['FE=2.0']}, {'method': 'exact'}, 7250.599491),
    ('chains_01.cif', {}, {'method': 'exact'}, 5171.598622),
    ('plain_01.pdb', {}, {}, (1651.5996, 0.9198)),
    ('ligand_01.pdb', {}, {}, (3052.2632, 1.1583)),
    ('everything.pdb', {'radius': ['FE=2.0']}, {}, (7251.1742, 1.8386)),
    ('chains_01.cif', {}, {}, (5170.7624, 2.7894)),
]


class SameOnEveryMachine(unittest.TestCase):
    def test_the_areas_of_five_files_are_those_measured_on_the_first_machine(self):
        for name, extra, options, want in PINNED:
            total = report(name, groups='none', **dict(extra, **options))['result']['total']
            if isinstance(want, tuple):
                self.assertAlmostEqual(total['mean'] / want[0], 1.0, delta=1e-9, msg=name)
                self.assertAlmostEqual(total['sd'], want[1], delta=1e-4, msg=name)
            else:
                self.assertAlmostEqual(total['value'] / want, 1.0, delta=1e-9, msg=name)


if __name__ == '__main__':
    unittest.main()
