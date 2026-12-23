"""What the README states as a number, a list, a hash or an example is what the code and the files hold."""
import importlib.util
import io
import json
import os
import re
import shlex
import subprocess
import sys
import unittest

from sasa_spread import cli, radii, rules
from sasa_spread.protor_data import PROTOR

from . import helpers as h

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def readme():
    with open(os.path.join(ROOT, 'README.md'), encoding='utf-8') as f:
        return f.read()


def script(name):
    spec = importlib.util.spec_from_file_location(name, os.path.join(ROOT, 'scripts', name + '.py'))
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


class Tables(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.text = readme()

    def test_the_table_of_codes_is_the_table_of_the_code(self):
        rows = re.findall(r'^\| `([a-z-]+)` \| (.+) \|$', self.text, re.M)
        found = {code: sentence for code, sentence in rows if code in rules.CODES}
        self.assertEqual(found, rules.CODES)

    def test_the_number_of_codes_is_named_correctly(self):
        self.assertIn('Eleven codes', self.text)
        self.assertEqual(len(rules.CODES), 11)

    def test_the_table_of_options_is_the_options_of_the_command(self):
        rows = re.findall(r'^\| (`--[^|]+?) \| ', self.text, re.M)
        named = set()
        for row in rows:
            named.update(re.findall(r'`(--[a-z-]+)', row))
        parser = cli._parser()
        real = {o for a in parser._actions for o in a.option_strings if o.startswith('--') and o not in ('--help',)}
        self.assertEqual(named, real)

    def test_the_defaults_and_the_bounds_in_the_table_of_options_are_the_rules(self):
        d, b = rules.DEFAULTS, rules.BOUNDS
        for text in ('probe radius in Angstrom, 0 to 5 (default %s)' % d['probe'],
                     'points on each sphere, %d to %d (default %d)' % (b['points'] + (d['points'],)),
                     'rotations of the point set, %d to %d (default %d)' % (b['rotations'] + (d['rotations'],)),
                     'seed of the rotations (default %d)' % d['seed'],
                     '0.5 to 5 Angstrom with at most four decimals',
                     'refuse a selection with more atoms than N (default %d)' % rules.LIMITS['max_atoms']):
            self.assertIn(text, self.text)
        self.assertEqual(b['probe'], (0.0, 5.0))
        self.assertEqual(b['radius'], (0.5, 5.0))
        self.assertIn('(default `chain`)', self.text)
        self.assertEqual(d['groups'], 'chain')
        self.assertEqual(d['radii'], 'bondi-mantina')
        self.assertEqual(d['method'], 'sampled')

    def test_the_limits_are_the_limits(self):
        lim = rules.LIMITS
        self.assertIn('The limits are %d atoms, %d groups, and work of 2e11 for the sampled mode' % (lim['max_atoms'], lim['max_groups']), self.text)
        self.assertEqual(lim['max_sampled_work'], 2 * 10 ** 11)
        self.assertIn('4e10 for the exact mode', self.text)
        self.assertEqual(lim['max_exact_work'], 4 * 10 ** 10)
        self.assertIn('refuses a selection of more than %d atoms' % lim['max_atoms'], self.text)

    def test_the_names_of_the_waters_and_the_distance_are_the_rules(self):
        names = rules.WATERS
        self.assertIn('(residue names %s and %s;' % (', '.join(names[:-1]), names[-1]), self.text)
        self.assertEqual(rules.MIN_DISTANCE, 0.1)
        self.assertIn('closer than 0.1 Angstrom are refused (`atoms-coincide`)', self.text)

    def test_the_count_of_what_the_tool_does_not_do(self):
        self.assertEqual(len(rules.NOT_DONE), 5)
        for word in ('occupancy', 'hydrogen', 'symmetry', 'solvent', 'solvent-excluded'):
            self.assertIn(word, self.text)


class Radii(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.text = readme()

    def test_each_table_has_its_version_and_its_hash_in_the_readme(self):
        for name in ('bondi-mantina', 'protor'):
            table = radii.Table(name)
            self.assertIn('| `%s` | %d | `%s` |' % (name, table.version, table.sha256()), self.text)

    def test_the_element_radii_of_the_readme_are_the_radii_of_the_code(self):
        m = re.search(r'one radius for each of (\d+) elements, in Angstrom: (.+?)\. The values', self.text)
        self.assertEqual(int(m.group(1)), len(radii.BONDI_MANTINA))
        found = {}
        for symbol, value in re.findall(r'([A-Z][a-z]?) (\d\.\d\d)', m.group(2)):
            found[symbol.upper()] = float(value)
        self.assertEqual(found, radii.BONDI_MANTINA)

    def test_the_protor_numbers_are_those_of_the_table(self):
        entries = sum(len(atoms) for atoms in PROTOR.values())
        self.assertIn('(%d entries, seven different values from 1.42 to 1.88 Angstrom)' % entries, self.text)
        values = {v for atoms in PROTOR.values() for v in atoms.values()}
        self.assertEqual((len(values), min(values), max(values)), (7, 1.42, 1.88))
        self.assertIn('the 20 standard residues', self.text)
        self.assertEqual(len(PROTOR), 20)

    def test_the_three_hashes_of_the_iron_example_are_those_of_the_tables(self):
        for value, shown in (('2.0', '1415474e3623'), ('2.04', '40c7bee208eb'), ('2.44', '9b5caa978496')):
            self.assertEqual(radii.Table('bondi-mantina', ['FE=' + value]).sha256()[:12], shown)
            self.assertIn('`%s` for %s' % (shown, value), self.text)


class Examples(unittest.TestCase):
    """Every command of the README is run, and the lines under it are what it prints."""

    @classmethod
    def setUpClass(cls):
        cls.text = readme()
        cls.pairs = re.findall(r'```bash\n(python -m sasa_spread [^\n]+)\n```\n\n```\n(.*?)\n```', cls.text, re.S)

    def test_there_are_four_examples(self):
        self.assertEqual(len(self.pairs), 4)

    def test_the_output_of_each_example_is_what_the_command_prints(self):
        for command, shown in self.pairs:
            argv = shlex.split(command.split('#')[0])[3:]
            env = dict(os.environ)
            env['PYTHONPATH'] = os.pathsep.join([ROOT] + [p for p in sys.path if p])
            p = subprocess.run([sys.executable, '-m', 'sasa_spread'] + argv, cwd=ROOT, env=env, capture_output=True, text=True)
            self.assertEqual(p.stdout.rstrip('\n'), shown, command)


class Counts(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.text = readme()

    def test_the_count_of_tests_is_the_count_of_the_tests(self):
        m = re.search(r'\((\d+) of (\d+)\)', self.text)
        self.assertEqual(int(m.group(1)), int(m.group(2)))
        self.assertEqual(int(m.group(1)), script('check_test_count').declared(os.path.join(ROOT, 'tests')))

    def test_the_count_of_hostile_files_is_the_count_of_the_files(self):
        m = re.search(r'`tests/fixtures/hostile/`: (\d+) files', self.text)
        names = sorted(os.listdir(os.path.join(h.FIX, 'hostile')))
        with open(os.path.join(h.FIX, 'hostile', 'expected.json')) as f:
            expected = json.load(f)
        self.assertEqual(int(m.group(1)), len(expected))
        self.assertEqual(len([n for n in names if n != 'expected.json']), len(expected))

    def test_the_count_of_valid_files_is_the_count_of_the_files(self):
        n = len(os.listdir(os.path.join(h.FIX, 'valid')))
        self.assertIn('the %d valid files' % n, self.text)

    def test_the_reference_of_freesasa_is_what_the_readme_says(self):
        ref = h.reference()
        self.assertIn('%d cases computed by FreeSASA %s' % (len(ref['cases']), ref['version']), self.text)
        self.assertIn('FreeSASA %s' % ref['version'], self.text)
        self.assertEqual(ref['program'], 'FreeSASA')

    def test_the_count_of_files_with_pinned_areas(self):
        from . import test_provenance
        self.assertIn('the areas of five files pinned', self.text)
        self.assertEqual(len({row[0] for row in test_provenance.PINNED}), 5)

    def test_every_test_file_and_script_is_named(self):
        for name in sorted(os.listdir(os.path.join(ROOT, 'tests'))):
            if name.startswith('test_') and name.endswith('.py'):
                self.assertIn('`%s`' % name, self.text, name)
        for name in sorted(os.listdir(os.path.join(ROOT, 'scripts'))):
            if name.endswith('.py'):
                self.assertIn(name, self.text, name)


class FaultList(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.text = readme()
        cls.faults = script('fault_exercise').F

    def test_the_number_of_faults_is_the_number_in_the_readme(self):
        self.assertIn('in %d ways by hand' % len(self.faults), self.text)
        with open(os.path.join(ROOT, 'scripts', 'fault_exercise.py'), encoding='utf-8') as f:
            self.assertIn('I made %d changes' % len(self.faults), f.read())

    def test_every_fault_changes_a_place_that_is_in_the_source(self):
        for i, (name, old, new, what) in enumerate(self.faults):
            with open(os.path.join(ROOT, 'sasa_spread', name), encoding='utf-8') as f:
                source = f.read()
            self.assertIn(old, source, '%d %s' % (i, what))
            self.assertNotEqual(old, new, '%d %s' % (i, what))

    def test_no_fault_is_listed_twice(self):
        keys = [(name, old, new) for name, old, new, what in self.faults]
        self.assertEqual(len(set(keys)), len(keys))
        self.assertEqual(len({what for _, _, _, what in self.faults}), len(self.faults))


class Words(unittest.TestCase):
    def test_the_readme_has_no_long_dashes_and_no_group_words(self):
        text = readme()
        self.assertNotIn('\u2014', text)
        self.assertNotIn('\u2013', text)
        for word in (r'\bwe\b', r'\bour\b', r'\bus\b'):
            self.assertIsNone(re.search(word, text, re.I), word)


if __name__ == '__main__':
    unittest.main()
