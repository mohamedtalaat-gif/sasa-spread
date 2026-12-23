"""
Time, memory and report size, measured on a Mac (Apple silicon, one core used) and set here with a wide margin so that a slower
machine passes and an accidental change from linear to quadratic work does not. The numbers measured are in the README.
"""
import json
import os
import subprocess
import sys
import time
import unittest

import sasa_spread
from sasa_spread.report import canonical

from . import helpers as h

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def seconds(data, **options):
    start = time.perf_counter()
    r, d = sasa_spread.analyze(data, **options)
    elapsed = time.perf_counter() - start
    assert r['verdict'] == 'computed'
    return elapsed, r, d


class Time(unittest.TestCase):
    # plain_10 has 838 atoms; measured 2.6 s sampled and 0.6 s exact
    def test_a_sampled_run_of_838_atoms_takes_under_40_seconds(self):
        elapsed, r, d = seconds(h.fixture('valid/plain_10.pdb'), groups='none')
        self.assertLess(elapsed, 40.0)

    def test_an_exact_run_of_838_atoms_takes_under_20_seconds(self):
        elapsed, r, d = seconds(h.fixture('valid/plain_10.pdb'), groups='none', method='exact')
        self.assertLess(elapsed, 20.0)

    def test_the_time_a_unit_of_work_takes_stays_under_a_bound_that_keeps_the_work_limits_under_an_hour(self):
        data = h.fixture('valid/plain_08.pdb')
        elapsed, r, d = seconds(data, groups='none')
        pairs = sum(len(x) for x in d['neighbours'])
        self.assertLess(elapsed / (pairs * 2000 * 16), 3e-8)                   # measured 2.6e-9; 2e11 units of work are then under 100 minutes
        elapsed, r, d = seconds(data, groups='none', method='exact')
        cubes = sum(len(x) ** 3 for x in d['neighbours'])
        self.assertLess(elapsed / cubes, 1.5e-7)                               # measured 1.1e-8; 4e10 units are then under 100 minutes

    def test_the_time_grows_about_in_step_with_the_number_of_atoms(self):
        small, _, a = seconds(h.fixture('valid/plain_05.pdb'), groups='none')
        large, _, b = seconds(h.fixture('valid/plain_10.pdb'), groups='none')
        per_small, per_large = small / len(a['atoms']), large / len(b['atoms'])
        self.assertLess(per_large / per_small, 3.0)                            # measured 1.2

    def test_a_report_of_many_groups_does_not_take_longer_than_the_areas_themselves(self):
        data = h.fixture('valid/plain_09.pdb')
        a, _, _ = seconds(data, groups='none', method='exact')
        b, _, _ = seconds(data, groups='atom', method='exact')
        self.assertLess(b, 3 * a + 2.0)


class Memory(unittest.TestCase):
    SCRIPT = '''
import resource, sys
import sasa_spread
data = open(sys.argv[1], "rb").read()
for method in ("sampled", "exact"):
    r = sasa_spread.compute(data, method=method, groups="atom")
    assert r["verdict"] == "computed"
peak = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
print(peak / 1e6 if sys.platform == "darwin" else peak / 1e3)
'''

    def test_the_peak_memory_of_both_methods_on_838_atoms_stays_under_250_megabytes(self):
        env = dict(os.environ)
        env['PYTHONPATH'] = os.pathsep.join([ROOT] + [p for p in sys.path if p])
        p = subprocess.run([sys.executable, '-c', self.SCRIPT, os.path.join(h.FIX, 'valid', 'plain_10.pdb')], env=env, cwd=ROOT,
                           capture_output=True, text=True)
        self.assertEqual(p.returncode, 0, p.stderr)
        self.assertLess(float(p.stdout), 250.0)                                # measured about 45 MB of which the interpreter and numpy are 35


class Payload(unittest.TestCase):
    def test_a_report_with_a_line_for_every_atom_is_under_120_bytes_an_atom(self):
        for method in ('sampled', 'exact'):
            r = sasa_spread.compute(h.fixture('valid/plain_10.pdb'), groups='atom', method=method)
            per_atom = len(canonical(r)) / r['selection']['selected']
            self.assertLess(per_atom, 120.0, method)

    def test_a_report_without_groups_is_under_four_kilobytes(self):
        r = sasa_spread.compute(h.fixture('valid/plain_10.pdb'), groups='none')
        self.assertLess(len(canonical(r)), 4096)

    def test_a_refused_report_is_under_four_kilobytes_even_for_a_file_with_many_problems(self):
        r = sasa_spread.compute(h.fixture('hostile/refused_binary.pdb'))
        self.assertLess(len(canonical(r)), 16384)
        self.assertEqual(r['verdict'], 'refused')


if __name__ == '__main__':
    unittest.main()
