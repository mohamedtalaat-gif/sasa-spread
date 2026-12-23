"""
scripts/check_test_count.py is itself tested, with folders that hold a test that never registers, a failing test, an erroring
test, a skipped test, an expected failure and a folder with fewer tests than the floor.
"""
import os
import subprocess
import sys
import tempfile
import textwrap
import unittest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SCRIPT = os.path.join(ROOT, 'scripts', 'check_test_count.py')


def make(files):
    d = tempfile.TemporaryDirectory()
    folder = os.path.join(d.name, 'tests')
    os.makedirs(folder)
    with open(os.path.join(folder, '__init__.py'), 'w'):
        pass
    for name, body in files.items():
        with open(os.path.join(folder, name), 'w') as f:
            f.write(textwrap.dedent(body))
    return d, folder


def run(folder, *extra):
    p = subprocess.run([sys.executable, SCRIPT, folder] + list(extra), capture_output=True, text=True, cwd=os.path.dirname(folder))
    return p.returncode, p.stdout.strip()


GOOD = '''
import unittest
class T(unittest.TestCase):
    def test_a(self): pass
    def test_b(self): self.assertTrue(True)
'''


class Accounting(unittest.TestCase):
    def check(self, files, code, text, *extra):
        d, folder = make(files)
        with d:
            got = run(folder, *extra)
        self.assertEqual(got[0], code, got)
        self.assertIn(text, got[1])

    def test_all_declared_run_and_passed(self):
        self.check({'test_x.py': GOOD}, 0, 'ok: 2 tests declared, 2 run, 2 passed')

    def test_a_test_in_a_class_that_is_not_a_test_case_never_registers(self):
        body = GOOD + '\nclass NotRegistered:\n    def test_c(self): pass\n'
        self.check({'test_x.py': body}, 1, '3 declared, 2 run')

    def test_a_failing_test_fails_the_check(self):
        body = GOOD + '\nclass F(unittest.TestCase):\n    def test_f(self): self.fail("x")\n'
        self.check({'test_x.py': body}, 1, '1 failed or errored')

    def test_an_erroring_test_fails_the_check(self):
        body = GOOD + '\nclass E(unittest.TestCase):\n    def test_e(self): raise ValueError\n'
        self.check({'test_x.py': body}, 1, '1 failed or errored')

    def test_a_skipped_test_fails_the_check(self):
        body = GOOD + '\nclass S(unittest.TestCase):\n    @unittest.skip("no")\n    def test_s(self): pass\n'
        self.check({'test_x.py': body}, 1, '1 skipped or expected to fail')

    def test_an_expected_failure_fails_the_check(self):
        body = GOOD + '\nclass X(unittest.TestCase):\n    @unittest.expectedFailure\n    def test_x(self): self.fail("x")\n'
        self.check({'test_x.py': body}, 1, '1 skipped or expected to fail')

    def test_fewer_tests_than_the_floor_fail_the_check(self):
        self.check({'test_x.py': GOOD}, 1, 'fewer than the floor of 3', '--min', '3')

    def test_a_floor_that_is_met_passes(self):
        self.check({'test_x.py': GOOD}, 0, 'ok: 2 tests', '--min', '2')

    def test_a_file_that_does_not_import_is_an_error(self):
        self.check({'test_x.py': GOOD, 'test_y.py': 'import not_a_module_at_all\ndef test_never(): pass\n'}, 1, 'FAIL')


if __name__ == '__main__':
    unittest.main()
