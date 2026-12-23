"""The command line: exit codes, the text that always names the settings and the spread, the report as JSON, standard input."""
import contextlib
import io
import json
import os
import subprocess
import sys
import unittest

import sasa_spread
from sasa_spread import cli
from sasa_spread.report import canonical

from . import helpers as h

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
VALID = os.path.join(h.FIX, 'valid')
HOSTILE = os.path.join(h.FIX, 'hostile')


def read(path):
    with open(path, 'rb') as f:
        return f.read()


def run(*argv, stdin=None):
    out, err = io.StringIO(), io.StringIO()
    kwargs = {'stdin': io.BytesIO(stdin)} if stdin is not None else {}
    with contextlib.redirect_stderr(err), contextlib.redirect_stdout(io.StringIO()):       # argparse writes its own messages to these
        code = cli.main(list(argv), stdout=out, stderr=err, **kwargs)
    return code, out.getvalue(), err.getvalue()


class ExitCodes(unittest.TestCase):
    def test_zero_when_every_file_gives_an_area(self):
        code, out, err = run(os.path.join(VALID, 'plain_01.pdb'), os.path.join(VALID, 'water_01.cif'))
        self.assertEqual((code, err), (0, ''))
        self.assertEqual(len([l for l in out.splitlines() if not l.startswith('  ')]), 2)           # a line for each file
        self.assertEqual(len([l for l in out.splitlines() if l.startswith('  chain ')]), 2)       # and one for the chain of each

    def test_one_when_any_file_is_refused_and_the_others_are_still_computed(self):
        code, out, err = run(os.path.join(VALID, 'plain_01.pdb'), os.path.join(HOSTILE, 'refused_clash.pdb'), '--groups', 'none')
        self.assertEqual(code, 1)
        self.assertIn('plain_01.pdb: ', out)
        self.assertIn('A^2', out)
        self.assertIn('refused_clash.pdb: refused, structure-refused', out)

    def test_two_when_a_file_cannot_be_read_and_the_others_are_still_computed(self):
        code, out, err = run(os.path.join(VALID, 'plain_01.pdb'), os.path.join(HOSTILE, 'no_such_file.pdb'), '--groups', 'none')
        self.assertEqual(code, 2)
        self.assertIn('no_such_file.pdb: the file cannot be read', err)
        self.assertIn('plain_01.pdb', out)

    def test_two_for_an_option_that_does_not_exist_and_for_no_file(self):
        for argv in (['--nonsense', os.path.join(VALID, 'plain_01.pdb')], [], ['--method', 'fast', os.path.join(VALID, 'plain_01.pdb')]):
            with self.assertRaises(SystemExit) as c:
                run(*argv)
            self.assertEqual(c.exception.code, 2)

    def test_a_refused_option_gives_one_and_says_which(self):
        code, out, err = run(os.path.join(VALID, 'plain_01.pdb'), '--points', '100')
        self.assertEqual(code, 1)
        self.assertIn('bad-option', out)
        self.assertIn('option: points', out)

    def test_every_refusal_code_gives_one(self):
        for name, e in json.loads(read(os.path.join(HOSTILE, 'expected.json'))).items():
            if e['expect']['verdict'] != 'refused':
                continue
            argv = [os.path.join(HOSTILE, name)]
            for key, value in e['options'].items():
                if key == 'radius':
                    for v in value:
                        argv += ['--radius', v]
                elif key == 'limits':
                    argv += ['--max-atoms', str(value['max_atoms'])] if 'max_atoms' in value else []
                elif key == 'altloc':
                    argv += ['--altloc', value]
                elif key == 'model':
                    argv += ['--model', str(value)]
                elif key == 'radii':
                    argv += ['--radii', value]
                elif key == 'groups':
                    argv += ['--groups', value]
                elif key == 'hydrogens':
                    argv += ['--keep-hydrogens']
            if any(k in e['options'] for k in ('limits',)) and 'max_atoms' not in e['options'].get('limits', {}):
                continue
            code, out, err = run(*argv)
            self.assertEqual(code, 1, name)
            self.assertIn(e['expect']['code'], out, name)


class TheText(unittest.TestCase):
    def line(self, *argv):
        code, out, err = run(*argv)
        self.assertEqual(code, 0, out + err)
        return out.splitlines()[0]

    def test_a_sampled_area_always_names_the_method_the_spread_the_points_the_rotations_the_seed_the_probe_and_the_radius_table(self):
        line = self.line(os.path.join(VALID, 'plain_02.pdb'), '--groups', 'none')
        for word in ('sampled', '16 rotations of 2000 points', 'seed 1', 'sd ', 'sem ', 'probe 1.4 A', 'radii bondi-mantina', 'sha ',
                     'A^2', '158 atoms'):
            self.assertIn(word, line)
        self.assertNotIn('PREVIEW', line)

    def test_the_hash_in_the_line_is_the_start_of_the_hash_of_the_table(self):
        line = self.line(os.path.join(VALID, 'plain_02.pdb'), '--groups', 'none')
        self.assertIn('sha ' + sasa_spread.Table('bondi-mantina').sha256()[:12], line)

    def test_the_numbers_of_the_line_are_those_of_the_report_with_two_decimals(self):
        path = os.path.join(VALID, 'plain_02.pdb')
        line = self.line(path, '--groups', 'none')
        t = sasa_spread.compute(read(path), groups='none')['result']['total']
        self.assertTrue(line.startswith('%s: %.2f A^2 (sampled, 16 rotations of 2000 points (seed 1), sd %.2f, sem %.2f)' % (
            path, t['mean'], t['sd'], t['sem'])), line)
        line = self.line(path, '--method', 'exact', '--groups', 'none')
        t = sasa_spread.compute(read(path), groups='none', method='exact')['result']['total']
        self.assertTrue(line.startswith('%s: %.4f A^2 (exact)' % (path, t['value'])), line)

    def test_an_exact_area_says_exact_and_still_names_the_probe_and_the_table(self):
        line = self.line(os.path.join(VALID, 'plain_02.pdb'), '--method', 'exact', '--groups', 'none')
        for word in ('exact', 'probe 1.4 A', 'radii bondi-mantina', 'sha ', 'A^2'):
            self.assertIn(word, line)
        self.assertNotIn('rotations', line)

    def test_a_preview_says_preview(self):
        line = self.line(os.path.join(VALID, 'plain_02.pdb'), '--preview', '--points', '100', '--rotations', '2', '--groups', 'none')
        self.assertIn('PREVIEW', line)
        self.assertIn('2 rotations of 100 points', line)

    def test_one_rotation_says_that_there_is_no_spread(self):
        line = self.line(os.path.join(VALID, 'plain_02.pdb'), '--preview', '--rotations', '1', '--groups', 'none')
        self.assertIn('one rotation, no spread', line)

    def test_the_overrides_are_named_next_to_the_table(self):
        line = self.line(os.path.join(VALID, 'ligand_04.pdb'), '--radius', 'FE=2.0', '--groups', 'none')
        self.assertIn('radii bondi-mantina+FE=2.0', line)

    def test_what_was_taken_out_is_listed(self):
        code, out, err = run(os.path.join(VALID, 'everything.pdb'), '--radius', 'FE=2.0', '--groups', 'none')
        self.assertIn('taken out: 30 hydrogen, 15 water, 6 altloc', out)

    def test_groups_are_listed_by_kind(self):
        for kind, count in (('chain', 2), ('residue', 120)):
            code, out, err = run(os.path.join(VALID, 'chains_01.pdb'), '--groups', kind, '--preview', '--points', '50', '--rotations', '2')
            lines = [l for l in out.splitlines() if l.startswith('  %s ' % kind)]
            self.assertTrue(len(lines) >= 2, kind)
        code, out, err = run(os.path.join(VALID, 'chains_01.pdb'), '--groups', 'none', '--method', 'exact')
        self.assertEqual(len([l for l in out.splitlines() if l.startswith('  chain')]), 0)

    def test_a_refusal_prints_the_code_the_sentence_and_the_values(self):
        code, out, err = run(os.path.join(VALID, 'ligand_04.pdb'))
        self.assertEqual(code, 1)
        self.assertIn('refused, no-radius: An atom of the selection has no radius in the table.', out)
        self.assertIn('table: bondi-mantina', out)
        self.assertIn('HEM FE FE', out)

    def test_a_refused_structure_prints_the_problems_of_the_reader(self):
        code, out, err = run(os.path.join(HOSTILE, 'refused_nan_x.pdb'))
        self.assertIn('structure line', out)


class TheJson(unittest.TestCase):
    def test_the_json_is_the_report_of_the_library(self):
        path = os.path.join(VALID, 'plain_01.pdb')
        code, out, err = run(path, '--json', '--radius', 'FE=2.0')
        self.assertEqual(code, 0)
        self.assertEqual(json.loads(out), json.loads(canonical(sasa_spread.compute(read(path), radius=['FE=2.0']))))

    def test_the_keys_of_the_json_are_sorted_at_every_level(self):
        code, out, err = run(os.path.join(VALID, 'plain_01.pdb'), '--json', '--groups', 'residue')

        def ordered(obj, where='report'):
            if isinstance(obj, dict):
                self.assertEqual(list(obj), sorted(obj), where)
                for k, v in obj.items():
                    ordered(v, where + '.' + k)
            elif isinstance(obj, list):
                for v in obj:
                    ordered(v, where)
        ordered(json.loads(out))
        self.assertTrue(out.endswith('}\n'))

    def test_the_options_reach_the_report(self):
        path = os.path.join(VALID, 'chains_01.pdb')
        code, out, err = run(path, '--json', '--method', 'exact', '--probe', '1.2', '--radii', 'protor', '--groups', 'residue',
                             '--keep-waters', '--keep-hydrogens', '--model', '1', '--altloc', 'first')
        p = json.loads(out)['parameters']
        self.assertEqual((p['method'], p['probe'], p['radii'], p['groups'], p['waters'], p['hydrogens'], p['model']),
                         ('exact', 1.2, 'protor', 'residue', 'keep', 'keep', 1))

    def test_a_refused_file_gives_a_refused_report_and_exit_one(self):
        code, out, err = run(os.path.join(HOSTILE, 'only_water.pdb'), '--json')
        self.assertEqual(code, 1)
        self.assertEqual(json.loads(out)['problems'][0]['code'], 'empty-selection')

    def test_the_seed_the_points_and_the_rotations_reach_the_report(self):
        code, out, err = run(os.path.join(VALID, 'plain_01.pdb'), '--json', '--seed', '7', '--points', '2500', '--rotations', '20')
        p = json.loads(out)['parameters']
        self.assertEqual((p['seed'], p['points'], p['rotations']), (7, 2500, 20))


class Input(unittest.TestCase):
    def test_a_dash_reads_standard_input(self):
        data = h.fixture('valid/plain_01.pdb')
        code, out, err = run('-', '--json', stdin=data)
        self.assertEqual(code, 0)
        self.assertEqual(json.loads(out)['provenance']['input_sha256'], sasa_spread.compute(data)['provenance']['input_sha256'])

    def test_the_format_can_be_given(self):
        code, out, err = run(os.path.join(VALID, 'plain_01.pdb'), '--format', 'mmcif')
        self.assertEqual(code, 1)

    def test_the_version_option_prints_the_version(self):
        with self.assertRaises(SystemExit) as c:
            run('--version')
        self.assertEqual(c.exception.code, 0)


class AsAProgram(unittest.TestCase):
    def run_module(self, *argv):
        env = dict(os.environ)
        env['PYTHONPATH'] = os.pathsep.join([ROOT] + [p for p in sys.path if p])
        return subprocess.run([sys.executable, '-m', 'sasa_spread'] + list(argv), capture_output=True, text=True, env=env, cwd=ROOT)

    def test_the_module_runs_and_exits_with_the_codes(self):
        ok = self.run_module(os.path.join(VALID, 'plain_01.pdb'), '--groups', 'none')
        self.assertEqual(ok.returncode, 0, ok.stderr)
        self.assertIn('sampled', ok.stdout)
        refused = self.run_module(os.path.join(HOSTILE, 'refused_clash.pdb'))
        self.assertEqual(refused.returncode, 1)
        missing = self.run_module(os.path.join(HOSTILE, 'no_such_file.pdb'))
        self.assertEqual(missing.returncode, 2)

    def test_the_version_of_the_program_is_the_version_of_the_package(self):
        p = self.run_module('--version')
        self.assertEqual(p.stdout.strip(), 'sasa-spread ' + sasa_spread.VERSION)


if __name__ == '__main__':
    unittest.main()
