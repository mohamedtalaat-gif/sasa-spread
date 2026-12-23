"""
What must not change the area: moving or turning the molecule, the order of the atoms, the name of a chain, the file format,
the size of the working arrays, the number of threads and the hash seed of the interpreter.
"""
import hashlib
import math
import os
import random
import subprocess
import sys
import unittest

import sasa_spread
from sasa_spread import exact, sampling
from sasa_spread.report import canonical

from . import helpers as h

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def lines_of(name):
    return h.fixture('valid/' + name).decode('ascii').splitlines()


def is_atom(line):
    return line.startswith(('ATOM  ', 'HETATM'))


def moved(name, f):
    """The fixture with every coordinate (x, y, z) replaced by f(x, y, z), written with three decimals."""
    out = []
    for line in lines_of(name):
        if is_atom(line):
            x, y, z = float(line[30:38]), float(line[38:46]), float(line[46:54])
            nx, ny, nz = f(x, y, z)
            line = line[:30] + '%8.3f%8.3f%8.3f' % (nx, ny, nz) + line[54:]
        out.append(line)
    return ('\n'.join(out) + '\n').encode('ascii')


def total(data, **options):
    options.setdefault('radius', ['FE=2.0'])
    options.setdefault('groups', 'none')
    r = sasa_spread.compute(data, **options)
    assert r['verdict'] == 'computed', r['problems']
    return r['result']['total']


# the 24 proper rotations of a cube turn a coordinate list into another one without any rounding
def cube_rotations():
    import itertools
    out = []
    for perm in itertools.permutations(range(3)):
        for signs in itertools.product((1, -1), repeat=3):
            m = [[0] * 3 for _ in range(3)]
            for row, (col, sg) in enumerate(zip(perm, signs)):
                m[row][col] = sg
            det = (m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1]) - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0])
                   + m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0]))
            if det == 1:
                out.append(m)
    return out


class Translation(unittest.TestCase):
    def test_moving_the_molecule_does_not_change_the_exact_area(self):
        base = total(h.fixture('valid/ligand_02.pdb'), method='exact')['value']
        for shift in ((100.0, -200.0, 300.0), (0.001, 0.002, 0.003), (-900.0, 900.0, 0.5)):          # a PDB coordinate has eight characters
            data = moved('ligand_02.pdb', lambda x, y, z: (x + shift[0], y + shift[1], z + shift[2]))
            got = total(data, method='exact')['value']
            self.assertAlmostEqual(got / base, 1.0, delta=1e-9, msg=shift)

    def test_moving_the_molecule_does_not_change_the_sampled_area(self):
        base = total(h.fixture('valid/plain_03.pdb'))
        data = moved('plain_03.pdb', lambda x, y, z: (x + 50.0, y - 70.0, z + 12.5))
        got = total(data)
        self.assertAlmostEqual(got['mean'] / base['mean'], 1.0, delta=1e-6)
        self.assertEqual(got['sd'] is None, base['sd'] is None)


class Rotation(unittest.TestCase):
    def test_turning_the_molecule_by_a_rotation_of_the_cube_does_not_change_the_exact_area(self):
        base = total(h.fixture('valid/plain_03.pdb'), method='exact')['value']
        for m in cube_rotations():
            data = moved('plain_03.pdb', lambda x, y, z: tuple(m[r][0] * x + m[r][1] * y + m[r][2] * z for r in range(3)))
            got = total(data, method='exact')['value']
            self.assertAlmostEqual(got / base, 1.0, delta=1e-9)

    def test_turning_the_molecule_by_any_angle_changes_the_exact_area_only_by_the_rounding_of_the_file(self):
        base = total(h.fixture('valid/plain_05.pdb'), method='exact')['value']
        for angle in (0.3, 1.1, 2.9):
            c, s = math.cos(angle), math.sin(angle)
            data = moved('plain_05.pdb', lambda x, y, z: (c * x - s * y, s * x + c * y, z))
            got = total(data, method='exact')['value']
            self.assertLess(abs(got / base - 1.0), 2e-4, angle)         # coordinates are rounded to 0.001 Angstrom

    def test_turning_the_molecule_changes_the_sampled_area_by_no_more_than_the_spread(self):
        base = total(h.fixture('valid/plain_04.pdb'))
        for m in cube_rotations()[::6]:
            data = moved('plain_04.pdb', lambda x, y, z: tuple(m[r][0] * x + m[r][1] * y + m[r][2] * z for r in range(3)))
            got = total(data)
            self.assertLess(abs(got['mean'] - base['mean']), 5 * math.hypot(got['sem'], base['sem']))

    def test_reflecting_the_molecule_does_not_change_the_exact_area(self):
        base = total(h.fixture('valid/plain_05.pdb'), method='exact')['value']
        got = total(moved('plain_05.pdb', lambda x, y, z: (-x, y, z)), method='exact')['value']
        self.assertAlmostEqual(got / base, 1.0, delta=1e-9)


class AtomOrder(unittest.TestCase):
    def shuffled(self, name, seed):
        lines = lines_of(name)
        atoms = [l for l in lines if is_atom(l)]
        rest = [l for l in lines if not is_atom(l)]
        random.Random(seed).shuffle(atoms)
        return ('\n'.join(rest[:1] + atoms + rest[1:]) + '\n').encode('ascii')

    def test_the_order_of_the_atoms_does_not_change_the_exact_total(self):
        base = total(h.fixture('valid/ligand_03.pdb'), method='exact')
        for seed in (1, 2, 3):
            got = total(self.shuffled('ligand_03.pdb', seed), method='exact')
            self.assertAlmostEqual(got['value'] / base['value'], 1.0, delta=1e-9)

    def test_the_order_of_the_atoms_does_not_change_the_sampled_total_or_its_spread(self):
        base = total(h.fixture('valid/plain_05.pdb'))
        for seed in (1, 2):
            got = total(self.shuffled('plain_05.pdb', seed))
            self.assertEqual(got, base)                      # the sum of the areas is exact, so the order cannot show even in the last digit

    def test_the_area_of_every_atom_follows_the_atom_to_its_new_place(self):
        data = h.fixture('valid/plain_02.pdb')
        a = sasa_spread.analyze(data, groups='none')[1]
        b = sasa_spread.analyze(self.shuffled('plain_02.pdb', 4), groups='none')[1]
        by_key = {(x.key, x.res_name): a['mean'][i] for i, x in enumerate(a['atoms'])}
        for i, x in enumerate(b['atoms']):
            self.assertAlmostEqual(b['mean'][i], by_key[(x.key, x.res_name)], places=9)

    def test_the_total_is_the_same_whichever_way_the_areas_are_added(self):
        a = sasa_spread.analyze(h.fixture('valid/plain_06.pdb'), groups='none', method='exact')[1]['areas'][:, 0]
        order = list(range(len(a)))
        random.Random(1).shuffle(order)
        self.assertEqual(math.fsum(a), math.fsum(a[order]))


class Labels(unittest.TestCase):
    def test_the_name_of_a_chain_does_not_change_the_area(self):
        base = total(h.fixture('valid/chains_01.pdb'), method='exact')['value']
        data = h.fixture('valid/chains_01.pdb').decode('ascii').splitlines()
        out = [l[:21] + {'A': 'X', 'B': 'Q'}.get(l[21], l[21]) + l[22:] if is_atom(l) else l for l in data]
        self.assertEqual(total(('\n'.join(out) + '\n').encode('ascii'), method='exact')['value'], base)

    def test_the_serial_numbers_do_not_change_the_area(self):
        base = total(h.fixture('valid/plain_03.pdb'), method='exact')['value']
        data = h.fixture('valid/plain_03.pdb').decode('ascii').splitlines()
        out = [l[:6] + '%5d' % (int(l[6:11]) + 1000) + l[11:] if is_atom(l) else l for l in data]
        self.assertEqual(total(('\n'.join(out) + '\n').encode('ascii'), method='exact')['value'], base)

    def test_pdb_and_mmcif_give_the_same_area(self):
        for name in ('ligand_01', 'altloc_01', 'water_01', 'chains_01'):
            a = total(h.fixture('valid/%s.pdb' % name), method='exact')['value']
            b = total(h.fixture('valid/%s.cif' % name), method='exact')['value']
            self.assertAlmostEqual(a / b, 1.0, delta=1e-9, msg=name)


class WorkingArrays(unittest.TestCase):
    def test_the_size_of_the_working_arrays_of_the_exact_mode_does_not_change_the_result(self):
        data = h.fixture('valid/ligand_02.pdb')
        base = sasa_spread.analyze(data, method='exact', radius=['FE=2.0'])[1]['areas'].copy()
        old = exact._CHUNK
        try:
            exact._CHUNK = 3000
            small = sasa_spread.analyze(data, method='exact', radius=['FE=2.0'])[1]['areas']
        finally:
            exact._CHUNK = old
        self.assertTrue((base == small).all())


SCRIPT = '''
import hashlib, sys
import sasa_spread
from sasa_spread.report import canonical
data = open(sys.argv[1], "rb").read()
out = []
for options in ({}, {"method": "exact"}, {"groups": "residue", "rotations": 24, "seed": 7}):
    out.append(hashlib.sha256(canonical(sasa_spread.compute(data, radius=["FE=2.0"], **options))).hexdigest())
print(" ".join(out))
'''


class Environment(unittest.TestCase):
    def hashes(self, **env):
        e = dict(os.environ)
        e['PYTHONPATH'] = os.pathsep.join([ROOT] + [p for p in sys.path if p])
        for k in ('PYTHONHASHSEED', 'OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS',
                  'NUMEXPR_NUM_THREADS', 'NPY_DISABLE_CPU_FEATURES'):
            e.pop(k, None)
        e.update(env)
        p = subprocess.run([sys.executable, '-c', SCRIPT, os.path.join(h.FIX, 'valid', 'plain_01.pdb')], env=e, cwd=ROOT,
                           capture_output=True, text=True)
        self.assertEqual(p.returncode, 0, p.stderr)
        return p.stdout.split()

    def test_the_number_of_threads_does_not_change_a_report(self):
        base = self.hashes(OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1', MKL_NUM_THREADS='1', VECLIB_MAXIMUM_THREADS='1')
        for n in ('2', '7'):
            got = self.hashes(OMP_NUM_THREADS=n, OPENBLAS_NUM_THREADS=n, MKL_NUM_THREADS=n, VECLIB_MAXIMUM_THREADS=n)
            self.assertEqual(got, base, n)

    def test_the_hash_seed_of_the_interpreter_does_not_change_a_report(self):
        base = self.hashes(PYTHONHASHSEED='0')
        for seed in ('1', '12345', 'random'):
            self.assertEqual(self.hashes(PYTHONHASHSEED=seed), base, seed)

    def test_the_hashes_of_this_process_are_those_of_the_subprocess(self):
        data = h.fixture('valid/plain_01.pdb')
        mine = [hashlib.sha256(canonical(sasa_spread.compute(data, radius=['FE=2.0'], **o))).hexdigest()
                for o in ({}, {'method': 'exact'}, {'groups': 'residue', 'rotations': 24, 'seed': 7})]
        self.assertEqual(self.hashes(), mine)


class Repetition(unittest.TestCase):
    def test_a_run_repeated_in_one_process_gives_the_same_bytes_every_time(self):
        data = h.fixture('valid/plain_02.pdb')
        first = canonical(sasa_spread.compute(data))
        for _ in range(3):
            self.assertEqual(canonical(sasa_spread.compute(data)), first)

    def test_the_golden_points_and_rotations_are_the_same_in_every_call(self):
        self.assertTrue((sampling.golden_points(777) == sampling.golden_points(777)).all())
        self.assertEqual(sampling.rotations(3, 20), sampling.rotations(3, 20))


if __name__ == '__main__':
    unittest.main()
