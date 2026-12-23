"""
Writes tests/fixtures: the made-up valid structures of tests/fixture_list.py and the hostile files, with expected.json that
says what each hostile file must give. The files are made from seeded generators, so a test can check that the files on
disk are what this script writes. Run it from the root of the repository: python scripts/make_fixtures.py
"""
import json
import os
import random
import shutil
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)

from tests import fixture_list, synth      # noqa: E402

FIX = os.path.join(ROOT, 'tests', 'fixtures')


def _lines(text):
    return text.split('\n')


def _atom_lines(text):
    return [i for i, l in enumerate(_lines(text)) if l.startswith(('ATOM', 'HETATM'))]


def hostile():
    """name -> (bytes, options of the run, what to expect: verdict and code)."""
    base = fixture_list.text('ligand_04', 'pdb')          # a chain with a heme: has an iron
    plain = fixture_list.text('plain_01', 'pdb')
    cases = {}

    def case(name, data, options=None, verdict='refused', code=None):
        cases[name] = (data if isinstance(data, bytes) else data.encode('ascii'), options or {}, {'verdict': verdict, 'code': code})

    ls = _lines(plain)
    k = _atom_lines(plain)[3]
    l = ls[k]
    ls2 = list(ls)
    ls2[k] = l[:30] + '     nan' + l[38:]
    case('refused_nan_x.pdb', '\n'.join(ls2), code='structure-refused')
    case('refused_truncated.pdb', plain.replace('END\n', ''), code='structure-refused')
    case('refused_empty.pdb', b'', code='structure-refused')
    case('refused_binary.pdb', bytes(random.Random(5).randrange(256) for _ in range(600)), code='structure-refused')
    case('refused_not_a_structure.txt', 'hello, this is not a structure\n', code='structure-refused')
    ls3 = list(ls)
    a, b = _atom_lines(plain)[5], _atom_lines(plain)[6]
    ls3[b] = ls3[b][:30] + ls3[a][30:54] + ls3[b][54:]            # two heavy atoms at the same place
    case('refused_clash.pdb', '\n'.join(ls3), code='structure-refused')
    case('refused_cr_lf_mix.pdb', plain.replace('\n', '\r\n', 5), code='structure-refused')
    case('no_radius_iron.pdb', base, code='no-radius')
    pt = list(_lines(plain))
    k = _atom_lines(plain)[-1]
    pt[k] = pt[k][:76] + 'PT' + pt[k][78:]
    case('no_radius_platinum.pdb', '\n'.join(pt), code='no-radius')
    selenium = _lines(fixture_list.text('ligand_01', 'pdb'))
    k = [i for i, l in enumerate(selenium) if l.startswith('HETATM') and ' LIG ' in l][0]
    selenium[k] = selenium[k][:17] + 'MSE' + selenium[k][20:76] + 'SE' + selenium[k][78:]
    case('no_radius_selenium.pdb', '\n'.join(selenium), {'radii': 'protor'}, code='no-radius')
    case('altloc_refuse.pdb', fixture_list.text('altloc_01', 'pdb'), {'altloc': 'refuse'}, code='altloc-present')
    water = [synth.Atom('HETATM', 'O', 'O', 'HOH', 'A', i + 1, [3.0 * i, 0.0, 0.0]) for i in range(5)]
    case('only_water.pdb', synth.pdb_text([water]), code='empty-selection')
    hyd = [synth.Atom('ATOM', 'H%d' % (i + 1), 'H', 'ALA', 'A', 1, [1.5 * i, 0.0, 0.0]) for i in range(4)]
    case('only_hydrogen.pdb', synth.pdb_text([hyd]), code='empty-selection')
    twin = [synth.Atom('ATOM', 'N', 'N', 'ALA', 'A', 1, [0.0, 0.0, 0.0]), synth.Atom('ATOM', 'H1', 'H', 'ALA', 'A', 1, [5.0, 0.0, 0.0]),
            synth.Atom('ATOM', 'H2', 'H', 'ALA', 'A', 1, [5.0, 0.0, 0.0])]
    case('coincident_hydrogens.pdb', synth.pdb_text([twin]), {'hydrogens': 'keep'}, code='atoms-coincide')
    case('model_missing.pdb', fixture_list.text('models_01', 'pdb'), {'model': 9}, code='model-not-found')
    one = [synth.Atom('ATOM', 'CA', 'C', 'ALA', 'A', 1, [10.0, -20.0, 30.0])]
    case('single_atom.pdb', synth.pdb_text([one]), verdict='computed')
    far = [synth.Atom('ATOM', 'CA', 'C', 'ALA', 'A', i + 1, [i * 180.0, (i % 7) * 1300.0, (i % 5) * 1700.0]) for i in range(50)]
    case('far_apart.pdb', synth.pdb_text([far]), verdict='computed')
    inside = [synth.Atom('ATOM', 'CA', 'C', 'ALA', 'A', 1, [0.0, 0.0, 0.0]), synth.Atom('ATOM', 'CB', 'C', 'ALA', 'A', 1, [0.6, 0.0, 0.0])]
    case('sphere_inside_sphere.pdb', synth.pdb_text([inside]), {'radius': ['ALA:CB=5.0']}, verdict='computed')
    case('too_many_groups.pdb', fixture_list.text('plain_03', 'pdb'), {'groups': 'atom', 'limits': {'max_groups': 10}}, code='too-many-groups')
    case('too_many_atoms.pdb', fixture_list.text('plain_03', 'pdb'), {'limits': {'max_atoms': 50}}, code='too-many-atoms')
    case('too_much_work.pdb', fixture_list.text('plain_03', 'pdb'), {'limits': {'max_sampled_work': 1000}}, code='too-much-work')
    return cases


def main():
    for sub in ('valid', 'hostile'):
        path = os.path.join(FIX, sub)
        if os.path.isdir(path):
            shutil.rmtree(path)
        os.makedirs(path)
    n = 0
    for name, (_, _, formats) in fixture_list.VALID.items():
        for fmt in formats:
            with open(os.path.join(FIX, 'valid', fixture_list.filename(name, fmt)), 'w', newline='') as f:
                f.write(fixture_list.text(name, fmt))
            n += 1
    expected = {}
    for name, (data, options, expect) in sorted(hostile().items()):
        with open(os.path.join(FIX, 'hostile', name), 'wb') as f:
            f.write(data)
        expected[name] = {'options': options, 'expect': expect}
        n += 1
    with open(os.path.join(FIX, 'hostile', 'expected.json'), 'w') as f:
        json.dump(expected, f, indent=1, sort_keys=True)
        f.write('\n')
    print('wrote %d files to tests/fixtures' % n)


if __name__ == '__main__':
    main()
