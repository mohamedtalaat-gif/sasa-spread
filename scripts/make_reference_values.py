"""
Writes tests/reference/freesasa.json: the areas that FreeSASA gives for the made-up fixtures, so that the tests can check
my sampler against an independent program without needing it installed. FreeSASA is run on the atoms and radii that the
tool chose (so that only the area calculation is compared), with the same number of points, the same probe and no rotation of
the point set. Run it with a Python that has FreeSASA, from the root of the repository:

    python scripts/make_reference_values.py

The reference file stores the FreeSASA version it came from. Nothing in the package or in the CI needs FreeSASA.
"""
import importlib.metadata
import json
import os
import sys

import freesasa

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)

import sasa_spread                          # noqa: E402
from sasa_spread.sampling import IDENTITY   # noqa: E402
from tests import fixture_list              # noqa: E402

OUT = os.path.join(ROOT, 'tests', 'reference', 'freesasa.json')
IRON = ['FE=2.0']

# every fixture with the default settings; ten fixtures also with the other table and with other probe and point numbers
DEFAULT = dict(radii='bondi-mantina', probe=1.4, points=2000)
OTHER = [dict(radii='protor', probe=1.4, points=2000), dict(radii='bondi-mantina', probe=1.0, points=500)]
OTHER_FILES = ['plain_03.pdb', 'plain_08.pdb', 'plain_10.pdb', 'ligand_01.pdb', 'ligand_02.pdb', 'water_01.pdb',
               'hydrogen_01.pdb', 'altloc_01.pdb', 'metal_02.pdb', 'everything.pdb']


def freesasa_areas(atoms, vdw, probe, points):
    s = freesasa.Structure()
    for a in atoms:
        s.addAtom('%-4s' % a.key[-2], a.res_name, str(a.key[1]), 'A', *a.xyz())
    s.setRadii([float(x) for x in vdw])
    params = freesasa.Parameters({'algorithm': freesasa.ShrakeRupley, 'n-points': points, 'probe-radius': probe})
    r = freesasa.calc(s, params)
    return [r.atomArea(i) for i in range(len(atoms))]


def case(name, setting, per_atom):
    with open(os.path.join(ROOT, 'tests', 'fixtures', 'valid', name), 'rb') as f:
        data = f.read()
    report, d = sasa_spread.analyze(data, radius=IRON, rotations=1, preview=True, seed=1, groups='none',
                                    _matrices=[IDENTITY], **setting)
    assert report['verdict'] == 'computed', (name, report['problems'])
    theirs = freesasa_areas(d['atoms'], d['vdw'], setting['probe'], setting['points'])
    out = dict(file=name, radii=setting['radii'], radius=IRON, probe=setting['probe'], points=setting['points'],
               atoms=len(theirs), total=round(sum(theirs), 6))
    if per_atom:
        out['areas'] = [round(x, 4) for x in theirs]
    return out


def main():
    cases = []
    names = sorted(os.listdir(os.path.join(ROOT, 'tests', 'fixtures', 'valid')))
    for name in names:
        cases.append(case(name, DEFAULT, per_atom=name.endswith('.pdb')))
    for setting in OTHER:
        for name in OTHER_FILES:
            cases.append(case(name, setting, per_atom=True))
    doc = dict(program='FreeSASA', version=importlib.metadata.version('freesasa'),
               algorithm='Shrake and Rupley, golden spiral points, no rotation', cases=cases)
    with open(OUT, 'w') as f:
        json.dump(doc, f, indent=0, sort_keys=True)
        f.write('\n')
    print('wrote %d cases, %d bytes' % (len(cases), os.path.getsize(OUT)))


if __name__ == '__main__':
    main()
