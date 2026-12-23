"""
Writes sasa_spread/protor_data.py: the radius of every heavy atom of the 20 standard amino acids (and the terminal
oxygen OXT) as the ProtOr set of FreeSASA gives it. Run it with an interpreter that has FreeSASA; the package and its
tests do not need FreeSASA, they read the file this script writes.

    python scripts/make_protor_table.py
"""
import os
import sys

import freesasa

ATOMS = {
    'ALA': 'N CA C O CB', 'ARG': 'N CA C O CB CG CD NE CZ NH1 NH2', 'ASN': 'N CA C O CB CG OD1 ND2',
    'ASP': 'N CA C O CB CG OD1 OD2', 'CYS': 'N CA C O CB SG', 'GLN': 'N CA C O CB CG CD OE1 NE2',
    'GLU': 'N CA C O CB CG CD OE1 OE2', 'GLY': 'N CA C O', 'HIS': 'N CA C O CB CG ND1 CD2 CE1 NE2',
    'ILE': 'N CA C O CB CG1 CG2 CD1', 'LEU': 'N CA C O CB CG CD1 CD2', 'LYS': 'N CA C O CB CG CD CE NZ',
    'MET': 'N CA C O CB CG SD CE', 'PHE': 'N CA C O CB CG CD1 CD2 CE1 CE2 CZ', 'PRO': 'N CA C O CB CG CD',
    'SER': 'N CA C O CB OG', 'THR': 'N CA C O CB OG1 CG2', 'TRP': 'N CA C O CB CG CD1 CD2 NE1 CE2 CE3 CZ2 CZ3 CH2',
    'TYR': 'N CA C O CB CG CD1 CD2 CE1 CE2 CZ OH', 'VAL': 'N CA C O CB CG1 CG2',
}


def padded(name):
    return ' %-3s' % name if len(name) < 4 else name


def main():
    classifier = freesasa.Classifier.getStandardClassifier('protor')
    count = 0
    lines = ['"""',
             'The ProtOr radius of every heavy atom of the 20 standard amino acids and of the terminal oxygen OXT, in Angstrom.',
             'ProtOr is the set of Tsai, Taylor, Chothia and Gerstein (1999), J Mol Biol 290:253-266. I read each value from the',
             'ProtOr classifier of FreeSASA %s (Mitternacht 2016, F1000Research 5:189, MIT licence) with scripts/make_protor_table.py.' % (
                 getattr(freesasa, '__version__', '2.2.1')),
             'The file is written by that script and is not edited by hand. MIT licence.',
             '"""',
             'PROTOR = {']
    for res in sorted(ATOMS):
        entries = []
        for name in ATOMS[res].split() + ['OXT']:
            r = classifier.radius(res, padded(name))
            if not r or r <= 0:
                raise SystemExit('no radius for %s %s' % (res, name))
            entries.append("'%s': %s" % (name, repr(round(r, 4))))
            count += 1
        lines.append("    '%s': {%s}," % (res, ', '.join(entries)))
    lines.append('}')
    path = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'sasa_spread', 'protor_data.py')
    with open(path, 'w') as f:
        f.write('\n'.join(lines) + '\n')
    print('wrote', os.path.normpath(path), count, 'entries')


if __name__ == '__main__':
    main()
