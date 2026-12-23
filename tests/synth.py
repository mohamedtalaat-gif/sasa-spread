"""
Made-up structures for the tests. None of them is a real molecule: the residues are placed on a random walk and the
atoms of a residue at random places near its alpha carbon, with no two heavy atoms closer than 2.3 Angstrom. They are only
good for what the tests need: a packing that looks like a folded chain (buried and exposed atoms), a ligand, a
heme-like group with an iron, waters, hydrogens and alternate locations. A seed gives the same text every time.
"""
import math
import random

from sasa_spread.protor_data import PROTOR

RESIDUES = ['ALA', 'GLY', 'SER', 'LEU', 'PHE', 'LYS', 'ASP', 'CYS', 'MET', 'TRP', 'VAL', 'ILE', 'TYR', 'HIS', 'GLU']
ELEMENT_OF = {'N': 'N', 'C': 'C', 'O': 'O', 'S': 'S'}


def _unit(rng):
    while True:
        v = [rng.gauss(0, 1) for _ in range(3)]
        n = math.sqrt(sum(x * x for x in v))
        if n > 1e-6:
            return [x / n for x in v]


CONTACT = 2.3     # the nearest distance between two heavy atoms that are not neighbours in the chain


class Cloud:
    """The points placed so far, kept in cells so that a point is compared only with those near it."""

    def __init__(self, cell=CONTACT):
        self.cell = cell
        self.cells = {}

    def _key(self, p):
        return (int(math.floor(p[0] / self.cell)), int(math.floor(p[1] / self.cell)), int(math.floor(p[2] / self.cell)))

    def add(self, p):
        self.cells.setdefault(self._key(p), []).append(p)

    def far(self, p, limit, extra=()):
        """True when p is at least `limit` (not more than the cell) from every point of the cloud and of `extra`."""
        a, b, c = self._key(p)
        for i in (a - 1, a, a + 1):
            for j in (b - 1, b, b + 1):
                for k in (c - 1, c, c + 1):
                    for q in self.cells.get((i, j, k), ()):
                        if (p[0] - q[0]) ** 2 + (p[1] - q[1]) ** 2 + (p[2] - q[2]) ** 2 < limit * limit:
                            return False
        for q in extra:
            if (p[0] - q[0]) ** 2 + (p[1] - q[1]) ** 2 + (p[2] - q[2]) ** 2 < limit * limit:
                return False
        return True


def _place(rng, centre, cloud, lo, hi, limit=CONTACT, extra=()):
    """A point at a distance from lo to hi of the centre that is at least `limit` from every placed point."""
    for attempt in range(2000):
        u = _unit(rng)
        r = rng.uniform(lo, hi) + attempt * 0.005
        p = [centre[i] + r * u[i] for i in range(3)]
        if cloud.far(p, limit, extra):
            return p
    raise RuntimeError('no place found')


class Atom:
    def __init__(self, group, name, element, res, chain, seq, xyz, alt='', occ=1.0, b=20.0, ins=''):
        self.group, self.name, self.element, self.res, self.chain, self.seq = group, name, element, res, chain, seq
        self.xyz, self.alt, self.occ, self.b, self.ins = list(xyz), alt, occ, b, ins


def structure(seed=1, residues=40, ligand=False, heme=False, zinc=False, waters=0, hydrogens=0, altlocs=0, chains=1,
              sodium=False):
    """A list of Atom for one model. `residues` is the number of residues in each chain."""
    rng = random.Random(seed)
    atoms = []
    placed = Cloud()
    offset = [0.0, 0.0, 0.0]
    for c in range(chains):
        chain = 'ABCDEFGH'[c]
        pos = [offset[0], offset[1], offset[2]]
        for i in range(residues):
            res = rng.choice(RESIDUES)
            names = [n for n in PROTOR[res] if n != 'OXT']
            if i > 0:
                u = _unit(rng)
                pull = [-0.18 * (pos[k] - offset[k]) / (1.0 + math.sqrt(sum((pos[j] - offset[j]) ** 2 for j in range(3)))) for k in range(3)]
                step = [u[k] + 6.0 * pull[k] for k in range(3)]
                n = math.sqrt(sum(x * x for x in step))
                pos = [pos[k] + 4.2 * step[k] / n for k in range(3)]
            ca = pos
            if not placed.far(ca, CONTACT):
                ca = _place(rng, pos, placed, 0.5, 1.5)
            pos = ca
            group = []
            for name in names:
                xyz = ca if name == 'CA' else _place(rng, ca, placed, 2.4, 3.6, extra=[a.xyz for a in group])
                group.append(Atom('ATOM', name, ELEMENT_OF[name[0]], res, chain, i + 1, xyz, b=15.0 + rng.uniform(0, 20)))
            for a in group:
                placed.add(a.xyz)
            atoms.extend(group)
        offset[0] += 40.0
    last = max(a.seq for a in atoms)
    seq = last
    if ligand:
        seq += 1
        centre = atoms[len(atoms) // 2].xyz
        group = []
        for name, el in (('C1', 'C'), ('C2', 'C'), ('C3', 'C'), ('N1', 'N'), ('O1', 'O'), ('CL1', 'CL'), ('S1', 'S')):
            xyz = _place(rng, centre, placed, 3.0, 6.0, extra=[a.xyz for a in group])
            group.append(Atom('HETATM', name, el, 'LIG', 'A', seq, xyz, b=30.0))
        for a in group:
            placed.add(a.xyz)
        atoms.extend(group)
    if heme:
        seq += 1
        centre = atoms[len(atoms) // 3].xyz
        group = []
        for name, el in (('FE', 'FE'), ('NA', 'N'), ('NB', 'N'), ('NC', 'N'), ('ND', 'N'), ('CHA', 'C'), ('CHB', 'C'), ('C1A', 'C'), ('C4D', 'C')):
            xyz = _place(rng, centre, placed, 3.0, 6.0, extra=[a.xyz for a in group])
            group.append(Atom('HETATM', name, el, 'HEM', 'A', seq, xyz, b=25.0))
        for a in group:
            placed.add(a.xyz)
        atoms.extend(group)
    if zinc:
        seq += 1
        atoms.append(Atom('HETATM', 'ZN', 'ZN', 'ZN', 'A', seq, _place(rng, atoms[len(atoms) // 2].xyz, placed, 3.0, 6.0), b=22.0))
        placed.add(atoms[-1].xyz)
    if sodium:
        seq += 1
        atoms.append(Atom('HETATM', 'NA', 'NA', 'NA', 'A', seq, _place(rng, atoms[len(atoms) // 4].xyz, placed, 3.0, 6.0), b=22.0))
        placed.add(atoms[-1].xyz)
    for w in range(waters):
        seq += 1
        base = atoms[rng.randrange(len(atoms))].xyz
        xyz = _place(rng, base, placed, 3.0, 4.0)
        atoms.append(Atom('HETATM', 'O', 'O', 'HOH', 'A', seq, xyz, b=40.0))
        placed.add(xyz)
    heavy = [a for a in atoms if a.group == 'ATOM' or a.res in ('LIG', 'HEM')]
    counted = {}
    for h in range(hydrogens):
        parent = heavy[rng.randrange(len(heavy))]
        xyz = _place(rng, parent.xyz, Cloud(), 0.95, 1.1, 0.0)           # hydrogens are not compared with other atoms
        k = counted[(parent.chain, parent.seq)] = counted.get((parent.chain, parent.seq), 0) + 1
        atoms.append(Atom(parent.group, 'H%d' % k, 'H', parent.res, parent.chain, parent.seq, xyz, b=parent.b))
    extra = []
    side = [a for a in atoms if a.group == 'ATOM' and a.name not in ('N', 'CA', 'C', 'O', 'CB') and a.element != 'H']
    for k in range(min(altlocs, len(side))):
        a = side[(k * 7) % len(side)]
        if a.alt:
            continue
        a.alt, a.occ = 'A', 0.6
        shifted = [a.xyz[i] + 0.6 * u for i, u in enumerate(_unit(rng))]
        extra.append(Atom(a.group, a.name, a.element, a.res, a.chain, a.seq, shifted, alt='B', occ=0.4, b=a.b))
    atoms.extend(extra)
    return atoms


def jitter(atoms, seed, amount=0.1):
    """The same atoms moved a little, for a second model."""
    rng = random.Random(seed)
    out = []
    for a in atoms:
        b = Atom(a.group, a.name, a.element, a.res, a.chain, a.seq, [x + rng.uniform(-amount, amount) for x in a.xyz],
                 a.alt, a.occ, a.b, a.ins)
        out.append(b)
    return out


def _name_field(a):
    n = a.name
    return n.ljust(4) if (len(n) == 4 or len(a.element) == 2) else (' ' + n).ljust(4)


def pdb_text(models, header='MADE UP FOR THE TESTS'):
    """models is a list of lists of Atom; a single list is one model without MODEL records."""
    lines = ['HEADER    %-40s' % header]
    multi = len(models) > 1
    serial = 0
    for mi, atoms in enumerate(models):
        if multi:
            lines.append('MODEL     %4d' % (mi + 1))
        for a in atoms:
            serial += 1
            lines.append('%-6s%5d %s%1s%3s %1s%4d%1s   %8.3f%8.3f%8.3f%6.2f%6.2f          %2s  ' % (
                a.group, serial, _name_field(a), a.alt, a.res, a.chain, a.seq, a.ins, a.xyz[0], a.xyz[1], a.xyz[2],
                a.occ, a.b, a.element))
        if multi:
            lines.append('ENDMDL')
    lines.append('END')
    return '\n'.join(lines) + '\n'


def cif_text(models, block='MADE_UP'):
    cols = ['group_PDB', 'id', 'type_symbol', 'label_atom_id', 'label_alt_id', 'label_comp_id', 'label_asym_id',
            'label_seq_id', 'pdbx_PDB_ins_code', 'Cartn_x', 'Cartn_y', 'Cartn_z', 'occupancy', 'B_iso_or_equiv',
            'auth_seq_id', 'auth_comp_id', 'auth_asym_id', 'auth_atom_id', 'pdbx_PDB_model_num']
    lines = ['data_%s' % block, '#', 'loop_'] + ['_atom_site.%s' % c for c in cols]
    serial = 0
    for mi, atoms in enumerate(models):
        for a in atoms:
            serial += 1
            lines.append('%s %d %s %s %s %s %s %s %s %.3f %.3f %.3f %.2f %.2f %d %s %s %s %d' % (
                a.group, serial, a.element, a.name, a.alt or '.', a.res, a.chain + ('W' if a.res == 'HOH' else ''),
                a.seq if a.group == 'ATOM' else '.', a.ins or '?', a.xyz[0], a.xyz[1], a.xyz[2], a.occ, a.b, a.seq,
                a.res, a.chain, a.name, mi + 1))
    lines.append('#')
    return '\n'.join(lines) + '\n'
