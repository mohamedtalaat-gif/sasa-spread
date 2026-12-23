"""
The radius tables. A table has a name and a version, and its radii are written out below, so its hash is the hash of the
values that a run used. An atom whose radius the table does not hold is refused; there is no default radius.
Overrides given by the user become part of the table and of its hash. MIT licence.
"""
import hashlib
import json
import re

from structure_check.rules import ELEMENTS

from .errors import Refusal
from .protor_data import PROTOR
from .rules import BOUNDS

# Element radii in Angstrom. Bondi, J Phys Chem 68:441-451 (1964), for H, C, N, O, F, P, S, Cl, Br, I, Na, Mg, K, Ni,
# Cu and Zn, and Mantina et al., J Phys Chem A 113:5806-5812 (2009), for Ca. Deuterium takes the radius of hydrogen.
# Iron, manganese, cobalt and the other metals are not in these sources, so a run that holds one is refused until the
# radius is given with an override.
BONDI_MANTINA = {
    'H': 1.20, 'D': 1.20, 'C': 1.70, 'N': 1.55, 'O': 1.52, 'F': 1.47, 'P': 1.80, 'S': 1.80, 'CL': 1.75, 'BR': 1.85,
    'I': 1.98, 'NA': 2.27, 'MG': 1.73, 'K': 2.75, 'CA': 2.31, 'NI': 1.63, 'CU': 1.40, 'ZN': 1.39,
}

TABLES = {
    'bondi-mantina': {
        'version': 1,
        'source': 'Bondi 1964 and Mantina et al. 2009, by element',
        'element': BONDI_MANTINA,
        'typed': {},
    },
    'protor': {
        'version': 1,
        'source': 'ProtOr of Tsai et al. 1999 for the 20 standard residues by residue and atom name, as FreeSASA 2.2.1 '
                  'assigns it; every other atom takes its element radius from bondi-mantina',
        'element': BONDI_MANTINA,
        'typed': PROTOR,
    },
}

_ELEMENTS = frozenset(e.upper() for e in ELEMENTS)
_VALUE = re.compile(r'[0-9]{1,2}(\.[0-9]{1,4})?')
_RESIDUE = re.compile(r'[A-Za-z0-9]{1,3}')
_ATOM = re.compile(r"[A-Za-z0-9'*\"]{1,4}")


def _bad(text, why):
    return Refusal('bad-option', option='radius', value=str(text)[:40], reason=why)


def parse_override(text):
    """'FE=2.0' is a radius for an element, 'HEM:FE=2.0' a radius for one atom name of one residue name."""
    if not isinstance(text, str):
        raise _bad(text, 'not text')
    left, sep, value = text.partition('=')
    if not sep or not _VALUE.fullmatch(value):
        raise _bad(text, 'the form is ELEMENT=value or RESIDUE:ATOM=value, value in Angstrom with at most four decimals')
    radius = float(value)
    lo, hi = BOUNDS['radius']
    if not lo <= radius <= hi:
        raise _bad(text, 'the radius must be from %s to %s Angstrom' % (lo, hi))
    if ':' in left:
        res, _, atom = left.partition(':')
        if not _RESIDUE.fullmatch(res) or not _ATOM.fullmatch(atom):
            raise _bad(text, 'the residue name or the atom name is not of the allowed form')
        return ('typed', res.upper(), atom.upper()), radius
    if left.upper() not in _ELEMENTS or len(left) > 2:
        raise _bad(text, 'not an element symbol')
    return ('element', left.upper()), radius


class Table:
    """A radius table with the overrides of one run. `lookup` gives the radius and the rule that gave it."""

    def __init__(self, name, overrides=()):
        if name not in TABLES:
            raise Refusal('bad-option', option='radii', value=str(name)[:40], reason='the tables are: ' + ', '.join(sorted(TABLES)))
        base = TABLES[name]
        self.name = name
        self.version = base['version']
        self.source = base['source']
        self.element = dict(base['element'])
        self.typed = {r: dict(a) for r, a in base['typed'].items()}
        self.override_element = {}
        self.override_typed = {}
        if isinstance(overrides, (str, bytes)) or overrides is None:
            raise _bad(overrides, 'the overrides are a list of texts')
        for text in overrides:
            key, radius = parse_override(text)
            target = self.override_element if key[0] == 'element' else self.override_typed
            k = key[1] if key[0] == 'element' else '%s:%s' % (key[1], key[2])
            if k in target:
                raise _bad(text, 'the same override is given twice')
            target[k] = radius

    def description(self):
        """The effective table as plain data: what is hashed, and what is written into a report."""
        return {
            'name': self.name, 'version': self.version, 'element': self.element, 'typed': self.typed,
            'override_element': self.override_element, 'override_typed': self.override_typed,
        }

    def sha256(self):
        text = json.dumps(self.description(), sort_keys=True, separators=(',', ':'), ensure_ascii=True)
        return hashlib.sha256(text.encode('ascii')).hexdigest()

    def lookup(self, res_name, atom_name, element):
        """(radius, rule) with rule 'override', 'typed' or 'element', or None when the table has no entry."""
        r = res_name.upper()
        a = atom_name.upper()
        e = element.upper()
        v = self.override_typed.get('%s:%s' % (r, a))
        if v is not None:
            return v, 'override'
        v = self.override_element.get(e)
        if v is not None:
            return v, 'override'
        v = self.typed.get(r, {}).get(a)
        if v is not None:
            return v, 'typed'
        v = self.element.get(e)
        if v is not None:
            return v, 'element'
        return None


def assign(atoms, table):
    """The radius of every atom, in atom order, and how many atoms took each rule. Raises Refusal('no-radius')."""
    radii = []
    rules = {'override': 0, 'typed': 0, 'element': 0}
    missing = {}
    for a in atoms:
        found = table.lookup(a.res_name, a.key[-2], a.element)
        if found is None:
            k = '%s %s %s' % (a.res_name, a.key[-2], a.element)
            missing[k] = missing.get(k, 0) + 1
            continue
        radii.append(found[0])
        rules[found[1]] += 1
    if missing:
        examples = sorted(missing)[:10]
        raise Refusal('no-radius', table=table.name, atoms=sum(missing.values()), kinds=len(missing),
                      examples=['%s (%d atoms)' % (k, missing[k]) for k in examples])
    return radii, rules
