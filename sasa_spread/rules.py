"""
The fixed values of sasa-spread: the version, the defaults, the bounds, the names the selection rules use and the closed
list of refusal codes. Everything here that decides a number is part of the hash that every report carries. MIT licence.
"""

VERSION = '1.0.0'

TOOL = 'sasa-spread'

# What a number of this tool is. It is written into every report next to the number.
QUANTITY = {
    'name': 'solvent-accessible surface area',
    'unit': 'A^2',
    'definition': (
        'The area of the surface that the centre of a rolling sphere of the probe radius traces around the selected '
        'atoms, counted for each atom as the part of its sphere (van der Waals radius plus probe radius) that lies '
        'outside the spheres of all other selected atoms. Every selected atom takes part in the surface of every other, '
        'so the area of a chain or of a ligand is the area it has in the presence of all the others.'),
}

DEFAULTS = {
    'method': 'sampled',
    'probe': 1.4,
    'points': 2000,
    'rotations': 16,
    'seed': 1,
    'radii': 'bondi-mantina',
    'model': None,
    'altloc': 'first',
    'hydrogens': 'remove',
    'waters': 'remove',
    'groups': 'chain',
    'preview': False,
}

METHODS = ('sampled', 'exact')
ALTLOCS = ('first', 'refuse')
HYDROGENS = ('remove', 'keep')
WATERS_OPTION = ('remove', 'keep')
GROUPS = ('none', 'chain', 'residue', 'atom')

# The bounds of the options. A sampled area needs the points and the rotations below to carry a spread that can be
# trusted; with `preview` the lower bounds fall away and the report says that it is a preview.
BOUNDS = {
    'probe': (0.0, 5.0),
    'points': (2000, 100000),
    'rotations': (16, 256),
    'points_preview': (1, 100000),
    'rotations_preview': (1, 256),
    'seed': (0, 2 ** 63 - 1),
    'model': (1, 2 ** 31 - 1),
    'radius': (0.5, 5.0),
}

# Limits of what one run accepts. A larger structure is refused and not cut.
LIMITS = {
    'max_atoms': 200000,
    'max_groups': 50000,
    # Work, counted from the contacts of the atoms before any area is computed: for the sampled method the number of
    # overlapping pairs times the points times the rotations, for the exact method the sum over atoms of the cube of the
    # number of neighbours. I measured about 2.6e-9 s and 1.1e-8 s a unit on my Mac, so a run at the limit takes under
    # ten minutes there.
    'max_sampled_work': 200000000000,
    'max_exact_work': 40000000000,
}

# Two selected atoms closer than this are refused: the sphere of one would lie on the sphere of the other.
MIN_DISTANCE = 0.1

# Residue names of water. They are removed by default and counted.
WATERS = ('HOH', 'WAT', 'H2O', 'DOD', 'TIP3', 'SOL')

# The element symbols of hydrogen and of its heavy isotope.
HYDROGEN = ('H', 'D')

POINT_SET = 'golden-spiral'
ROTATION_LAW = 'unit quaternion of four normal numbers, Box-Muller on random.Random(seed).random(), uniform on SO(3)'
SUM_RULE = 'math.fsum of the areas of the atoms of a group, for each rotation, then mean and standard deviation over rotations'

# Closed list of refusal codes. A report holds the code, this sentence and the values found, nothing else.
CODES = {
    'structure-refused': 'The structure file was refused by the strict reader; its report is attached.',
    'bad-option': 'An option has a value that is not allowed.',
    'model-not-found': 'The model asked for is not in the file.',
    'altloc-present': 'The structure has alternate locations and the option asks to refuse them.',
    'empty-selection': 'No atom is left after the selection rules.',
    'no-radius': 'An atom of the selection has no radius in the table.',
    'atoms-coincide': 'Two atoms of the selection are closer than 0.1 Angstrom.',
    'too-many-atoms': 'The selection has more atoms than the limit.',
    'too-many-groups': 'The groups to list are more than the limit.',
    'too-much-work': 'The work the run needs, counted from the contacts of the atoms, is more than the limit.',
    'degenerate-geometry': 'The exact method met a configuration it cannot treat within its tolerance.',
}

# What a run never does. It is written into every report.
NOT_DONE = [
    {'id': 'partial occupancy', 'reason': 'every selected atom counts as a whole atom whatever its occupancy'},
    {'id': 'hydrogen placement', 'reason': 'hydrogens that the file does not hold are not added'},
    {'id': 'symmetry mates', 'reason': 'only the atoms of the file are present, not their neighbours in the crystal'},
    {'id': 'solvent model', 'reason': 'a rolling sphere of one radius, no water structure and no electrostatics'},
    {'id': 'molecular surface', 'reason': 'the surface is the accessible one, not the solvent-excluded one'},
]
