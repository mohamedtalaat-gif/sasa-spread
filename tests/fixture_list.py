"""The made-up structures of the tests and the hostile files, defined once: the script that writes them and the tests read this."""
from . import synth

# name -> (arguments of synth.structure, number of models, formats written)
VALID = {}
for _i, (_seed, _res) in enumerate([(101, 15), (102, 20), (103, 25), (104, 30), (105, 35), (106, 40), (107, 50), (108, 60), (109, 80), (110, 100)]):
    VALID['plain_%02d' % (_i + 1)] = (dict(seed=_seed, residues=_res), 1, ('pdb',))
VALID['ligand_01'] = (dict(seed=201, residues=40, ligand=True), 1, ('pdb', 'cif'))
VALID['ligand_02'] = (dict(seed=202, residues=50, ligand=True, heme=True), 1, ('pdb',))
VALID['ligand_03'] = (dict(seed=203, residues=60, ligand=True, heme=True, waters=10), 1, ('pdb',))
VALID['ligand_04'] = (dict(seed=204, residues=30, heme=True), 1, ('pdb',))
VALID['water_01'] = (dict(seed=301, residues=40, waters=25), 1, ('pdb', 'cif'))
VALID['water_02'] = (dict(seed=302, residues=25, waters=12, ligand=True), 1, ('pdb',))
VALID['hydrogen_01'] = (dict(seed=401, residues=30, hydrogens=40), 1, ('pdb',))
VALID['hydrogen_02'] = (dict(seed=402, residues=45, hydrogens=60, waters=6), 1, ('pdb',))
VALID['altloc_01'] = (dict(seed=501, residues=40, altlocs=8), 1, ('pdb', 'cif'))
VALID['altloc_02'] = (dict(seed=502, residues=50, altlocs=12, ligand=True), 1, ('pdb',))
VALID['chains_01'] = (dict(seed=601, residues=30, chains=2), 1, ('pdb', 'cif'))
VALID['chains_02'] = (dict(seed=602, residues=20, chains=3, ligand=True), 1, ('pdb',))
VALID['metal_01'] = (dict(seed=701, residues=35, zinc=True), 1, ('pdb',))
VALID['metal_02'] = (dict(seed=702, residues=35, sodium=True, zinc=True, waters=5), 1, ('pdb',))
VALID['models_01'] = (dict(seed=801, residues=25, ligand=True), 2, ('pdb', 'cif'))
VALID['everything'] = (dict(seed=901, residues=60, ligand=True, heme=True, zinc=True, sodium=True, waters=15, hydrogens=30,
                            altlocs=6, chains=2), 2, ('pdb', 'cif'))


def build(name):
    """The models of a valid fixture: a list of lists of synth.Atom."""
    kwargs, models, _ = VALID[name]
    atoms = synth.structure(**kwargs)
    return [atoms] + [synth.jitter(atoms, kwargs['seed'] + k) for k in range(1, models)]


def text(name, fmt):
    models = build(name)
    return synth.pdb_text(models) if fmt == 'pdb' else synth.cif_text(models)


def filename(name, fmt):
    return '%s.%s' % (name, fmt)
