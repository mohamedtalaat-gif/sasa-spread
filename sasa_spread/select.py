"""
The selection rules. They are stated in the report, and every atom that a rule takes out is counted there.
The order is: model, hydrogen, water, alternate location. An atom is counted under the first rule that takes it out.
MIT licence.
"""
from .errors import Refusal
from .rules import HYDROGEN, WATERS


def pick_model(models, model):
    """The atoms of the model asked for, or of the first model of the file."""
    if model is None:
        return models[0]
    for m in models:
        if m and m[0].model == model:
            return m
    raise Refusal('model-not-found', model=model, models=[m[0].model for m in models if m][:20])


def residue_of(atom):
    """What makes the residue of an atom: the identity of the atom without its name and its alternate location."""
    return atom.key[:-2]


def select(models, model=None, altloc='first', hydrogens='remove', waters='remove'):
    """Returns (atoms, counts). `counts` says how many atoms the model has and how many each rule took out."""
    atoms = pick_model(models, model)
    first_alt = {}
    for a in atoms:
        if a.alt:
            first_alt.setdefault(residue_of(a), a.alt)
    if altloc == 'refuse' and first_alt:
        raise Refusal('altloc-present', residues=len(first_alt),
                      atoms=sum(1 for a in atoms if a.alt), letters=sorted({a.alt for a in atoms if a.alt})[:10])
    kept = []
    removed = {'hydrogen': 0, 'water': 0, 'altloc': 0}
    for a in atoms:
        if hydrogens == 'remove' and a.element in HYDROGEN:
            removed['hydrogen'] += 1
        elif waters == 'remove' and a.res_name in WATERS:
            removed['water'] += 1
        elif a.alt and a.alt != first_alt[residue_of(a)]:
            removed['altloc'] += 1
        else:
            kept.append(a)
    if not kept:
        raise Refusal('empty-selection', atoms_in_model=len(atoms), removed=removed)
    counts = {
        'model': atoms[0].model, 'atoms_in_model': len(atoms), 'selected': len(kept), 'removed': removed,
        'altloc_residues': len(first_alt),
    }
    return kept, counts
