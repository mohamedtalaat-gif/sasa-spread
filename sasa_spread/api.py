"""
The entry points. `analyze` reads the bytes of a structure with the strict reader, applies the selection rules, assigns
radii from a named table, and computes the surface area of every selected atom, sampled with a spread or exact. It
returns the report and the numbers behind it. `compute` returns the report only. A run that cannot be carried out
is refused and never repaired: the report says why. MIT licence.
"""
import hashlib
import math

import numpy as np
import structure_check as sc
from structure_check.rules import DEFAULT_LIMITS as READER_LIMITS

from . import rules
from .errors import Refusal
from .exact import exact_areas
from .geometry import neighbours
from .radii import Table, assign
from .report import rules_sha256
from .sampling import exposed_counts, golden_points
from .sampling import rotations as make_rotations
from .select import select

VERSION = rules.VERSION


def _is_int(v):
    return isinstance(v, int) and not isinstance(v, bool)


def _is_real(v):
    return isinstance(v, (int, float)) and not isinstance(v, bool) and math.isfinite(v)


def _bad(option, value, reason):
    return Refusal('bad-option', option=option, value=str(value)[:40], reason=reason)


def _options(method, probe, points, rotations_, seed, radii, radius, model, altloc, hydrogens, waters, groups, preview, limits):
    """The options checked and filled in; raises Refusal('bad-option') for the first one that is not allowed."""
    if not isinstance(preview, bool):
        raise _bad('preview', preview, 'true or false')
    if method not in rules.METHODS:
        raise _bad('method', method, 'one of ' + ', '.join(rules.METHODS))
    if not _is_real(probe) or not rules.BOUNDS['probe'][0] <= probe <= rules.BOUNDS['probe'][1]:
        raise _bad('probe', probe, 'a number from %s to %s Angstrom' % rules.BOUNDS['probe'])
    suffix = '_preview' if preview else ''
    if method == 'sampled':
        lo, hi = rules.BOUNDS['points' + suffix]
        if not _is_int(points) or not lo <= points <= hi:
            raise _bad('points', points, 'a whole number from %d to %d%s' % (lo, hi, '' if preview else ' (below that only with preview)'))
        lo, hi = rules.BOUNDS['rotations' + suffix]
        if not _is_int(rotations_) or not lo <= rotations_ <= hi:
            raise _bad('rotations', rotations_, 'a whole number from %d to %d%s' % (lo, hi, '' if preview else ' (below that only with preview)'))
        lo, hi = rules.BOUNDS['seed']
        if not _is_int(seed) or not lo <= seed <= hi:
            raise _bad('seed', seed, 'a whole number from %d to %d' % (lo, hi))
    if model is not None:
        lo, hi = rules.BOUNDS['model']
        if not _is_int(model) or not lo <= model <= hi:
            raise _bad('model', model, 'a whole number from %d to %d' % (lo, hi))
    for name, value, allowed in (('altloc', altloc, rules.ALTLOCS), ('hydrogens', hydrogens, rules.HYDROGENS),
                                 ('waters', waters, rules.WATERS_OPTION), ('groups', groups, rules.GROUPS)):
        if value not in allowed:
            raise _bad(name, value, 'one of ' + ', '.join(allowed))
    if not isinstance(radii, str):
        raise _bad('radii', radii, 'the name of a table')
    lim = dict(rules.LIMITS)
    for k, v in (limits or {}).items():
        if k not in lim:
            raise _bad('limits', k, 'unknown limit')
        if not _is_int(v) or v < 1:
            raise _bad('limits', '%s=%s' % (k, v), 'a positive whole number')
        lim[k] = v
    if isinstance(radius, (str, bytes)):
        raise _bad('radius', radius, 'a list of texts such as FE=2.0')
    table = Table(radii, list(radius or ()))
    return table, lim


def _hash(data):
    return hashlib.sha256(data).hexdigest()


def _clean(v):
    """An option as it may appear in a report: a plain number, text, true, false or null, never an arbitrary object."""
    if v is None or isinstance(v, (bool, str)):
        return v if not isinstance(v, str) else v[:40]
    if _is_int(v):
        return v
    if isinstance(v, float) and math.isfinite(v):
        return v
    return str(v)[:40]


def _parameters(opts, table, lim):
    sampled = opts['method'] == 'sampled'
    given = opts['radius'] if isinstance(opts['radius'], list) else []
    return {
        'method': _clean(opts['method']), 'probe': _clean(opts['probe']),
        'points': _clean(opts['points']) if sampled else None,
        'rotations': _clean(opts['rotations']) if sampled else None,
        'seed': _clean(opts['seed']) if sampled else None,
        'point_set': rules.POINT_SET if sampled else None,
        'rotation_law': rules.ROTATION_LAW if sampled else None,
        'radii': _clean(table.name if table is not None else opts['radii']),
        'radius': sorted(str(r)[:40] for r in given),
        'model': _clean(opts['model']), 'altloc': _clean(opts['altloc']), 'hydrogens': _clean(opts['hydrogens']),
        'waters': _clean(opts['waters']), 'groups': _clean(opts['groups']), 'preview': _clean(opts['preview']),
        'limits': lim,
    }


def _problem(refusal):
    return dict(refusal.detail, code=refusal.code, message=rules.CODES[refusal.code])


def _group_id(atom, kind, fmt):
    k = atom.key
    if kind == 'chain':
        return str(k[0])
    if fmt == 'pdb':
        res = '%s:%d%s:%s' % (k[0], k[1], k[2], atom.res_name)
    else:
        number = k[2] if k[2] is not None else k[1]
        res = '%s:%s%s:%s' % (k[0], '' if number is None else number, k[3], atom.res_name)
    return res if kind == 'residue' else '%s:%s' % (res, k[-2])


def _groups(atoms, kind, fmt, limit):
    """The groups in the order in which they first appear: a list of (id, indices into atoms)."""
    if kind == 'none':
        return []
    order = {}
    for i, a in enumerate(atoms):
        gid = _group_id(a, kind, fmt)
        if gid not in order:
            if len(order) >= limit:
                raise Refusal('too-many-groups', kind=kind, limit=limit)
            order[gid] = []
        order[gid].append(i)
    return list(order.items())


def _stats(per_rotation):
    """Mean, standard deviation (n - 1) and standard error of the mean of a list of floats."""
    m = len(per_rotation)
    mean = math.fsum(per_rotation) / m
    if m < 2:
        return mean, None, None
    sd = math.sqrt(math.fsum((v - mean) ** 2 for v in per_rotation) / (m - 1))
    return mean, sd, sd / math.sqrt(m)


def _sampled_entry(areas, idx, digits):
    """Mean, sd and sem of the sum of the areas of the atoms idx, taken over the rotations (columns of `areas`)."""
    m = areas.shape[1]
    if len(idx) == 1:
        sums = [float(v) for v in areas[idx[0]]]
    else:
        sums = [math.fsum(areas[idx, r]) for r in range(m)]
    mean, sd, sem = _stats(sums)
    return {'mean': round(mean, digits), 'sd': None if sd is None else round(sd, digits),
            'sem': None if sem is None else round(sem, digits)}


def analyze(data, fmt=None, *, method=rules.DEFAULTS['method'], probe=rules.DEFAULTS['probe'], points=rules.DEFAULTS['points'],
            rotations=rules.DEFAULTS['rotations'], seed=rules.DEFAULTS['seed'], radii=rules.DEFAULTS['radii'], radius=(),
            model=rules.DEFAULTS['model'], altloc=rules.DEFAULTS['altloc'], hydrogens=rules.DEFAULTS['hydrogens'],
            waters=rules.DEFAULTS['waters'], groups=rules.DEFAULTS['groups'], preview=rules.DEFAULTS['preview'],
            limits=None, structure_limits=None, _matrices=None):
    """
    Returns (report, detail). `detail` holds the atoms and the numbers behind the report (areas of every atom for every
    rotation) and is None for a refused run. `_matrices` is for the tests: the rotations to use instead of the seeded ones.
    """
    if not isinstance(data, (bytes, bytearray)):
        raise TypeError('data must be bytes')
    data = bytes(data)
    opts = {'method': method, 'probe': probe, 'points': points, 'rotations': rotations, 'seed': seed, 'radii': radii,
            'radius': list(radius) if isinstance(radius, (list, tuple)) else radius, 'model': model, 'altloc': altloc,
            'hydrogens': hydrogens, 'waters': waters, 'groups': groups, 'preview': preview}
    table = None
    lim = dict(rules.LIMITS)
    structure_report = None
    try:
        table, lim = _options(method, probe, points, rotations, seed, radii, radius, model, altloc, hydrogens, waters,
                              groups, preview, limits)
        try:
            structure_report, models = sc.analyze(data, fmt, structure_limits)
        except ValueError as e:
            raise _bad('structure_limits', structure_limits, str(e))
        if models is None:
            raise Refusal('structure-refused', problems=structure_report['problem_count'])
        atoms, counts = select(models, model, altloc, hydrogens, waters)
        if len(atoms) > lim['max_atoms']:
            raise Refusal('too-many-atoms', atoms=len(atoms), limit=lim['max_atoms'])
        vdw, assigned = assign(atoms, table)
        group_list = _groups(atoms, groups, structure_report['format'], lim['max_groups'])
        xyz = np.array([a.xyz() for a in atoms], dtype=np.float64)
        vdw = np.array(vdw, dtype=np.float64)
        expanded = vdw + probe
        try:
            nb = neighbours(xyz, expanded)
        except Refusal as e:
            if e.code == 'atoms-coincide':
                e.detail['first'] = atoms[e.detail['first'] - 1].line
                e.detail['second'] = atoms[e.detail['second'] - 1].line
                e.detail['lines'] = True
            raise
        digits = 4
        sizes = np.array([len(x) for x in nb], dtype=np.int64)
        if method == 'sampled':
            work, cap = int(sizes.sum()) * points * rotations, lim['max_sampled_work']
        else:
            work, cap = int((sizes ** 3).sum()), lim['max_exact_work']
        if work > cap:
            raise Refusal('too-much-work', method=method, work=work, limit=cap)
        if method == 'sampled':
            pts = golden_points(points)
            mats = _matrices if _matrices is not None else make_rotations(seed, rotations)
            counts_matrix = exposed_counts(xyz, expanded, nb, mats, pts)
            areas = (4.0 * math.pi * expanded * expanded)[:, None] * counts_matrix / float(points)
            members = areas.shape[1]
            mean_per_atom = areas.mean(axis=1)
        else:
            areas = exact_areas(xyz, expanded, nb)[:, None]
            members = 1
            counts_matrix = None
            mean_per_atom = areas[:, 0]
            digits = 6
        result = _result(method, areas, group_list, groups, members, points, digits)
        report = _report('computed', data, structure_report, opts, table, lim, counts, assigned, result, atoms,
                         problem=None)
        detail = {'atoms': atoms, 'xyz': xyz, 'vdw': vdw, 'expanded': expanded, 'neighbours': nb, 'areas': areas,
                  'counts': counts_matrix, 'mean': mean_per_atom, 'groups': group_list}
        return report, detail
    except Refusal as e:
        report = _report('refused', data, structure_report, opts, table, lim, None, None, None, None, problem=e)
        e.report = report
        return report, None


def _result(method, areas, group_list, kind, members, points, digits):
    n = areas.shape[0]
    everything = list(range(n))
    if method == 'sampled':
        total = _sampled_entry(areas, everything, digits)
        total.update({'rotations': members, 'points': points})
        items = [dict(_sampled_entry(areas, idx, digits), id=gid, atoms=len(idx)) for gid, idx in group_list]
    else:
        total = {'value': round(math.fsum(areas[:, 0]), digits), 'exact': True}
        items = [{'id': gid, 'atoms': len(idx), 'value': round(math.fsum(areas[idx, 0]), digits)} for gid, idx in group_list]
    out = {'unit': rules.QUANTITY['unit'], 'total': total}
    out['groups'] = {'kind': kind, 'items': items}
    return out


def _report(verdict, data, structure_report, opts, table, lim, counts, assigned, result, atoms, problem):
    report = {
        'tool': rules.TOOL, 'verdict': verdict, 'quantity': rules.QUANTITY,
        'parameters': _parameters(opts, table, lim),
        'problems': [_problem(problem)] if problem is not None else [],
        'not_done': rules.NOT_DONE,
    }
    if structure_report is not None and problem is not None and problem.code == 'structure-refused':
        report['structure_report'] = structure_report
    if verdict == 'computed':
        elements = {}
        for a in atoms:
            elements[a.element] = elements.get(a.element, 0) + 1
        report['selection'] = dict(counts, elements={k: elements[k] for k in sorted(elements)})
        report['radii'] = {'table': table.name, 'version': table.version, 'sha256': table.sha256(),
                           'overrides': dict(table.override_element, **table.override_typed), 'assigned_by': assigned}
        report['result'] = result
    structure = None
    if structure_report is not None:
        structure = {'format': structure_report['format'], 'content_sha256': structure_report['content_sha256'],
                     'reader': 'structure-check', 'reader_version': sc.VERSION,
                     'reader_rules_sha256': structure_report['provenance']['rules_sha256']}
    report['provenance'] = {
        'input_sha256': _hash(data), 'input_bytes': len(data), 'structure': structure,
        'radii_sha256': table.sha256() if table is not None else None,
        'rules_sha256': rules_sha256(), 'tool_version': VERSION,
    }
    return report


def compute(data, fmt=None, **options):
    """The report for the bytes of a structure file. A run that cannot be carried out gives a refused report."""
    return analyze(data, fmt, **options)[0]


def compute_file(path, fmt=None, **options):
    """The report for a file on disk. An unreadable file raises OSError."""
    cap = (options.get('structure_limits') or {}).get('max_bytes', READER_LIMITS['max_bytes'])
    with open(path, 'rb') as f:
        data = f.read(cap + 1)
    return compute(data, fmt, **options)
