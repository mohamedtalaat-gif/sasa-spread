"""
The command line. Exit code 0 when every file gives an area, 1 when any file is refused, 2 when a file cannot be read or
the options cannot be parsed. The text output always names the method, the probe, the radius table with its hash and, for
a sampled area, the number of points and rotations and the spread. MIT licence.
"""
import argparse
import json
import sys

from structure_check.rules import DEFAULT_LIMITS as READER_LIMITS

from . import rules
from .api import VERSION, compute


def _parser():
    d = rules.DEFAULTS
    p = argparse.ArgumentParser(
        prog='sasa-spread',
        description='Solvent-accessible surface area of a PDB or mmCIF file, sampled with a stated spread or exact.')
    p.add_argument('files', nargs='+', help='structure files; - reads standard input')
    p.add_argument('--method', choices=rules.METHODS, default=d['method'],
                   help='sampled: ensemble of rotated point sets with a spread; exact: analytic area (default %(default)s)')
    p.add_argument('--probe', type=float, default=d['probe'], metavar='A', help='probe radius in Angstrom (default %(default)s)')
    p.add_argument('--points', type=int, default=d['points'], metavar='N',
                   help='test points on each sphere, at least %d (default %%(default)s)' % rules.BOUNDS['points'][0])
    p.add_argument('--rotations', type=int, default=d['rotations'], metavar='M',
                   help='rotated point sets, at least %d (default %%(default)s)' % rules.BOUNDS['rotations'][0])
    p.add_argument('--seed', type=int, default=d['seed'], metavar='S', help='seed of the rotations (default %(default)s)')
    p.add_argument('--radii', default=d['radii'], metavar='TABLE', help='radius table: bondi-mantina or protor (default %(default)s)')
    p.add_argument('--radius', action='append', default=[], metavar='SPEC',
                   help='a radius given here, ELEMENT=value or RESIDUE:ATOM=value in Angstrom, for example FE=2.0; repeatable')
    p.add_argument('--model', type=int, default=d['model'], metavar='N', help='model number (default: the first model of the file)')
    p.add_argument('--altloc', choices=rules.ALTLOCS, default=d['altloc'],
                   help='first: keep the first alternate location of each residue; refuse: refuse a file that has any')
    p.add_argument('--keep-hydrogens', action='store_true', help='keep hydrogen and deuterium atoms (default: remove them)')
    p.add_argument('--keep-waters', action='store_true', help='keep water (default: remove it)')
    p.add_argument('--groups', choices=rules.GROUPS, default=d['groups'], help='sums to list (default %(default)s)')
    p.add_argument('--preview', action='store_true', help='allow fewer points and rotations than the minimum; the report says preview')
    p.add_argument('--format', choices=['pdb', 'mmcif'], default=None, help='the format to read (default: decided by the first record)')
    p.add_argument('--max-atoms', type=int, default=None, metavar='N', help='refuse a selection with more atoms (default %d)' % rules.LIMITS['max_atoms'])
    p.add_argument('--json', action='store_true', help='print the whole report of each file as JSON')
    p.add_argument('--version', action='version', version='sasa-spread ' + VERSION)
    return p


def _number(x):
    return '%.2f' % x


def _lines(name, report, out):
    if report['verdict'] != 'computed':
        q = report['problems'][0]
        out.write('%s: refused, %s: %s\n' % (name, q['code'], q['message']))
        for k in ('option', 'value', 'reason', 'table', 'atoms', 'examples', 'first', 'second', 'distance', 'residues',
                  'letters', 'model', 'models', 'limit', 'kind', 'removed', 'problems'):
            if k in q:
                out.write('  %s: %s\n' % (k, q[k]))
        if 'structure_report' in report:
            for s in report['structure_report']['problems'][:10]:
                where = 'line %d' % s['line'] if s['line'] else 'file'
                out.write('  structure %s: %s: %s\n' % (where, s['code'], s['message']))
        return
    p = report['parameters']
    r = report['result']
    t = r['total']
    radii = report['radii']
    label = '%s%s' % (radii['table'], '+' + ','.join('%s=%s' % kv for kv in sorted(radii['overrides'].items())) if radii['overrides'] else '')
    if p['method'] == 'sampled':
        spread = ('sd %s, sem %s' % (_number(t['sd']), _number(t['sem']))) if t['sd'] is not None else 'one rotation, no spread'
        how = 'sampled, %d rotations of %d points (seed %d), %s%s' % (
            t['rotations'], t['points'], p['seed'], spread, ', PREVIEW' if p['preview'] else '')
        value = _number(t['mean'])
    else:
        how = 'exact'
        value = '%.4f' % t['value']
    out.write('%s: %s A^2 (%s), probe %s A, radii %s sha %s, %d atoms\n' % (
        name, value, how, p['probe'], label, radii['sha256'][:12], report['selection']['selected']))
    for g in r['groups']['items']:
        if p['method'] == 'sampled':
            sd = '' if g['sd'] is None else ', sd %s' % _number(g['sd'])
            out.write('  %s %s: %s A^2%s, %d atoms\n' % (r['groups']['kind'], g['id'], _number(g['mean']), sd, g['atoms']))
        else:
            out.write('  %s %s: %.4f A^2, %d atoms\n' % (r['groups']['kind'], g['id'], g['value'], g['atoms']))
    rem = report['selection']['removed']
    if any(rem.values()):
        out.write('  taken out: %s\n' % ', '.join('%d %s' % (v, k) for k, v in rem.items() if v))


def main(argv=None, stdout=None, stderr=None, stdin=None):
    out = stdout or sys.stdout
    err = stderr or sys.stderr
    args = _parser().parse_args(argv)
    options = dict(method=args.method, probe=args.probe, points=args.points, rotations=args.rotations, seed=args.seed,
                   radii=args.radii, radius=args.radius, model=args.model, altloc=args.altloc,
                   hydrogens='keep' if args.keep_hydrogens else 'remove', waters='keep' if args.keep_waters else 'remove',
                   groups=args.groups, preview=args.preview)
    if args.max_atoms is not None:
        options['limits'] = {'max_atoms': args.max_atoms}
    cap = READER_LIMITS['max_bytes']
    status = 0
    for name in args.files:
        try:
            if name == '-':
                src = stdin or sys.stdin.buffer
                data = src.read(cap + 1)
            else:
                with open(name, 'rb') as f:
                    data = f.read(cap + 1)
        except OSError:
            err.write('%s: the file cannot be read\n' % name)
            status = max(status, 2)
            continue
        report = compute(data, args.format, **options)
        if args.json:
            out.write(json.dumps(report, sort_keys=True, indent=2, ensure_ascii=True) + '\n')
        else:
            _lines(name, report, out)
        if report['verdict'] != 'computed':
            status = max(status, 1)
    return status
