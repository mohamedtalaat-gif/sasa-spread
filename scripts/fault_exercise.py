"""
The fault exercise. I made 156 changes to the package by hand, each one in one place (a limit, a table value, a sign, a
comparison made inclusive, a cell of the search left out, a sum made plain), and ran the tests on a copy with that one change.
A fault is caught when a test fails or errors. The tests of the time and of the memory and the tests of the README are left
out, because they measure a machine and a text. Run it from the root of the repository, with the interpreter that runs the
tests and with structure-check importable:

    python scripts/fault_exercise.py faults.json            # all faults, eight at a time
    python scripts/fault_exercise.py faults.json 3 17 40    # only the faults with these numbers

It prints one line for each fault (caught, SURVIVED, NOMATCH when the place is not in the source any more, TIMEOUT) and the
count of each. MIT licence.
"""
import collections
import concurrent.futures
import json
import os
import shutil
import subprocess
import sys
import tempfile

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
LEFT_OUT = ('test_budget.py', 'test_readme.py')
WORKERS = 8

# (file of the package, the text to change, the text to put in its place, what the fault is)
F = [
 # ---------------------------------------------------------------- rules.py
 ('rules.py', "    'probe': 1.4,\n    'points'", "    'probe': 1.5,\n    'points'", 'the default probe 1.5 A'),
 ('rules.py', "    'points': 2000,\n", "    'points': 1999,\n", 'the default of 1999 points'),
 ('rules.py', "    'rotations': 16,\n    'seed': 1,", "    'rotations': 15,\n    'seed': 1,", 'the default of 15 rotations'),
 ('rules.py', "    'seed': 1,\n", "    'seed': 2,\n", 'the default seed 2'),
 ('rules.py', "    'method': 'sampled',\n", "    'method': 'exact',\n", 'the default method exact'),
 ('rules.py', "    'hydrogens': 'remove',\n    'waters'", "    'hydrogens': 'keep',\n    'waters'", 'hydrogens kept by default'),
 ('rules.py', "    'waters': 'remove',\n    'groups'", "    'waters': 'keep',\n    'groups'", 'waters kept by default'),
 ('rules.py', "    'altloc': 'first',\n", "    'altloc': 'refuse',\n", 'alternate locations refused by default'),
 ('rules.py', "    'groups': 'chain',\n", "    'groups': 'none',\n", 'no groups by default'),
 ('rules.py', "    'points': (2000, 100000),", "    'points': (1999, 100000),", 'the lowest number of points 1999'),
 ('rules.py', "    'points': (2000, 100000),", "    'points': (2000, 100001),", 'the highest number of points 100001'),
 ('rules.py', "    'rotations': (16, 256),", "    'rotations': (15, 256),", 'the lowest number of rotations 15'),
 ('rules.py', "    'rotations': (16, 256),", "    'rotations': (16, 257),", 'the highest number of rotations 257'),
 ('rules.py', "    'points_preview': (1, 100000),", "    'points_preview': (0, 100000),", 'a preview with no point'),
 ('rules.py', "    'rotations_preview': (1, 256),", "    'rotations_preview': (0, 256),", 'a preview with no rotation'),
 ('rules.py', "    'probe': (0.0, 5.0),", "    'probe': (0.0, 5.5),", 'the largest probe 5.5 A'),
 ('rules.py', "    'probe': (0.0, 5.0),", "    'probe': (0.1, 5.0),", 'a probe of zero refused'),
 ('rules.py', "    'seed': (0, 2 ** 63 - 1),", "    'seed': (1, 2 ** 63 - 1),", 'a seed of zero refused'),
 ('rules.py', "    'seed': (0, 2 ** 63 - 1),", "    'seed': (0, 2 ** 63),", 'a seed of 2 to the 63 accepted'),
 ('rules.py', "    'radius': (0.5, 5.0),", "    'radius': (0.4, 5.0),", 'a radius of 0.4 A accepted'),
 ('rules.py', "    'radius': (0.5, 5.0),", "    'radius': (0.5, 5.1),", 'a radius of 5.1 A accepted'),
 ('rules.py', "    'model': (1, 2 ** 31 - 1),", "    'model': (0, 2 ** 31 - 1),", 'model 0 accepted'),
 ('rules.py', "MIN_DISTANCE = 0.1", "MIN_DISTANCE = 0.2", 'atoms closer than 0.2 A refused'),
 ('rules.py', "MIN_DISTANCE = 0.1", "MIN_DISTANCE = 0.05", 'atoms closer than 0.05 A refused'),
 ('rules.py', "WATERS = ('HOH', 'WAT', 'H2O', 'DOD', 'TIP3', 'SOL')", "WATERS = ('HOH', 'WAT', 'H2O', 'TIP3', 'SOL')", 'DOD is not water'),
 ('rules.py', "WATERS = ('HOH', 'WAT', 'H2O', 'DOD', 'TIP3', 'SOL')", "WATERS = ('HOH', 'WAT', 'H2O', 'DOD', 'TIP3')", 'SOL is not water'),
 ('rules.py', "WATERS = ('HOH', 'WAT', 'H2O', 'DOD', 'TIP3', 'SOL')", "WATERS = ('HOH', 'H2O', 'DOD', 'TIP3', 'SOL')", 'WAT is not water'),
 ('rules.py', "HYDROGEN = ('H', 'D')", "HYDROGEN = ('H',)", 'deuterium is not hydrogen'),
 ('rules.py', "POINT_SET = 'golden-spiral'", "POINT_SET = 'fibonacci'", 'the point set renamed in the rules'),
 ('rules.py', "'no-radius': 'An atom of the selection has no radius in the table.'", "'no-radius': 'An atom has no radius.'", 'the sentence of a code changed'),
 ('rules.py', "    'max_atoms': 200000,", "    'max_atoms': 200001,", 'the atom limit 200001'),
 ('rules.py', "    'max_groups': 50000,", "    'max_groups': 50001,", 'the group limit 50001'),
 ('rules.py', "VERSION = '1.0.0'", "VERSION = '1.0.1'", 'the version differs from the metadata'),
 # ---------------------------------------------------------------- radii.py
 ('radii.py', "'C': 1.70,", "'C': 1.71,", 'carbon 1.71 A'),
 ('radii.py', "'N': 1.55,", "'N': 1.56,", 'nitrogen 1.56 A'),
 ('radii.py', "'O': 1.52,", "'O': 1.53,", 'oxygen 1.53 A'),
 ('radii.py', "'S': 1.80,", "'S': 1.81,", 'sulfur 1.81 A'),
 ('radii.py', "'H': 1.20,", "'H': 1.10,", 'hydrogen 1.10 A'),
 ('radii.py', "'D': 1.20,", "'D': 1.10,", 'deuterium 1.10 A'),
 ('radii.py', "'CL': 1.75,", "'CL': 1.76,", 'chlorine 1.76 A'),
 ('radii.py', "'ZN': 1.39,", "'ZN': 1.40,", 'zinc 1.40 A'),
 ('radii.py', "'NA': 2.27,", "'NA': 2.28,", 'sodium 2.28 A'),
 ('radii.py', "'version': 1,\n        'source': 'Bondi", "'version': 2,\n        'source': 'Bondi", 'the version of bondi-mantina'),
 ('radii.py', "_VALUE = re.compile(r'[0-9]{1,2}(\\.[0-9]{1,4})?')", "_VALUE = re.compile(r'[0-9]{1,2}(\\.[0-9]{1,5})?')", 'five decimals in an override'),
 ('radii.py', "_VALUE = re.compile(r'[0-9]{1,2}(\\.[0-9]{1,4})?')", "_VALUE = re.compile(r'[0-9]{1,2}(\\.[0-9]{1,4})*')", 'an override with several points'),
 ('radii.py', "if not lo <= radius <= hi:", "if not lo < radius < hi:", 'the bounds of an override are open'),
 ('radii.py', "            if k in target:", "            if False:", 'the same override twice accepted'),
 ('radii.py', "v = self.override_typed.get('%s:%s' % (r, a))", "v = None", 'a typed override ignored'),
 ('radii.py', "v = self.override_element.get(e)", "v = None", 'an element override ignored'),
 ('radii.py', "v = self.typed.get(r, {}).get(a)", "v = None", 'the typed table ignored'),
 ('radii.py', "return v, 'typed'", "return v, 'element'", 'a typed radius counted as element'),
 ('radii.py', "rules[found[1]] += 1", "rules['element'] += 1", 'every radius counted as element'),
 ('radii.py', "    if missing:", "    if len(missing) > 1:", 'a single missing radius is let through'),
 ('radii.py', "text = json.dumps(self.description(), sort_keys=True,", "text = json.dumps(self.description(), sort_keys=False,", 'the table hashed without sorting'),
 ('radii.py', "'name': self.name, 'version': self.version,", "'name': self.name,", 'the version left out of the table hash'),
 ('radii.py', "'override_element': self.override_element, 'override_typed': self.override_typed,", "'override_element': self.override_element,", 'typed overrides left out of the table hash'),
 ('radii.py', "if left.upper() not in _ELEMENTS or len(left) > 2:", "if left.upper() not in _ELEMENTS and False:", 'any word is an element'),
 ('radii.py', "        if not _RESIDUE.fullmatch(res) or not _ATOM.fullmatch(atom):", "        if False:", 'any residue and atom name allowed'),
 ('protor_data.py', "'CA': 1.88", "'CA': 1.87", 'ProtOr: one alpha carbon radius changed'),
 ('protor_data.py', "'SG': 1.77", "'SG': 1.88", 'ProtOr: the sulfur of cysteine changed'),
 ('protor_data.py', "'OXT': 1.46", "'OXT': 1.42", 'ProtOr: a terminal oxygen changed'),
 # ---------------------------------------------------------------- select.py
 ('select.py', "if hydrogens == 'remove' and a.element in HYDROGEN:", "if a.element in HYDROGEN:", 'hydrogens always removed'),
 ('select.py', "elif waters == 'remove' and a.res_name in WATERS:", "elif a.res_name in WATERS:", 'waters always removed'),
 ('select.py', "elif a.alt and a.alt != first_alt[residue_of(a)]:", "elif a.alt and a.alt != 'A':", 'the location A always kept'),
 ('select.py', "first_alt.setdefault(residue_of(a), a.alt)", "first_alt[residue_of(a)] = a.alt", 'the last location of a residue kept'),
 ('select.py', "return atom.key[:-2]", "return atom.key[:-1]", 'the location decided by atom and not by residue'),
 ('select.py', "if altloc == 'refuse' and first_alt:", "if altloc == 'refuse':", 'refuse refuses a file with none'),
 ('select.py', "    if model is None:\n        return models[0]", "    if model is None:\n        return models[-1]", 'the last model by default'),
 ('select.py', "if m and m[0].model == model:", "if m and m[0].model != model:", 'the wrong model picked'),
 ('select.py', "    if not kept:", "    if len(kept) < 2:", 'one atom is an empty selection'),
 # ---------------------------------------------------------------- geometry.py
 ('geometry.py', "cell = float(2.0 * radii.max())", "cell = float(radii.max())", 'cells too small'),
 ('geometry.py', "for a in (-1, 0, 1) for b in (-1, 0, 1) for c in (-1, 0, 1)", "for a in (0, 1) for b in (-1, 0, 1) for c in (-1, 0, 1)", 'the cells before in x not searched'),
 ('geometry.py', "out.append(np.sort(cand[d2 < reach * reach]))", "out.append(np.sort(cand[d2 <= reach * reach]))", 'touching spheres are neighbours'),
 ('geometry.py', "out.append(np.sort(cand[d2 < reach * reach]))", "out.append(cand[d2 < reach * reach])", 'neighbours not sorted'),
 ('geometry.py', "close = MIN_DISTANCE * MIN_DISTANCE", "close = MIN_DISTANCE", 'the closest allowed distance is the square root'),
 ('geometry.py', "reach = radii[cand] + radii[i]", "reach = radii[cand] + radii[i] + 0.01", 'neighbours reach 0.01 A farther'),
 # ---------------------------------------------------------------- sampling.py
 ('sampling.py', "GOLDEN_ANGLE = math.pi * (3.0 - math.sqrt(5.0))", "GOLDEN_ANGLE = math.pi * (3.0 - math.sqrt(4.0))", 'a wrong golden angle'),
 ('sampling.py', "z = 1.0 - (2.0 * i + 1.0) / n", "z = 1.0 - 2.0 * i / n", 'points start at the pole'),
 ('sampling.py', "phi = i * GOLDEN_ANGLE", "phi = (i + 1) * GOLDEN_ANGLE", 'the spiral turned by one step'),
 ('sampling.py', "r = math.sqrt(-2.0 * math.log(1.0 - u1))", "r = math.sqrt(-2.0 * math.log(u1 + 1e-300))", 'the radius of the normal pair from u1'),
 ('sampling.py', "t = 2.0 * math.pi * u2", "t = math.pi * u2", 'half of the angle range of the normal pair'),
 ('sampling.py', "(1.0 - 2.0 * (y * y + z * z), 2.0 * (x * y - z * w), 2.0 * (x * z + y * w)),", "(1.0 - 2.0 * (y * y + z * z), 2.0 * (x * y + z * w), 2.0 * (x * z + y * w)),", 'a sign wrong in a rotation matrix'),
 ('sampling.py', "(2.0 * (x * z - y * w), 2.0 * (y * z + x * w), 1.0 - 2.0 * (x * x + y * y)),", "(2.0 * (x * z - y * w), 2.0 * (y * z + x * w), 1.0 - 2.0 * (x * x + z * z)),", 'a diagonal term wrong in a rotation matrix'),
 ('sampling.py', "    rng = random.Random(seed)", "    rng = random.Random(seed + 1)", 'the seed shifted by one'),
 ('sampling.py', "xs.append((m[0][0] * px + m[0][1] * py) + m[0][2] * pz)", "xs.append((m[0][0] * px + m[1][0] * py) + m[0][2] * pz)", 'a matrix element read from the wrong place'),
 ('sampling.py', "ys.append((m[1][0] * px + m[1][1] * py) + m[1][2] * pz)", "ys.append((m[1][0] * px + m[1][1] * py) - m[1][2] * pz)", 'a sign wrong when the points are turned'),
 ('sampling.py', "threshold = (ri * ri + d2 - radii[nb] * radii[nb]) / (2.0 * ri)", "threshold = (ri * ri + d2 + radii[nb] * radii[nb]) / (2.0 * ri)", 'the sign of the neighbour radius in the threshold'),
 ('sampling.py', "threshold = (ri * ri + d2 - radii[nb] * radii[nb]) / (2.0 * ri)", "threshold = (ri * ri + d2 - radii[nb] * radii[nb]) / ri", 'the threshold twice as large'),
 ('sampling.py', "out[i, :] = count\n", "out[i, :] = count - 1\n", 'an atom without neighbours loses a point'),
 ('sampling.py', "exposed[s:e] = ~(dots > threshold).any(axis=1)", "exposed[s:e] = ~(dots > threshold).all(axis=1)", 'a point is buried only when all neighbours cover it'),
 ('sampling.py', "dots += np.multiply.outer(Z[s:e], dz)", "dots += np.multiply.outer(Y[s:e], dz)", 'z taken from y'),
 # ---------------------------------------------------------------- exact.py
 ('exact.py', "same = (dc < 1e-12) & (da < 1e-12)", "same = (dc < 1e-12) | (da < 1e-12)", 'caps equal when only one of centre and radius is'),
 ('exact.py', "if (d + ri <= radii).any():", "if (d + ri < radii).any():", 'a sphere inside another from inside touching is not inside'),
 ('exact.py', "cut = (d < ri + radii) & ~(d + radii <= ri)", "cut = (d < ri + radii)", 'spheres inside this one cut it'),
 ('exact.py', "A = np.arccos(np.clip((ri * ri + d * d - rj * rj) / (2.0 * ri * d), -1.0, 1.0))", "A = np.arccos(np.clip((ri * ri + d * d + rj * rj) / (2.0 * ri * d), -1.0, 1.0))", 'the cap angle from the sum of squares'),
 ('exact.py', "q = np.where(ok, (cosA[None, :] - cosA[:, None] * G)", "q = np.where(ok, (cosA[None, :] + cosA[:, None] * G)", 'the vertex formula with a plus'),
 ('exact.py', "ok &= (q > -1.0) & (q < 1.0)", "ok &= (q >= -1.0) & (q <= 1.0)", 'tangent circles have vertices'),
 ('exact.py', "xi = np.arctan2(_dot3(e2, C), _dot3(e1, C))", "xi = np.arctan2(_dot3(e1, C), _dot3(e2, C))", 'the angle of a neighbour read from the wrong axis'),
 ('exact.py', "np.mod(xi - half, TWO_PI)], axis=1)", "np.mod(xi + half, TWO_PI)], axis=1)", 'both vertices on one side'),
 ('exact.py', "t2[rows, nv[rows] - 1] = angles[rows, 0] + TWO_PI", "t2[rows, nv[rows] - 1] = angles[rows, 0]", 'the last arc does not go round'),
 ('exact.py', "t2[free, 0] = TWO_PI", "t2[free, 0] = math.pi", 'a circle without vertex is half a circle'),
 ('exact.py', "arc = col < np.maximum(nv, 1)[:, None]", "arc = col < nv[:, None]", 'circles without vertex have no arc'),
 ('exact.py', "tm = 0.5 * (t1 + t2)", "tm = t1", 'the arc tested at its start'),
 ('exact.py', "inside[np.arange(e - s), :, np.arange(s, e)] = False", "pass", 'an arc tested against its own cap'),
 ('exact.py', "return 0.0 if covered_pole else 4.0 * math.pi", "return 4.0 * math.pi if covered_pole else 0.0", 'covered and free swapped'),
 ('exact.py', "margin = np.abs(B - A[None, :]).min(axis=1)", "margin = np.abs(B - A[None, :]).max(axis=1)", 'the pole farthest from the farthest circle'),
 ('exact.py', "covered_pole = bool((B[best] < A).any())", "covered_pole = bool((B[best] < A).all())", 'the pole covered only if all caps cover it'),
 ('exact.py', "axis = -pole", "axis = pole", 'the axis toward the pole'),
 ('exact.py', "cp = np.cos(0.5 * (A + psi))", "cp = np.cos(0.5 * (A - psi))", 'the half angles swapped'),
 ('exact.py', "kk = np.abs(cp) / cm", "kk = cp / cm", 'the sign of the ratio taken twice'),
 ('exact.py', "sign = np.where(cp >= 0.0, 1.0, -1.0)", "sign = np.ones_like(cp)", 'the sign of the half angle ignored'),
 ('exact.py', "+ TWO_PI * np.round(tau / (2.0 * TWO_PI))", "", 'the branches of the arctangent not joined'),
 ('exact.py', "arc_integral = -cosA[:, None] * (t2 - t1) +", "arc_integral = cosA[:, None] * (t2 - t1) +", 'the cosine term with the wrong sign'),
 ('exact.py', "area = -total if covered_pole else 4.0 * math.pi - total", "area = total if covered_pole else 4.0 * math.pi - total", 'the sign when the pole is covered'),
 ('exact.py', "return ri * ri * unit_area(C, A)", "return ri * unit_area(C, A)", 'the area not scaled by the square of the radius'),
 ('exact.py', "    if margin[best] < _MIN_MARGIN:", "    if margin[best] < -1.0:", 'a degenerate pole never refused'),
 # ---------------------------------------------------------------- api.py
 ('api.py', "areas = (4.0 * math.pi * expanded * expanded)[:, None]", "areas = (2.0 * math.pi * expanded * expanded)[:, None]", 'the area of a sphere halved'),
 ('api.py', "expanded = vdw + probe", "expanded = vdw + 0.9 * probe", 'the probe 0.9 times'),
 ('api.py', "/ (m - 1))\n    return mean, sd, sd / math.sqrt(m)", "/ m)\n    return mean, sd, sd / math.sqrt(m)", 'the standard deviation with n'),
 ('api.py', "return mean, sd, sd / math.sqrt(m)", "return mean, sd, sd / m", 'the standard error divided by m'),
 ('api.py', "    if m < 2:\n        return mean, None, None", "    if m < 3:\n        return mean, None, None", 'two rotations have no spread'),
 ('api.py', "sums = [math.fsum(areas[idx, r]) for r in range(m)]", "sums = [float(areas[idx, r].sum()) for r in range(m)]", 'a plain sum instead of the exact one'),
 ('api.py', "mean = math.fsum(per_rotation) / m", "mean = sum(per_rotation) / m", 'a plain sum of the rotations'),
 ('api.py', "total = {'value': round(math.fsum(areas[:, 0]), digits), 'exact': True}", "total = {'value': round(float(areas[:, 0].sum()), digits), 'exact': True}", 'a plain sum of the exact areas'),
 ('api.py', "        digits = 4\n", "        digits = 3\n", 'sampled areas rounded to three decimals'),
 ('api.py', "        if len(atoms) > lim['max_atoms']:", "        if len(atoms) >= lim['max_atoms']:", 'a selection of exactly the limit refused'),
 ('api.py', "        if work > cap:", "        if work >= cap:", 'work of exactly the limit refused'),
 ('api.py', "int(sizes.sum()) * points * rotations", "int(sizes.sum()) * points", 'the work without the rotations'),
 ('api.py', "            if len(order) >= limit:", "            if len(order) > limit:", 'one group more than the limit'),
 ('api.py', "if not isinstance(preview, bool):", "if False:", 'a preview that is not true or false accepted'),
 ('api.py', "if not _is_int(v) or v < 1:", "if not _is_int(v) or v < 0:", 'a limit of zero accepted'),
 ('api.py', "if isinstance(radius, (str, bytes)):", "if False:", 'a text of overrides split into letters'),
 ('api.py', "return isinstance(v, int) and not isinstance(v, bool)", "return isinstance(v, int)", 'true accepted as a whole number'),
 ('api.py', "    return isinstance(v, (int, float)) and not isinstance(v, bool) and math.isfinite(v)", "    return isinstance(v, (int, float)) and not isinstance(v, bool)", 'nan and infinity accepted as numbers'),
 ('api.py', "'input_sha256': _hash(data),", "'input_sha256': _hash(data[:-1]),", 'the input hash misses a byte'),
 ('api.py', "'input_bytes': len(data),", "'input_bytes': len(data) + 1,", 'the input size one too large'),
 ('api.py', "        report['selection'] = dict(counts, elements=", "        report['selection'] = dict(counts, extra=0, elements=", 'an extra field in the selection'),
 ('api.py', "'not_done': rules.NOT_DONE,", "'not_done': [],", 'what is not done left out'),
 ('api.py', "if structure_report is not None and problem is not None and problem.code == 'structure-refused':", "if False:", 'the report of the reader left out'),
 ('api.py', "e.detail['first'] = atoms[e.detail['first'] - 1].line", "e.detail['first'] = e.detail['first']", 'coincident atoms named by position'),
 ('api.py', "    if kind == 'chain':\n        return str(k[0])", "    if kind == 'chain':\n        return str(k[0]).lower()", 'chain names in lower case'),
 # ---------------------------------------------------------------- cli.py
 ('cli.py', "            status = max(status, 2)", "            status = max(status, 1)", 'an unreadable file gives 1'),
 ('cli.py', "            status = max(status, 1)\n    return status", "            status = max(status, 0)\n    return status", 'a refusal gives 0'),
 ('cli.py', "def _number(x):\n    return '%.2f' % x", "def _number(x):\n    return '%.1f' % x", 'one decimal in the text'),
 ('cli.py', "        value = '%.4f' % t['value']", "        value = '%.2f' % t['value']", 'two decimals for the exact area'),
 ('cli.py', "radii['sha256'][:12]", "radii['sha256'][:8]", 'a shorter hash prefix'),
 ('cli.py', "', PREVIEW' if p['preview'] else ''", "''", 'a preview not marked in the text'),
 ('cli.py', "hydrogens='keep' if args.keep_hydrogens else 'remove'", "hydrogens='keep' if not args.keep_hydrogens else 'remove'", 'the hydrogen option reversed'),
 ('cli.py', "waters='keep' if args.keep_waters else 'remove'", "waters='remove'", 'keep-waters ignored'),
 ('cli.py', "options['limits'] = {'max_atoms': args.max_atoms}", "pass", 'max-atoms ignored'),
 ('cli.py', "if report['verdict'] != 'computed':\n            status = max(status, 1)", "if False:\n            status = max(status, 1)", 'refusals never give 1'),
 ('cli.py', "out.write(json.dumps(report, sort_keys=True, indent=2, ensure_ascii=True) + '\\n')", "out.write(json.dumps(report, indent=2, ensure_ascii=True) + '\\n')", 'the json not sorted'),
 # ---------------------------------------------------------------- report.py
 ('report.py', "return json.dumps(obj, sort_keys=True, separators=(',', ':'), ensure_ascii=True).encode('ascii')", "return json.dumps(obj, separators=(',', ':'), ensure_ascii=True).encode('ascii')", 'keys not sorted in the canonical form'),
 ('report.py', "return json.dumps(obj, sort_keys=True, separators=(',', ':'), ensure_ascii=True).encode('ascii')", "return json.dumps(obj, sort_keys=True, ensure_ascii=True).encode('ascii')", 'spaces in the canonical form'),
 ('report.py', "'sum_rule': rules.SUM_RULE,", "", 'the sum rule left out of the hash of the rules'),
 ('report.py', "'tables': {name: Table(name).sha256() for name in sorted(TABLES)},", "'tables': {},", 'the tables left out of the hash of the rules'),
]


def run_one(i):
    name, old, new, what = F[i]
    work = tempfile.mkdtemp(prefix='fault')
    try:
        copy = os.path.join(work, 'copy')
        shutil.copytree(ROOT, copy, ignore=shutil.ignore_patterns('.git', '__pycache__', '*.egg-info', 'dist', 'build'))
        path = os.path.join(copy, 'sasa_spread', name)
        with open(path, encoding='utf-8') as f:
            text = f.read()
        if old not in text:
            return i, 'NOMATCH', what
        with open(path, 'w', encoding='utf-8') as f:
            f.write(text.replace(old, new, 1))
        tests = sorted('tests.' + n[:-3] for n in os.listdir(os.path.join(copy, 'tests'))
                       if n.startswith('test_') and n.endswith('.py') and n not in LEFT_OUT)
        env = dict(os.environ)
        env['PYTHONPATH'] = os.pathsep.join([copy] + [p for p in env.get('PYTHONPATH', '').split(os.pathsep) if p and p != ROOT])
        env['PYTHONDONTWRITEBYTECODE'] = '1'
        env['OMP_NUM_THREADS'] = '1'
        try:
            p = subprocess.run([sys.executable, '-m', 'unittest', '-f'] + tests, cwd=copy, env=env, capture_output=True, text=True, timeout=1200)
        except subprocess.TimeoutExpired:
            return i, 'TIMEOUT', what
        if p.returncode == 0:
            return i, 'SURVIVED', what
        first = [line for line in p.stderr.splitlines() if line.startswith(('FAIL:', 'ERROR:'))][:1]
        return i, 'caught', what + ' | ' + (first[0] if first else p.stderr.strip().splitlines()[-1][:100])
    finally:
        shutil.rmtree(work, ignore_errors=True)


def main(argv):
    out = argv[1]
    only = [int(a) for a in argv[2:]] or range(len(F))
    results = {}
    with concurrent.futures.ThreadPoolExecutor(max_workers=WORKERS) as pool:
        for i, verdict, what in pool.map(run_one, only):
            results[i] = (verdict, what)
            print(i, verdict, '|', what, flush=True)
    with open(out, 'w', encoding='utf-8') as f:
        json.dump({str(k): v for k, v in results.items()}, f, indent=1)
    print(dict(collections.Counter(v for v, _ in results.values())), 'of', len(results))


if __name__ == '__main__':
    main(sys.argv)
