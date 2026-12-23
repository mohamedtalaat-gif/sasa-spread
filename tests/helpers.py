"""
Helpers of the tests: paths, spheres written as a structure file, the closed forms for one, two and several spheres, and a
numerical reference that slices a sphere into latitude circles. The reference and the closed forms share no code with the
package. MIT licence.
"""
import json
import math
import os
import random

import numpy as np

import sasa_spread
from . import synth

HERE = os.path.dirname(os.path.abspath(__file__))
FIX = os.path.join(HERE, 'fixtures')
REFERENCE = os.path.join(HERE, 'reference', 'freesasa.json')


def fixture(path):
    with open(os.path.join(FIX, path), 'rb') as f:
        return f.read()


def reference():
    with open(REFERENCE) as f:
        return json.load(f)


def spheres_pdb(spheres):
    """
    A PDB text with one atom for every sphere (x, y, z, radius in Angstrom), all in one made-up residue. Returns the text and
    the list of radius overrides that give every atom its radius.
    """
    atoms, overrides = [], []
    for i, (x, y, z, r) in enumerate(spheres):
        name = 'C%d' % (i + 1)
        atoms.append(synth.Atom('HETATM', name, 'C', 'LIG', 'A', 1, [x, y, z]))
        overrides.append('LIG:%s=%s' % (name, ('%.4f' % r).rstrip('0').rstrip('.') if r != int(r) else '%.1f' % r))
    return synth.pdb_text([atoms]).encode('ascii'), overrides


def areas_of(spheres, probe=0.0, method='exact', **options):
    """The area of every sphere, from the package. For the sampled method also the report."""
    data, overrides = spheres_pdb(spheres)
    report, detail = sasa_spread.analyze(data, radius=overrides, probe=probe, method=method, groups='none', **options)
    assert report['verdict'] == 'computed', report['problems']
    return report, detail


def cap_area(big, other, d):
    """The area of the sphere of radius `big` that lies inside the sphere of radius `other` at distance d."""
    if d >= big + other:
        return 0.0
    if d <= abs(big - other):
        return 4 * math.pi * big * big if big <= other else 0.0
    cos_alpha = (big * big + d * d - other * other) / (2 * big * d)
    return 2 * math.pi * big * big * (1 - cos_alpha)


def two_spheres(r1, r2, d):
    """The exposed area of each of two spheres of radius r1 and r2 whose centres are d apart."""
    full1, full2 = 4 * math.pi * r1 * r1, 4 * math.pi * r2 * r2
    return full1 - cap_area(r1, r2, d), full2 - cap_area(r2, r1, d)


def slice_area(centres, radii, i, slices=20000):
    """
    The exposed area of sphere i by integration over latitude circles: on each circle the covered part is the union of the
    arcs that the other spheres cut out, found with sorted end points. It uses no code of the package.
    """
    c = np.asarray(centres, dtype=float)
    r = np.asarray(radii, dtype=float)
    ci, ri = c[i], r[i]
    theta = (np.arange(slices) + 0.5) * (math.pi / slices)
    ct, st = np.cos(theta), np.sin(theta)
    intervals = []                      # per other sphere: (start, half width) of the covered arc, or full / none
    starts, halves = [], []
    for j in range(len(r)):
        if j == i:
            continue
        v = c[j] - ci
        d = float(np.linalg.norm(v))
        if d >= ri + r[j]:
            continue
        if d + ri <= r[j]:
            return 0.0
        if d + r[j] <= ri:
            continue
        u = v / d
        cos_a = (ri * ri + d * d - r[j] * r[j]) / (2 * ri * d)
        rho = math.hypot(u[0], u[1])
        psi = math.atan2(u[1], u[0])
        with np.errstate(divide='ignore', invalid='ignore'):
            q = (cos_a - ct * u[2]) / (st * rho) if rho > 1e-12 else np.where(ct * u[2] > cos_a, -2.0, 2.0)
        half = np.where(q <= -1, math.pi, np.where(q >= 1, 0.0, np.arccos(np.clip(q, -1, 1))))
        starts.append(np.full(slices, psi))
        halves.append(half)
    if not starts:
        return 4 * math.pi * ri * ri
    starts, halves = np.array(starts).T, np.array(halves).T          # (slices, others)
    covered = np.zeros(slices)
    two_pi = 2 * math.pi
    lo = np.mod(starts - halves, two_pi)
    hi = lo + 2 * halves
    full = (halves >= math.pi - 1e-15).any(axis=1)
    # the end points on the circle, sorted; each gap between two neighbours is covered or not as a whole
    ends = np.concatenate([np.mod(lo, two_pi), np.mod(hi, two_pi)], axis=1)
    ends.sort(axis=1)
    nxt = np.concatenate([ends[:, 1:], ends[:, :1] + two_pi], axis=1)
    mid = 0.5 * (ends + nxt)
    gap = nxt - ends
    inside = np.zeros(mid.shape, dtype=bool)
    for k in range(lo.shape[1]):
        a = lo[:, k:k + 1]
        offset = np.mod(mid - a, two_pi)
        inside |= offset < (2 * halves[:, k:k + 1])
    covered = (gap * inside).sum(axis=1)
    covered = np.where(full, two_pi, np.minimum(covered, two_pi))
    # an arc that has no end point on the circle (empty) leaves the whole circle uncovered; handled by the sums above
    return float(((two_pi - covered) * st).sum() * (math.pi / slices) * ri * ri)


def random_spheres(seed, count, spread=6.0, low=1.0, high=2.4, apart=0.9):
    """A seeded cluster of spheres (x, y, z, radius), no two centres closer than `apart`."""
    rng = random.Random(seed)
    out = []
    while len(out) < count:
        p = [rng.uniform(-spread, spread) for _ in range(3)]
        if all(math.dist(p, q[:3]) >= apart for q in out):
            out.append((round(p[0], 3), round(p[1], 3), round(p[2], 3), round(rng.uniform(low, high), 2)))
    return out


def areas_of_refused(spheres, probe=0.0, **options):
    """The report and detail of a run that is expected to be refused."""
    data, overrides = spheres_pdb(spheres)
    return sasa_spread.analyze(data, radius=overrides, probe=probe, method='exact', groups='none', **options)
