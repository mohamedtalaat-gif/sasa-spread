"""
The sampled area. Every atom has the same set of test points on a unit sphere; the set is turned by a number of random
rotations, which gives an ensemble of areas for the same structure. Turning the points and not the molecule keeps the
neighbour lists. All arithmetic on the points is written out element by element, so the result does not depend on a
matrix library, its threads or the instructions of the processor. MIT licence.
"""
import math
import random

import numpy as np

GOLDEN_ANGLE = math.pi * (3.0 - math.sqrt(5.0))


def golden_points(n):
    """n points of the golden spiral on the unit sphere, as an array of shape (n, 3)."""
    i = np.arange(n, dtype=np.float64)
    z = 1.0 - (2.0 * i + 1.0) / n
    r = np.sqrt(1.0 - z * z)
    phi = i * GOLDEN_ANGLE
    return np.stack([r * np.cos(phi), r * np.sin(phi), z], axis=1)


def rotations(seed, count):
    """`count` rotation matrices, each a tuple of three rows, drawn uniformly from SO(3) from the seed."""
    rng = random.Random(seed)
    out = []
    while len(out) < count:
        g = []
        while len(g) < 4:
            u1 = rng.random()
            u2 = rng.random()
            r = math.sqrt(-2.0 * math.log(1.0 - u1))
            t = 2.0 * math.pi * u2
            g.append(r * math.cos(t))
            g.append(r * math.sin(t))
        w, x, y, z = g
        norm = math.sqrt(w * w + x * x + y * y + z * z)
        if norm < 1e-12:
            continue
        w, x, y, z = w / norm, x / norm, y / norm, z / norm
        out.append((
            (1.0 - 2.0 * (y * y + z * z), 2.0 * (x * y - z * w), 2.0 * (x * z + y * w)),
            (2.0 * (x * y + z * w), 1.0 - 2.0 * (x * x + z * z), 2.0 * (y * z - x * w)),
            (2.0 * (x * z - y * w), 2.0 * (y * z + x * w), 1.0 - 2.0 * (x * x + y * y)),
        ))
    return out


IDENTITY = ((1.0, 0.0, 0.0), (0.0, 1.0, 0.0), (0.0, 0.0, 1.0))


def turned(points, matrices):
    """The points turned by each matrix and stacked: three flat arrays X, Y, Z of length len(matrices) * len(points)."""
    px, py, pz = points[:, 0], points[:, 1], points[:, 2]
    xs, ys, zs = [], [], []
    for m in matrices:
        xs.append((m[0][0] * px + m[0][1] * py) + m[0][2] * pz)
        ys.append((m[1][0] * px + m[1][1] * py) + m[1][2] * pz)
        zs.append((m[2][0] * px + m[2][1] * py) + m[2][2] * pz)
    return np.concatenate(xs), np.concatenate(ys), np.concatenate(zs)


_CHUNK = 50000       # most elements of one working array; this size was the fastest of those measured and keeps the memory at about 10 MB


def exposed_counts(xyz, radii, neighbour_lists, matrices, points):
    """
    For every atom and every rotation, how many of the test points are not inside the sphere of another atom.
    A point of atom i is inside the sphere of atom j when u . d > (R_i^2 + |d|^2 - R_j^2) / (2 R_i), d = c_j - c_i.
    The result has shape (atoms, rotations).
    """
    n = len(radii)
    members = len(matrices)
    count = len(points)
    X, Y, Z = turned(points, matrices)
    total = len(X)
    out = np.empty((n, members), dtype=np.int64)
    for i in range(n):
        nb = neighbour_lists[i]
        if len(nb) == 0:
            out[i, :] = count
            continue
        d = xyz[nb] - xyz[i]
        dx, dy, dz = d[:, 0], d[:, 1], d[:, 2]
        d2 = (dx * dx + dy * dy) + dz * dz
        ri = radii[i]
        threshold = (ri * ri + d2 - radii[nb] * radii[nb]) / (2.0 * ri)
        exposed = np.empty(total, dtype=bool)
        step = max(1, _CHUNK // len(nb))
        for s in range(0, total, step):
            e = min(total, s + step)
            dots = np.multiply.outer(X[s:e], dx)
            dots += np.multiply.outer(Y[s:e], dy)
            dots += np.multiply.outer(Z[s:e], dz)
            exposed[s:e] = ~(dots > threshold).any(axis=1)
        out[i, :] = exposed.reshape(members, count).sum(axis=1)
    return out
