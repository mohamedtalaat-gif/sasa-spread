"""
The neighbour lists. Two atoms are neighbours when their spheres overlap, that is when the distance of the centres is
less than the sum of the two radii. The search uses a grid of cells as wide as the largest pair of radii, so only the 27
cells around an atom are looked at. Atoms closer than MIN_DISTANCE are refused. MIT licence.
"""
import numpy as np

from .errors import Refusal
from .rules import MIN_DISTANCE


def neighbours(xyz, radii):
    """One sorted array of atom indices for each atom, and nothing for the atom itself."""
    n = len(radii)
    cell = float(2.0 * radii.max())
    low = xyz.min(axis=0)
    idx = np.floor((xyz - low) / cell).astype(np.int64)
    cells = {}
    for i in range(n):
        cells.setdefault((int(idx[i, 0]), int(idx[i, 1]), int(idx[i, 2])), []).append(i)
    cells = {k: np.array(v, dtype=np.int64) for k, v in cells.items()}
    offsets = [(a, b, c) for a in (-1, 0, 1) for b in (-1, 0, 1) for c in (-1, 0, 1)]
    out = []
    close = MIN_DISTANCE * MIN_DISTANCE
    for i in range(n):
        ci = (int(idx[i, 0]), int(idx[i, 1]), int(idx[i, 2]))
        parts = [cells[k] for k in ((ci[0] + a, ci[1] + b, ci[2] + c) for a, b, c in offsets) if k in cells]
        cand = np.concatenate(parts)
        cand = cand[cand != i]
        if len(cand) == 0:
            out.append(cand)
            continue
        d = xyz[cand] - xyz[i]
        d2 = (d[:, 0] * d[:, 0] + d[:, 1] * d[:, 1]) + d[:, 2] * d[:, 2]
        if (d2 < close).any():
            j = int(cand[int(np.argmin(d2))])
            raise Refusal('atoms-coincide', first=min(i, j) + 1, second=max(i, j) + 1,
                          distance=round(float(np.sqrt(d2.min())), 6))
        reach = radii[cand] + radii[i]
        out.append(np.sort(cand[d2 < reach * reach]))
    return out
