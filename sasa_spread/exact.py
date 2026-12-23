"""
The exact area. The part of the sphere of one atom that lies outside the spheres of its neighbours is bounded by arcs of
circles, one circle for each neighbour that cuts the sphere. On the unit sphere the area of a region is the integral of
(1 - cos(theta)) d(phi) along its boundary (Stokes), where theta and phi are the polar and the azimuthal angle about any
axis, provided the region does not contain the pole that the axis points away from. I choose that pole at the point of
the sphere that lies farthest from every circle, I find the arcs that bound the covered part (the vertices are the
intersections of two circles, an arc is exposed when its midpoint lies in no other cap), and I integrate along each
arc in closed form. There is no sampling and no slicing. The result is the same for any order of the atoms, for any
shift and for any turn of the structure, up to the rounding of the arithmetic. MIT licence.
"""
import math

import numpy as np

from .errors import Refusal

TWO_PI = 2.0 * math.pi
_MIN_MARGIN = 1e-7        # the pole must lie at least this far (radian) from every circle
_CHUNK = 50000            # most elements of one working array


def _dedupe(C, A):
    """Drop a cap that equals an earlier one (same centre direction, same angular radius)."""
    k = len(A)
    if k < 2:
        return C, A
    dc = np.abs(C[:, None, :] - C[None, :, :]).max(axis=2)
    da = np.abs(A[:, None] - A[None, :])
    same = (dc < 1e-12) & (da < 1e-12)
    drop = np.zeros(k, dtype=bool)
    for j in range(k):
        if same[j, :j].any():
            drop[j] = True
    return C[~drop], A[~drop]


def _frames(C):
    """For each unit vector c, two unit vectors e1 and e2 with e1 x e2 = c."""
    axis = np.zeros_like(C)
    axis[np.arange(len(C)), np.argmin(np.abs(C), axis=1)] = 1.0
    e1 = np.cross(C, axis)
    e1 /= np.sqrt((e1 * e1).sum(axis=1))[:, None]
    e2 = np.cross(C, e1)
    return e1, e2


def _dot3(P, Q):
    """Dot products of all rows of P with all rows of Q, summed in a fixed order: shape (len(P), len(Q))."""
    return (P[:, None, 0] * Q[None, :, 0] + P[:, None, 1] * Q[None, :, 1]) + P[:, None, 2] * Q[None, :, 2]


def _phi(tau, k):
    """The antiderivative of the half-angle substitution, continuous in tau: atan(k tan(tau/2)) with its branches joined."""
    return np.arctan2(k * np.sin(tau / 2.0), np.cos(tau / 2.0)) + TWO_PI * np.round(tau / (2.0 * TWO_PI))


def unit_area(C, A):
    """
    The area of the unit sphere outside the caps with centre directions C (shape (k, 3)) and angular radii A (shape (k,)),
    each cap smaller than the sphere and none inside another cap entirely or equal to it.
    """
    k = len(A)
    if k == 0:
        return 4.0 * math.pi
    cosA = np.cos(A)
    sinA = np.sin(A)
    # the pole: the point, among the centres of the caps and their opposite points, that lies farthest from every circle
    cand = np.concatenate([C, -C])
    B = np.arccos(np.clip(_dot3(cand, C), -1.0, 1.0))
    margin = np.abs(B - A[None, :]).min(axis=1)
    best = int(np.argmax(margin))
    if margin[best] < _MIN_MARGIN:
        raise Refusal('degenerate-geometry', reason='no point of the sphere lies far enough from every circle',
                      margin=float(margin[best]))
    pole = cand[best]
    covered_pole = bool((B[best] < A).any())
    axis = -pole
    e1, e2 = _frames(C)
    # the vertices: the points where the circle of cap j meets the circle of cap l, as angles around circle j
    G = np.clip(_dot3(C, C), -1.0, 1.0)
    sin_g = np.sqrt(np.maximum(0.0, 1.0 - G * G))
    den = sinA[:, None] * sin_g
    ok = den > 1e-14
    np.fill_diagonal(ok, False)
    q = np.where(ok, (cosA[None, :] - cosA[:, None] * G) / np.where(ok, den, 1.0), 2.0)
    ok &= (q > -1.0) & (q < 1.0)
    xi = np.arctan2(_dot3(e2, C), _dot3(e1, C))
    half = np.arccos(np.clip(q, -1.0, 1.0))
    angles = np.concatenate([np.mod(xi + half, TWO_PI), np.mod(xi - half, TWO_PI)], axis=1)
    valid = np.concatenate([ok, ok], axis=1)
    angles = np.where(valid, angles, np.inf)
    angles.sort(axis=1)
    nv = valid.sum(axis=1)
    # the arcs between consecutive vertices, the last one going round through 2 pi; a circle without vertex is one arc
    t1 = angles.copy()
    t2 = np.empty_like(t1)
    t2[:, :-1] = angles[:, 1:]
    t2[:, -1] = np.inf
    rows = np.nonzero(nv > 0)[0]
    t2[rows, nv[rows] - 1] = angles[rows, 0] + TWO_PI
    free = np.nonzero(nv == 0)[0]
    t1[free, 0] = 0.0
    t2[free, 0] = TWO_PI
    col = np.arange(t1.shape[1])[None, :]
    arc = col < np.maximum(nv, 1)[:, None]
    t1 = np.where(arc, t1, 0.0)
    t2 = np.where(arc, t2, 0.0)
    # an arc is exposed (it bounds the covered part) when its midpoint lies inside no other cap; the circles are taken in
    # groups so that the working arrays stay small for any number of caps
    tm = 0.5 * (t1 + t2)
    exposed = np.zeros(t1.shape, dtype=bool)
    step = max(1, _CHUNK // (2 * k * k))
    for s in range(0, k, step):
        e = min(k, s + step)
        c, sn = np.cos(tm[s:e]), np.sin(tm[s:e])
        px = cosA[s:e, None] * C[s:e, None, 0] + sinA[s:e, None] * (c * e1[s:e, None, 0] + sn * e2[s:e, None, 0])
        py = cosA[s:e, None] * C[s:e, None, 1] + sinA[s:e, None] * (c * e1[s:e, None, 1] + sn * e2[s:e, None, 1])
        pz = cosA[s:e, None] * C[s:e, None, 2] + sinA[s:e, None] * (c * e1[s:e, None, 2] + sn * e2[s:e, None, 2])
        dots = (px[:, :, None] * C[None, None, :, 0] + py[:, :, None] * C[None, None, :, 1]) + pz[:, :, None] * C[None, None, :, 2]
        inside = dots > cosA[None, None, :]
        inside[np.arange(e - s), :, np.arange(s, e)] = False
        exposed[s:e] = arc[s:e] & ~inside.any(axis=2)
    if not exposed.any():
        return 0.0 if covered_pole else 4.0 * math.pi
    # the integral of (1 - cos(theta)) d(phi) along each exposed arc, counterclockwise about the cap centre
    cz = (C[:, 0] * axis[0] + C[:, 1] * axis[1]) + C[:, 2] * axis[2]
    e1z = (e1[:, 0] * axis[0] + e1[:, 1] * axis[1]) + e1[:, 2] * axis[2]
    e2z = (e2[:, 0] * axis[0] + e2[:, 1] * axis[1]) + e2[:, 2] * axis[2]
    t0 = np.arctan2(e2z, e1z)
    psi = np.arctan2(np.sqrt(e1z * e1z + e2z * e2z), cz)          # angle between the cap centre and the axis
    cp = np.cos(0.5 * (A + psi))
    cm = np.cos(0.5 * (A - psi))
    kk = np.abs(cp) / cm
    sign = np.where(cp >= 0.0, 1.0, -1.0)
    tau1 = t1 - t0[:, None]
    tau2 = t2 - t0[:, None]
    arc_integral = -cosA[:, None] * (t2 - t1) + 2.0 * sign[:, None] * (_phi(tau2, kk[:, None]) - _phi(tau1, kk[:, None]))
    total = float(np.sum(arc_integral[exposed]))
    area = -total if covered_pole else 4.0 * math.pi - total
    return min(4.0 * math.pi, max(0.0, area))


def sphere_area(ci, ri, centres, radii):
    """The area of the sphere (ci, ri) outside the spheres (centres, radii), in the units of the input squared."""
    v = centres - ci
    d = np.sqrt((v[:, 0] * v[:, 0] + v[:, 1] * v[:, 1]) + v[:, 2] * v[:, 2])
    if (d + ri <= radii).any():
        return 0.0                                  # the sphere lies inside another sphere
    cut = (d < ri + radii) & ~(d + radii <= ri)    # the spheres that cut this one and are not inside it
    if not cut.any():
        return 4.0 * math.pi * ri * ri
    d, v, rj = d[cut], v[cut], radii[cut]
    C = v / d[:, None]
    A = np.arccos(np.clip((ri * ri + d * d - rj * rj) / (2.0 * ri * d), -1.0, 1.0))
    C, A = _dedupe(C, A)
    return ri * ri * unit_area(C, A)


def exact_areas(xyz, radii, neighbour_lists):
    """The exact area of every atom: an array of length len(radii)."""
    out = np.empty(len(radii))
    for i in range(len(radii)):
        nb = neighbour_lists[i]
        out[i] = sphere_area(xyz[i], radii[i], xyz[nb], radii[nb]) if len(nb) else 4.0 * math.pi * radii[i] * radii[i]
    return out
