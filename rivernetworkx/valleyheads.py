"""Valley heads from tangential curvature along flow paths.

The valley head is where unconcentrated hillslope flow converges into a valley:
the hillslope -> valley boundary, upstream of the channel head. Walking down a
flow path from its crest, it is the uppermost node at which the tangential
(across-flow) curvature of the smoothed surface exceeds a threshold and stays
above it. On four lidar sites (dev/divide_heads/results/PROCESS_DOMAINS.md) this
marker sat on the slope-area rollover in the median, where the curvature
sign-change markers sat one to two and a half decades of drainage area above it.

Pure numpy on a :mod:`rivernetworkx.dreich` flow-info dict; SciPy is imported
lazily for the Gaussian smoothing. Every length is in map units, so that one
set of parameters means the same thing on DEMs of different cell size.

Parameters are choices, not results. The defaults are those of the prototype
(``dev/divide_heads/transition_zone.py``) at its 1 m cell size: smoothing 1.5 m,
threshold 0.10 per m (Pelletier, 2013), a 7 m running mean along the path, and
a 6 m reach of which 0.6 must stay above the threshold.
"""
import numpy as np

from . import dreich as _D

__all__ = ['tangential_curvature', 'valley_profile', 'uppermost_sustained',
           'valley_heads']


def tangential_curvature(z, cellsize, smoothing_length=1.5):
    """Tangential curvature [1/length] of a Gaussian-smoothed surface, by
    centered differences; positive where flow converges (valleys).

    ``z`` is a 2-D array with NaN where there is no data; ``smoothing_length``
    is the Gaussian's standard deviation in map units (0: no smoothing). NaN
    cells are set to the mean elevation before smoothing, as in the prototype,
    so values within a few smoothing lengths of missing data are not to be
    trusted."""
    z = np.asarray(z, dtype=float)
    ok = np.isfinite(z)
    zs = np.where(ok, z, np.nanmean(z))
    if smoothing_length > 0:
        from scipy.ndimage import gaussian_filter
        zs = gaussian_filter(zs, smoothing_length / cellsize)
    gy, gx = np.gradient(zs, cellsize)
    fxx = np.gradient(gx, cellsize, axis=1)
    fyy = np.gradient(gy, cellsize, axis=0)
    fxy = np.gradient(gx, cellsize, axis=0)
    p = gx ** 2 + gy ** 2
    return (fxx * gy ** 2 - 2 * fxy * gx * gy + fyy * gx ** 2) / (p * np.sqrt(1 + p) + 1e-12)


def valley_profile(fi, source, trib_frac=0.2):
    """Nodes of the flow path through ``source``, from its crest down to the
    first tributary junction below it.

    The crest is the node upstream of ``source`` that is farthest from the
    outlet. The junction is the first node below ``source`` whose drainage area
    steps up by at least ``trib_frac`` of the area just above it; the path ends
    on that node, or on the outlet where there is none. Needs ``ncontrib``,
    ``SVector``, and ``fd`` in ``fi``."""
    recv, ncon = fi['recv'], fi['ncontrib']
    cur = _D._find_farthest_upslope(fi, int(source))
    path = [cur]
    below = cur == int(source)
    while True:
        nx = int(recv[cur])
        if nx == cur:
            break
        path.append(nx)
        if below and ncon[nx] - ncon[cur] - 1 >= trib_frac * ncon[cur]:
            break
        cur = nx
        below = below or cur == int(source)
    return np.array(path)


def uppermost_sustained(mask, reach, frac=0.6):
    """Index of the first True in ``mask``, after index 0, from which at least
    ``frac`` of the next ``reach`` values (itself included) are True; -1 if
    there is none."""
    n = len(mask)
    for i in range(1, n):
        if mask[i] and np.mean(mask[i:min(n, i + reach)]) >= frac:
            return i
    return -1


def valley_heads(fi, tcurv, sources, threshold=0.10, along_length=7.0,
                 sustain_length=6.0, frac=0.6, trib_frac=0.2):
    """Valley head on the flow path through each of ``sources``.

    ``tcurv`` is the tangential curvature raster (:func:`tangential_curvature`)
    on the grid ``fi`` was built from. Along each :func:`valley_profile` the
    curvature is averaged over ``along_length`` (a running mean, of at least
    one node; NaN counts as zero) and the head is the uppermost node at which
    the average exceeds ``threshold`` with ``frac`` of the following
    ``sustain_length`` above it too. Lengths are divided by the cell size to
    give node counts.

    Returns a dict of arrays, one entry per source: ``source``; ``head`` (node,
    -1 where no node qualifies); ``crest``; ``end`` (the profile's last node);
    ``index`` (the head's place on its profile, -1 if none); ``n`` (profile
    length in nodes). Two sources whose paths share a head each report it."""
    res = fi['res']
    k = max(1, int(round(along_length / res)))
    reach = max(1, int(round(sustain_length / res)))
    tc = np.asarray(tcurv)[fi['row_of'], fi['col_of']]
    sources = np.asarray(sources, dtype=np.int64)
    out = {key: np.full(sources.size, -1, dtype=np.int64)
           for key in ('head', 'crest', 'end', 'index', 'n')}
    out['source'] = sources
    for m, s in enumerate(sources.tolist()):
        path = valley_profile(fi, s, trib_frac)
        v = tc[path]
        sm = np.convolve(np.where(np.isfinite(v), v, 0.0), np.ones(k) / k, mode='same')
        i = uppermost_sustained(sm > threshold, reach, frac)
        out['crest'][m], out['end'][m], out['n'][m] = path[0], path[-1], path.size
        if i >= 0:
            out['head'][m], out['index'][m] = path[i], i
    return out
