"""A hillslope law from the crest down, a channel law from the bottom up, and
the place where they meet. (Andy, 21 November 2026.)

Two coordinates along one flow path, each of which makes one process domain a
straight line against elevation z:

  chi   = sum of dx * (A_0 / A)^(m/n), upstream from the path's lower end.
          A channel at steady state under stream power is straight in chi-z.
  eta   = sum of dx * a, downstream from the crest, a = A / w the specific
          catchment area [m] (area per unit width of flow). A hillslope at
          steady state under linear diffusion carries a flux per width D S
          that must equal E a, so S = (E / D) a and z_crest - z = (E / D) eta:
          it is straight in eta-z, with slope -E / D. On a planar slope a = x
          and eta = x^2 / 2, the parabola. (Nonlinear diffusion near a
          critical slope bends it; so do changes of material.)

The path is the D8 path from the crest (hp.main_stem) through a field head to
the first cell of drainage area >= A_end. For every split cell i with at
least MIN_SEG cells either side, one line z = b0 + b1 eta is fitted to the
cells above and one line z = c0 + c1 chi to the cells from i down; the split
chosen is the one with the smallest total squared misfit in elevation
[m^2]. Both misfits are in meters, so they add without a weight, and there is
no threshold. The lines are not made to join.

Two estimates of a, each run:
  lines   a = max(a_line, one cell) / cell: the area whose traced lines of
          steepest descent pass through the cell (flowline_convergence.py)
  D8      a = A_D8 / cell

Printed, for the field heads and for same-area comparison cells:
  the split minus the head along the path [m], at A_end = A_STOP;
  the RMS misfit [m] of each fit there, and E / D = -b1 [1/m];
  a check that nothing was fitted to: the Laplacian of the smoothed DEM at the
      crest cell should be -E / D on a steady diffusive hillslope (median
      ratio and rank correlation over paths);
  and what the DrEICH split failed: for the same path cut at each A_end in
      A_ENDS, how far the split moves.

Inputs: RASTERS (rasters.npz: filled, a_line), DEM, HEADS, as in the other
scripts here. Choices: MIN_SEG (dreich's), A_ENDS, SIGMA (the crest
Laplacian's smoothing), N_CTRL; A_0 and m/n are dreich's defaults.

    python3 dev/flowline_heads/hillslope_channel_split.py RASTERS DEM HEADS
"""
import os
import sys

import numpy as np
from osgeo import gdal
from scipy.ndimage import gaussian_filter
from scipy.spatial import cKDTree
from scipy.stats import spearmanr

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
import head_profiles as hp  # noqa: E402
from rivernetworkx import dreich  # noqa: E402

gdal.UseExceptions()
A_0, M_OVER_N, MIN_SEG = 1000.0, 0.525, 10
A_ENDS = (5000.0, 10000.0, 20000.0, 50000.0)
SIGMA = 5.0        # m
N_CTRL = 5


def _sse_prefix(x, y):
    """SSE of the least-squares line through (x[:i], y[:i]) for every i."""
    n = np.arange(1, x.size + 1, dtype=float)
    sx, sy = np.cumsum(x), np.cumsum(y)
    sxx, sxy, syy = np.cumsum(x * x), np.cumsum(x * y), np.cumsum(y * y)
    vxx = sxx - sx * sx / n
    vxy = sxy - sx * sy / n
    vyy = syy - sy * sy / n
    with np.errstate(invalid='ignore', divide='ignore'):
        b1 = np.where(vxx > 0, vxy / vxx, 0.0)
    sse = np.maximum(vyy - b1 * vxy, 0.0)
    return np.r_[0.0, sse], np.r_[0.0, b1]          # index i = first i points


def split(eta, chi, z):
    """(i, rms_hill, rms_chan, b1_hill, c1_chan): the best split; cells [0, i)
    are hillslope, [i, n) channel."""
    n = z.size
    zc = z - z.mean()
    up, b1 = _sse_prefix(eta - eta.mean(), zc)
    dn, c1 = _sse_prefix((chi - chi.mean())[::-1], zc[::-1])
    i = np.arange(MIN_SEG, n - MIN_SEG + 1)
    if i.size == 0:
        return -1, np.nan, np.nan, np.nan, np.nan
    total = up[i] + dn[n - i]
    k = int(i[np.argmin(total)])
    return (k, np.sqrt(up[k] / k), np.sqrt(dn[n - k] / (n - k)), b1[k], c1[n - k])


def main(rasters, dem_path, heads_path):
    gt = gdal.Open(dem_path).GetGeoTransform()
    dx = gt[1]
    r = np.load(os.path.join(rasters, 'rasters.npz'))
    filled = r['filled']
    nr, nc = filled.shape
    fi = dreich.build_flowinfo(filled, cellsize=dx)
    dreich.contributing_area(fi)
    dreich.distance_from_outlet(fi)
    row_of, col_of, fd = fi['row_of'], fi['col_of'], fi['fd']
    area = fi['ncontrib'] * dx * dx
    z_n = filled[row_of, col_of].astype(float)
    a_spec = {'lines': np.maximum(r['a_line'][row_of, col_of].astype(float), dx * dx) / dx,
              'D8': area / dx}
    zs = gaussian_filter(filled.astype(float), SIGMA / dx)
    g0, g1 = np.gradient(zs, dx)
    lap = (np.gradient(g0, dx, axis=0) + np.gradient(g1, dx, axis=1))[row_of, col_of]
    x = gt[0] + (col_of + 0.5) * dx
    y = gt[3] - (row_of + 0.5) * dx
    step = np.where(fi['flc'] == 2, np.sqrt(2.0) * dx, dx)       # each cell's step to its receiver
    field = np.loadtxt(heads_path, delimiter=',', skiprows=1)
    tree = cKDTree(np.column_stack((x, y)))
    a_stop = int(hp.A_STOP / dx**2)
    heads = []
    for fx, fy in field:
        near = np.array(tree.query_ball_point((fx, fy), hp.SNAP_DISTS[0]))
        path, _ = hp.main_stem(fi, near[np.argmax(area[near])], a_stop)
        heads.append(path[np.argmin(np.hypot(x[path] - fx, y[path] - fy))])
    heads = np.array(heads)
    rng = np.random.default_rng(0)
    ok = ((x > gt[0] + hp.EDGE) & (x < gt[0] + nc * dx - hp.EDGE)
          & (y < gt[3] - hp.EDGE) & (y > gt[3] - nr * dx + hp.EDGE))
    order = np.argsort(area)
    pick = []
    for a in area[heads]:
        i0, i1 = np.searchsorted(area[order], [a / hp.AREA_TOL, a * hp.AREA_TOL])
        cand = order[i0:i1]
        pick.extend(rng.choice(cand[ok[cand]], N_CTRL).tolist())

    def run(nodes, name, which):
        a = a_spec[which]
        rows, moves = [], []
        for h in np.asarray(nodes).tolist():
            path, k0 = hp.main_stem(fi, h, a_stop)
            s = fd[path[k0]] - fd[path]
            d = step[path]
            eta = np.r_[0.0, np.cumsum(0.5 * (a[path][:-1] + a[path][1:]) * d[:-1])]
            w = (A_0 / area[path]) ** M_OVER_N * d
            pos = []
            for a_end in A_ENDS:
                if area[path].max() < a_end:
                    continue
                e = int(np.argmax(area[path] >= a_end)) + 1
                chi = np.r_[np.cumsum(w[:e - 1][::-1])[::-1], 0.0]
                k, rh, rc, b1, c1 = split(eta[:e], chi, z_n[path][:e])
                if k < 0:
                    continue
                pos.append(s[k])
                if a_end == A_ENDS[-1]:
                    rows.append((s[k], rh, rc, -b1, -lap[path[0]], area[path[k]]))
            if len(pos) == len(A_ENDS):
                moves.append(max(pos) - min(pos))
        t, mv = np.array(rows), np.array(moves)
        q = lambda v: tuple(np.percentile(v, [25, 50, 75]))   # noqa: E731
        print('\n%s, a from %s: %d paths.' % (name, which, len(t)))
        print('  split minus head [m]: 25th %.0f, median %.0f, 75th %.0f; within 10, 20, '
              '30 m: %.2f %.2f %.2f' % (q(t[:, 0]) + tuple(np.mean(np.abs(t[:, 0]) <= w_)
                                                           for w_ in (10, 20, 30))))
        print('  D8 area at the split [m^2]: 25th %.0f, median %.0f, 75th %.0f' % q(t[:, 5]))
        print('  RMS misfit [m], hillslope fit: 25th %.2f, median %.2f, 75th %.2f; channel '
              'fit: %.2f, %.2f, %.2f' % (q(t[:, 1]) + q(t[:, 2])))
        pos_ = (t[:, 3] > 0) & (t[:, 4] > 0)
        print('  E / D from the fit [1/m]: 25th %.4f, median %.4f, 75th %.4f; minus the '
              'crest Laplacian (smoothing %g m): %.4f, %.4f, %.4f; ratio fit / crest where '
              'both are positive (%d paths): %.2f, %.2f, %.2f; rank correlation %.2f'
              % (q(t[:, 3]) + (SIGMA,) + q(t[:, 4]) + (pos_.sum(),)
                 + q(t[pos_, 3] / t[pos_, 4]) + (spearmanr(t[:, 3], t[:, 4])[0],)))
        print('  as the path is cut at A_end = %s m^2 (%d paths that reach them all): range '
              'of the split\'s position [m]: 25th %.0f, median %.0f, 75th %.0f; range '
              'within 10 m: %.2f; range 0: %.2f'
              % ((', '.join('%g' % v for v in A_ENDS), mv.size) + q(mv)
                 + (np.mean(mv <= 10), np.mean(mv == 0))))

    for which in ('lines', 'D8'):
        run(heads, 'Field heads', which)
        run(pick, 'Same-area cells', which)


if __name__ == '__main__':
    print(__doc__)
    main(*sys.argv[1:4])
