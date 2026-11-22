"""One chi for the whole path: stream power and hillslope diffusion together,
and the cross-over between them. (Andy, 21 November 2026.)

The model. At steady state with uplift U, stream-power incision K A^m S (n = 1)
and linear diffusion D, the two limits along a flow path are
    channel:    U = K A^m S                 S = U / (K A^m)
    hillslope:  U a = D S                   S = U / (D / a)
(a = A / w, the specific catchment area). This script uses the local blend
    S = U / (K A^m + D / a)
which is exact in both limits and an APPROXIMATION between them (it ignores
that incision upslope lowers the flux diffusion has to carry). Then, with
A_0 a reference area and k_s = U / (K A_0^m),

    z - z_end = k_s * chi_D,
    chi_D = sum of dx / [ (A / A_0)^m + l_c / a ],   upstream from the lower end,
    l_c = D / (K A_0^m)   [m]

so z against chi_D is ONE straight line from the crest to the channel. With
l_c = 0, chi_D is the ordinary chi; where l_c / a dominates it is eta / l_c
(hillslope_channel_split.py) and the slope is U / D. The CROSS-OVER is where
the two terms are equal: a (A / A_0)^m = l_c. It is a property of the fit,
not a threshold: l_c is the one free shape parameter.

What is done. For each path (crest to the first cell of drainage area >=
A_end, as in hillslope_channel_split.py) l_c is searched over LC_GRID for the
smallest squared misfit of one line in chi_D-z. Then:
  per path: the fitted l_c and k_s, the RMS misfit [m] (beside that of ordinary chi,
      l_c = 0), the cross-over cell (the first from the crest with
      a (A/A_0)^m >= l_c) and its distance from the head;
  one l_c for the landscape: the l_c with the least total misfit over the
      SAME-AREA COMPARISON paths only, which no field head enters, then
      applied unchanged to the field-head paths: a prediction, not a fit;
  the check nothing was fitted to: U / D = k_s / l_c against minus the crest
      Laplacian;
  how far the cross-over moves as the path is cut at each A_end in A_ENDS.

a is A_D8 / cell (so a (A/A_0)^m rises steadily down a path and the cross-over
is one cell) and, as a second run where RASTERS holds a_len (the length of traced line per cell
of flowline_convergence.py; until 23 November 2026 this was a_line, the count
of lines, which is too large by the width a cell presents to oblique lines:
dev/synthetic_landlab/a_line_width_test.py), from the traced
lines. main() returns the one l_c for the landscape of each run. m = M_OVER_N and A_0
are dreich's defaults. Inputs and the other choices are those of
hillslope_channel_split.py; LC_GRID is this script's.

A head is snapped as in head_profiles.py (the path of the largest drainage
area within SNAP, default its SNAP_DISTS[0]; the nearest cell of that path);
SNAP 0 takes the cell at the head's coordinate, for heads known to the cell.

    python3 dev/flowline_heads/chi_diffusion.py RASTERS DEM HEADS [SNAP]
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
import hillslope_channel_split as hs  # noqa: E402
from rivernetworkx import dreich  # noqa: E402

gdal.UseExceptions()
LC_GRID = np.r_[0.0, np.logspace(-2, 5, 71)]      # m; 0 is ordinary chi


def fit(z, d, area, a, lc_grid=LC_GRID):
    """SSE [m^2] of one line z ~ chi_D for each l_c, and the line's slope k_s.
    d[i] is the step from cell i to the next one down."""
    aterm = (area / hs.A_0) ** hs.M_OVER_N
    den = aterm[None, :] + lc_grid[:, None] / a[None, :]
    w = (d[None, :] / den)[:, :-1]
    chi = np.concatenate((np.cumsum(w[:, ::-1], axis=1)[:, ::-1],
                          np.zeros((lc_grid.size, 1))), axis=1)
    cm = chi - chi.mean(axis=1, keepdims=True)
    zc = z - z.mean()
    vxx = (cm * cm).sum(axis=1)
    vxy = (cm * zc[None, :]).sum(axis=1)
    ks = vxy / vxx
    return (zc * zc).sum() - ks * vxy, ks


def main(rasters, dem_path, heads_path, snap=hp.SNAP_DISTS[0]):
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
    a_spec = {'D8': area / dx}
    if 'a_len' in r:
        a_spec['lines'] = np.maximum(r['a_len'][row_of, col_of].astype(float), dx * dx) / dx
    else:
        print('\nRASTERS has no a_len: a from D8 only.')
    landscape = {}
    zs = gaussian_filter(filled.astype(float), hs.SIGMA / dx)
    g0, g1 = np.gradient(zs, dx)
    lap = (np.gradient(g0, dx, axis=0) + np.gradient(g1, dx, axis=1))[row_of, col_of]
    x = gt[0] + (col_of + 0.5) * dx
    y = gt[3] - (row_of + 0.5) * dx
    step = np.where(fi['flc'] == 2, np.sqrt(2.0) * dx, dx)
    field = np.loadtxt(heads_path, delimiter=',', skiprows=1)
    tree = cKDTree(np.column_stack((x, y)))
    a_stop = int(hp.A_STOP / dx**2)
    heads = []
    for fx, fy in field:
        if snap == 0:           # the head is the cell at the coordinate
            heads.append(int(tree.query((fx, fy))[1]))
            continue
        near = np.array(tree.query_ball_point((fx, fy), snap))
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
        pick.extend(rng.choice(cand[ok[cand]], hs.N_CTRL).tolist())
    q = lambda v: tuple(np.percentile(v, [25, 50, 75]))   # noqa: E731

    def cross(path, a, lc):
        v = a[path] * (area[path] / hs.A_0) ** hs.M_OVER_N
        i = np.flatnonzero(v >= lc)
        return int(i[0]) if i.size else len(path) - 1

    def collect(nodes, a):
        out = []
        for h in np.asarray(nodes).tolist():
            path, k0 = hp.main_stem(fi, h, a_stop)
            if area[path].max() < hs.A_ENDS[-1] or len(path) < 3 * hs.MIN_SEG:
                continue
            out.append((path, k0))
        return out

    for which in a_spec:
        a = a_spec[which]
        sets = {'Field heads': collect(heads, a), 'Same-area cells': collect(pick, a)}
        sse_all = {}
        for name, paths in sets.items():
            rows, moves, tot = [], [], np.zeros(LC_GRID.size)
            for path, k0 in paths:
                s = fd[path[k0]] - fd[path]
                pos = []
                for a_end in hs.A_ENDS:
                    e = int(np.argmax(area[path] >= a_end)) + 1
                    p = path[:e]
                    sse, ks = fit(z_n[p], step[p], area[p], a[p])
                    j = int(np.argmin(sse))
                    pos.append(s[cross(p, a, LC_GRID[j])])
                    if a_end == hs.A_ENDS[-1]:
                        tot += sse
                        rows.append((LC_GRID[j], np.sqrt(sse[j] / e), np.sqrt(sse[0] / e),
                                     pos[-1], ks[j] / LC_GRID[j] if LC_GRID[j] > 0 else np.nan,
                                     -lap[p[0]], area[p[cross(p, a, LC_GRID[j])]], ks[j]))
                moves.append(max(pos) - min(pos))
            sse_all[name] = tot
            t, mv = np.array(rows), np.array(moves)
            print('\n%s, a from %s: %d paths, each with its own l_c.' % (name, which, len(t)))
            print('  l_c [m]: 25th %.3g, median %.3g, 75th %.3g; paths with l_c = 0 (ordinary '
                  'chi fits best): %d' % (q(t[:, 0]) + ((t[:, 0] == 0).sum(),)))
            print('  k_s, the slope of the one line: 25th %.4f, median %.4f, 75th %.4f'
                  % q(t[:, 7]))
            print('  RMS misfit of the one line, crest to end [m]: 25th %.2f, median %.2f, '
                  '75th %.2f; with ordinary chi: %.2f, %.2f, %.2f'
                  % (q(t[:, 1]) + q(t[:, 2])))
            print('  cross-over minus head [m]: 25th %.0f, median %.0f, 75th %.0f; within '
                  '10, 20, 30 m: %.2f %.2f %.2f; D8 area at the cross-over [m^2]: %.0f, '
                  '%.0f, %.0f' % (q(t[:, 3]) + tuple(np.mean(np.abs(t[:, 3]) <= w_)
                                                    for w_ in (10, 20, 30)) + q(t[:, 6])))
            g = np.isfinite(t[:, 4]) & (t[:, 4] > 0) & (t[:, 5] > 0)
            print('  U / D = k_s / l_c [1/m] against minus the crest Laplacian (%d paths '
                  'with both positive): ratio 25th %.2f, median %.2f, 75th %.2f; rank '
                  'correlation %.2f' % ((g.sum(),) + q(t[g, 4] / t[g, 5])
                                        + (spearmanr(t[g, 4], t[g, 5])[0],)))
            print('  as the path is cut at A_end = %s m^2: range of the cross-over\'s '
                  'position [m]: 25th %.0f, median %.0f, 75th %.0f; within 10 m: %.2f'
                  % ((', '.join('%g' % v for v in hs.A_ENDS),) + q(mv)
                     + (np.mean(mv <= 10),)))
        # one l_c for the landscape, from the comparison paths only
        j = int(np.argmin(sse_all['Same-area cells']))
        lc = LC_GRID[j]
        landscape[which] = lc
        jf = int(np.argmin(sse_all['Field heads']))
        print('\nOne l_c for the landscape, a from %s: least total misfit over the %d '
              'same-area paths at l_c = %.3g m (over the field-head paths it would be '
              '%.3g m). Applied unchanged:' % (which, len(sets['Same-area cells']), lc,
                                               LC_GRID[jf]))
        for name, paths in sets.items():
            dpos, ar = [], []
            for path, k0 in paths:
                i = cross(path, a, lc)
                dpos.append(fd[path[k0]] - fd[path[i]])
                ar.append(area[path[i]])
            dpos = np.array(dpos)
            print('  %s (%d): cross-over minus head [m]: 25th %.0f, median %.0f, 75th '
                  '%.0f; within 10, 20, 30 m: %.2f %.2f %.2f; D8 area there [m^2]: %.0f, '
                  '%.0f, %.0f' % ((name, dpos.size) + q(dpos)
                                 + tuple(np.mean(np.abs(dpos) <= w_) for w_ in (10, 20, 30))
                                 + q(np.array(ar))))
    return landscape


if __name__ == '__main__':
    print(__doc__)
    main(*sys.argv[1:4], *[float(v) for v in sys.argv[4:5]])
