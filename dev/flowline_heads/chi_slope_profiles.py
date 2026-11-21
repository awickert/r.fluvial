"""Local chi-z slope along the flow paths through all field heads.

chi_single_profiles.py shows six paths. This tabulates the same quantity for
every field head and for same-area comparison cells: k / k_ch, the local
slope dz/dchi (least squares over WINDOW path cells) relative to its median
over the path's lowest reach (drainage area at least CH_FRAC of the largest
on the path's own stem). 1 is "as steep in chi-z as the channel below"; the
hillslope above is flatter in chi-z. Definitions, inputs, and choices are
those of chi_single_profiles.py and head_profiles.py.

Printed: k / k_ch by distance along the path from the head (25th percentile,
median, 75th); its value at the head itself; and where it first reaches each
level in LEVELS coming down from the hilltop, relative to the head.

    python3 dev/flowline_heads/chi_slope_profiles.py RASTERS DEM HEADS
"""
import os
import sys

import numpy as np
from osgeo import gdal
from scipy.spatial import cKDTree

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
import chi_single_profiles as cs  # noqa: E402
import head_profiles as hp  # noqa: E402
from rivernetworkx import dreich  # noqa: E402

gdal.UseExceptions()
LEVELS = (0.25, 0.5, 0.75, 1.0)


def main(rasters, dem_path, heads_path):
    gt = gdal.Open(dem_path).GetGeoTransform()
    dx = gt[1]
    filled = np.load(os.path.join(rasters, 'rasters.npz'))['filled']
    nr, nc = filled.shape
    fi = dreich.build_flowinfo(filled, cellsize=dx)
    dreich.contributing_area(fi)
    dreich.distance_from_outlet(fi)
    row_of, col_of, fd = fi['row_of'], fi['col_of'], fi['fd']
    area = fi['ncontrib'] * dx * dx
    x = gt[0] + (col_of + 0.5) * dx
    y = gt[3] - (row_of + 0.5) * dx
    a_stop = int(hp.A_STOP / dx**2)
    field = np.loadtxt(heads_path, delimiter=',', skiprows=1)
    tree = cKDTree(np.column_stack((x, y)))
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
        pick.extend(rng.choice(cand[ok[cand]], hp.N_DRAW).tolist())
    hw = cs.WINDOW // 2

    def run(nodes, name):
        S, R, at_head, first = [], [], [], {v: [] for v in LEVELS}
        for h in np.asarray(nodes).tolist():
            path, k0 = hp.main_stem(fi, h, a_stop)
            if len(path) < 3 * cs.WINDOW:
                continue
            _, chi, elev = dreich._build_channel_chi(fi, filled, int(path[0]), int(path[-1]),
                                                     cs.A_0, cs.M_OVER_N)
            chi, elev = np.asarray(chi, float), np.asarray(elev, float)
            a = area[path]
            k = np.full(len(path), np.nan)
            for i in range(hw, len(path) - hw):
                k[i] = np.polyfit(chi[i - hw:i + hw + 1], elev[i - hw:i + hw + 1], 1)[0]
            ch = a >= cs.CH_FRAC * a[:-1].max()
            ch[-1] = False
            k_ch = np.nanmedian(k[ch])
            if not np.isfinite(k_ch) or k_ch <= 0:
                continue
            r = k / k_ch
            s = fd[path[k0]] - fd[path]
            S.append(s)
            R.append(r)
            at_head.append(r[k0])
            for v in LEVELS:
                i = np.flatnonzero(r >= v)
                if i.size:
                    first[v].append(s[i[0]])
        s, r = np.concatenate(S), np.concatenate(R)
        print('\n%s: %d paths. k / k_ch by distance along the path from the head [m] '
              '(negative above): cells, 25th percentile, median, 75th.' % (name, len(S)))
        for b0 in np.arange(-hp.HALF, hp.HALF, hp.BIN):
            m = (s >= b0) & (s < b0 + hp.BIN) & np.isfinite(r)
            if m.any():
                print('  %5.0f to %5.0f | %6d | %5.2f %5.2f %5.2f'
                      % ((b0, b0 + hp.BIN, m.sum()) + tuple(np.percentile(r[m], [25, 50, 75]))))
        ah = np.array(at_head)
        ah = ah[np.isfinite(ah)]
        print('  at the head cell: 10th percentile %.2f, 25th %.2f, median %.2f, 75th %.2f, '
              '90th %.2f (%d paths)' % (tuple(np.percentile(ah, [10, 25, 50, 75, 90]))
                                        + (ah.size,)))
        for v in LEVELS:
            d = np.array(first[v])
            print('  first cell from the hilltop with k / k_ch >= %.2f, minus the head [m]: '
                  '25th %.0f, median %.0f, 75th %.0f; within 10, 20, 30 m of the head: '
                  '%.2f %.2f %.2f (%d paths)'
                  % ((v,) + tuple(np.percentile(d, [25, 50, 75]))
                     + tuple(np.mean(np.abs(d) <= w) for w in (10, 20, 30)) + (d.size,)))

    run(heads, 'Field heads')
    run(pick, 'Same-area cells')


if __name__ == '__main__':
    print(__doc__)
    main(*sys.argv[1:4])
