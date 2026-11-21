"""What the DrEICH chi-z split statistic looks like along a flow path.

rivernetworkx.dreich._calculate_channel_head (a port of LSDTopoTools'
LSDChannel::calculate_channel_heads; Clubb et al., 2014) tries every split
of a hilltop-to-end profile into an upper ("hillslope") and a lower
("channel") part, and scores it

    test = R2_channel - (DW_hillslope - 2) / 2

R2_channel is the R^2 of ONE straight line fitted to chi-z of the lower part
(1 when the channel is straight in chi-z). DW_hillslope is the Durbin-Watson
statistic of the residuals of one straight line fitted to the upper part:
about 2 when the residuals are uncorrelated, toward 0 when neighboring
residuals are alike, as they are when a line is fitted to a curve. So the
second term, called the hillslope term below, runs from 0 (the upper part is
a straight line with scatter) to 1 (it is a smooth curve). The head is the
split with the largest test. It does NOT fit two straight pieces: it asks for
a straight channel below a curved hillslope.

For the six paths of chi_single_profiles.py (same picking, same chi), over
every split the function allows on the full path, this prints the range of
each term, the best split, and the two terms and the test at the field head.

    python3 dev/flowline_heads/chi_split_terms.py RASTERS DEM HEADS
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


def main(rasters, dem_path, heads_path):
    gt = gdal.Open(dem_path).GetGeoTransform()
    dx = gt[1]
    filled = np.load(os.path.join(rasters, 'rasters.npz'))['filled']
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
    order = np.argsort(area[heads])
    pick = heads[order[np.round(np.linspace(0, len(heads) - 1, cs.N_PROFILES)).astype(int)]]
    for n, h in enumerate(pick.tolist()):
        path, k0 = hp.main_stem(fi, h, a_stop)
        _, chi, elev = dreich._build_channel_chi(fi, filled, int(path[0]), int(path[-1]),
                                                 cs.A_0, cs.M_OVER_N)
        s = fd[path[k0]] - fd[path]
        N = len(chi)
        r2, dw = np.full(N, np.nan), np.full(N, np.nan)
        for hill in range(cs.MIN_SEG, N - cs.MIN_SEG + 1):
            r2[hill] = dreich._reg32(chi[hill:], elev[hill:])[0]
            dw[hill] = dreich._reg32(chi[:hill], elev[:hill])[1]
        hterm = -(dw - 2) / 2
        test = r2 + hterm
        b = int(np.nanargmax(test))
        near_best = np.isfinite(test) & (test >= test[b] - 0.01)
        print('profile %d (%d splits): R2_channel min %.4f, median %.4f, max %.4f | '
              'hillslope term min %.4f, median %.4f, max %.4f | best split %.0f m from '
              'the field head: test %.4f | at the field head: R2_channel %.4f, hillslope '
              'term %.4f, test %.4f | splits within 0.01 of the best test: %d, spanning '
              '%.0f to %.0f m from the field head'
              % (n + 1, np.isfinite(test).sum(), np.nanmin(r2), np.nanmedian(r2),
                 np.nanmax(r2), np.nanmin(hterm), np.nanmedian(hterm), np.nanmax(hterm),
                 s[b], test[b], r2[k0], hterm[k0], test[k0], near_best.sum(),
                 s[near_best].min(), s[near_best].max()))


if __name__ == '__main__':
    print(__doc__)
    main(*sys.argv[1:4])
