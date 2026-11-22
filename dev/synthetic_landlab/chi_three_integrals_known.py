"""The three chi integrals of flowline_heads/chi_three_integrals.py along one
channel of a model landscape, where l_c and k_s are known. (Andy, 22 November
2026: "Pick a characteristic channel from the LEM and repeat this exercise.")

RUN is the run's folder (params.json, dem_2m.tif); LINES holds rasters.npz as
packed by chi_diffusion_known.py. The heads are the MODEL TOPS of
zero_curvature_tips.py: cells with I = K A^m S / E >= I_TOP (its 0.9; I from
known_share.py) that no such cell drains into, not on the DEM's edge; they
are written to LINES/model_tops.csv and taken to the cell (SNAP 0). The
channel is the one whose top has the D8 area nearest the median over all tops
with a full path. l_c is the KNOWN D / (K A_0^m), not a fitted one.

    python3 dev/synthetic_landlab/chi_three_integrals_known.py RUN LINES OUT
"""
import os
import sys

import numpy as np
from osgeo import gdal

here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, here)
sys.path.insert(0, os.path.join(os.path.dirname(here), 'flowline_heads'))
sys.path.insert(0, os.path.dirname(os.path.dirname(here)))
import chi_three_integrals as c3  # noqa: E402
import hillslope_channel_split as hs  # noqa: E402
import known_share  # noqa: E402
import zero_curvature_tips as zt  # noqa: E402
from rivernetworkx import dreich  # noqa: E402

gdal.UseExceptions()


def main(run, lines, out):
    dem = os.path.join(run, 'dem_2m.tif')
    gt = gdal.Open(dem).GetGeoTransform()
    dx = gt[1]
    p, fields, layered = known_share.load(run)
    filled = np.load(os.path.join(lines, 'rasters.npz'))['filled']
    nr, nc = filled.shape
    fi = dreich.build_flowinfo(filled, cellsize=dx)
    dreich.contributing_area(fi)
    row_of, col_of, recv, N = fi['row_of'], fi['col_of'], fi['recv'], fi['N']
    area = fi['ncontrib'] * dx * dx
    z = filled[row_of, col_of].astype(float)
    step = np.where(fi['flc'] == 2, np.sqrt(2.0) * dx, dx)
    inc = np.nan_to_num(known_share.share(p, fields, row_of, col_of, area, (z - z[recv]) / step))
    m = inc >= zt.I_TOP
    has = recv != np.arange(N)
    top = m & (np.bincount(recv[has & m], minlength=N) == 0)
    top &= (row_of > 0) & (row_of < nr - 1) & (col_of > 0) & (col_of < nc - 1)
    xy = np.column_stack((gt[0] + (col_of[top] + 0.5) * dx, gt[3] - (row_of[top] + 0.5) * dx))
    heads = os.path.join(lines, 'model_tops.csv')
    np.savetxt(heads, xy, delimiter=',', header='easting,northing', comments='', fmt='%.3f')
    K, D, U = p['K'], p['D_m2_per_yr'], p['U_m_per_yr']
    kA = K * hs.A_0 ** hs.M_OVER_N
    print('RUN %s: K %g, D %g, U %g; known l_c = D / (K A_0^m) = %.4f m; k_s = U / (K A_0^m) '
          '= %.6f; U / D = %.6f 1/m. Model tops (I >= %g, none draining in, not on the '
          'edge): %d, written to %s\n' % (run, K, D, U, D / kA, U / kA, U / D, zt.I_TOP,
                                         top.sum(), heads))
    c3.main(lines, dem, heads, D / kA, out, snap=0, ks_known=U / kA,
            site='the model landscape ' + os.path.basename(os.path.normpath(run)))


if __name__ == '__main__':
    print(__doc__)
    main(*sys.argv[1:4])
