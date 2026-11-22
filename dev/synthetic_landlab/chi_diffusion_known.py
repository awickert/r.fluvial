"""dev/flowline_heads/chi_diffusion.py on a synthetic landscape whose l_c, k_s,
U/D and channel tips are known. (Andy, 22 November 2026.)

Inputs: RUN, a run directory of run_lem.py after export_dem.py and
verify_dem.py (dem_2m.tif, crossover_cells.tif, params.json), and LINES, the
output directory of
    python3 dev/flowline_heads/flowline_convergence.py RUN/dem_2m.tif LINES
(a_len, a_line, a_lost, a_d8, filled; packed here into LINES/rasters.npz).

The "field heads" handed to chi_diffusion.py are KNOWN TIPS, from the run's
own terms: with S the drop to the D8 receiver over the step and
I = K A^m S / E the share of the erosion that stream power does (E = U in a
uniform run at steady state; in a layered snapshot K and E are each cell's
own: known_share.py), a known tip is a cell with I >= 1/2 whose
donor of largest drainage area has I < 1/2 (or that has no donor): the first
cell down a main stem where stream power does at least half the work. They
are written to LINES/known_tips.csv and passed with SNAP 0 (no snapping:
they are known to the cell). The 1/2 is the equality of the two terms, the
same condition as chi_diffusion.py's cross-over, a (A/A_0)^m = l_c.

crossover_cells.tif of verify_dem.py is NOT used as the known answer; I at
its cells is printed to show why (its rule is K A^m >= D / a with a = A / dx).

Everything after the line of dashes is chi_diffusion.py's own output. Its
m/n and A_0 are fixed (0.525, 1000 m^2); the run's m must equal that m/n.

    python3 dev/synthetic_landlab/chi_diffusion_known.py RUN LINES
"""
import json
import os
import sys

import numpy as np
from osgeo import gdal

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(os.path.dirname(HERE), 'flowline_heads'))
sys.path.insert(0, os.path.dirname(os.path.dirname(HERE)))
import chi_diffusion as cd  # noqa: E402
import hillslope_channel_split as hs  # noqa: E402
from rivernetworkx import dreich  # noqa: E402
import known_share  # noqa: E402

gdal.UseExceptions()


def main(run, lines):
    p = json.load(open(os.path.join(run, 'params.json')))
    U, K, D, m, n = (p['U_m_per_yr'], p['K'], p['D_m2_per_yr'], p['m'], p['n'])
    dem = os.path.join(run, 'dem_2m.tif')
    ds = gdal.Open(dem)
    gt = ds.GetGeoTransform()
    dx = gt[1]
    print('RUN %s: U %g m/yr, K %g, D %g m^2/yr, m %g, n %g; cells of %g m'
          % (run, U, K, D, m, n, dx))
    assert m / n == hs.M_OVER_N and n == 1, 'chi_diffusion.py fixes m/n = %g, n = 1' % hs.M_OVER_N
    p, fields, layered = known_share.load(run)
    print('KNOWN (with chi_diffusion.py\'s A_0 = %g m^2), for each pair of K and D on the '
          'DEM%s:' % (hs.A_0, ' (a layered snapshot; E varies, so k_s is given at E = U)'
                      if layered else ''))
    for Kv, Dv in sorted(set(zip(fields['K'].ravel().tolist(), fields['D'].ravel().tolist()))):
        print('  K %g, D %g (%d cells): l_c = D / (K A_0^m) = %.4f m; k_s = U / (K A_0^m) = '
              '%.6f; U / D = %.6f 1/m'
              % (Kv, Dv, ((fields['K'] == Kv) & (fields['D'] == Dv)).sum(),
                 Dv / (Kv * hs.A_0**m), U / (Kv * hs.A_0**m), U / Dv))
    r = {k: np.load(os.path.join(lines, k + '.npy')) for k in ('a_len', 'a_line', 'a_lost', 'a_d8', 'filled')}
    np.savez(os.path.join(lines, 'rasters.npz'), **r)
    fi = dreich.build_flowinfo(r['filled'], cellsize=dx)
    dreich.contributing_area(fi)
    row_of, col_of, recv = fi['row_of'], fi['col_of'], fi['recv']
    N = fi['N']
    area = fi['ncontrib'] * dx * dx
    z = r['filled'][row_of, col_of].astype(float)
    step = np.where(fi['flc'] == 2, np.sqrt(2.0) * dx, dx)
    inc = known_share.share(p, fields, row_of, col_of, area, (z - z[recv]) / step)
    node = np.arange(N)
    has = recv != node
    # each cell's donor of largest drainage area: sort donors by area, last one wins
    o = np.argsort(area[has], kind='stable')
    big = np.full(N, -1)
    big[recv[has][o]] = node[has][o]
    tip = (inc >= 0.5) & ((big < 0) | (inc[np.maximum(big, 0)] < 0.5))
    edge = ((row_of == 0) | (col_of == 0) | (row_of == r['filled'].shape[0] - 1)
            | (col_of == r['filled'].shape[1] - 1))
    tip &= ~edge & has
    xy = np.column_stack((gt[0] + (col_of[tip] + 0.5) * dx, gt[3] - (row_of[tip] + 0.5) * dx))
    heads = os.path.join(lines, 'known_tips.csv')
    np.savetxt(heads, xy, delimiter=',', header='easting,northing', comments='', fmt='%.3f')
    q = lambda v: tuple(np.percentile(v, [25, 50, 75]))   # noqa: E731
    print('I = K A^m S / E over %d cells: %d with I >= 1/2. Known tips (not on the '
          'DEM\'s edge): %d, written to %s' % (N, (inc >= 0.5).sum(), tip.sum(), heads))
    print('  at the known tips: I quartiles %.3f %.3f %.3f; D8 area [m^2] %.0f %.0f %.0f; '
          'D8 area of the largest donor [m^2] %.0f %.0f %.0f'
          % (q(inc[tip]) + q(area[tip]) + q(area[np.maximum(big, 0)][tip & (big >= 0)])))
    known = np.zeros(r['filled'].shape, bool)
    known[:] = gdal.Open(os.path.join(run, 'crossover_cells.tif')).ReadAsArray() > 0
    k = known[row_of, col_of] & np.isfinite(inc)
    print('  for comparison, the %d cells of crossover_cells.tif (with E enough for I): I '
          'quartiles %.3f %.3f %.3f; D8 area [m^2] %.0f %.0f %.0f; share that are known '
          'tips %.2f' % ((k.sum(),) + q(inc[k]) + q(area[k]) + ((k & tip).sum() / k.sum(),)))
    print('\n---- chi_diffusion.py ----')
    print(cd.__doc__)
    cd.main(lines, dem, heads, snap=0)


if __name__ == '__main__':
    main(*sys.argv[1:3])
