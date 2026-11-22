"""Is the constant-gradient reach of the slope-area plot at Mid Bailey Run set
by rock (a fixed height against the Ames limestone) or by drainage area?
(Andy, 22 November 2026: "The slope break at/above the valley heads indicates
a cap rock that is less erodible." "Do the cap rock test against elevation.")

Inputs: RASTERS (rasters.npz of the DEM smoothed with a Gaussian of 2 m and
then pit-filled, from chi_diffusion_smoothed.py; `filled` and `a_d8` are
used), DEM (georeference only), AMES (GeoJSON of the mapped line of the Ames
limestone, as in mbr_geology.py), HEADS (field heads, easting,northing), OUT
(figure).

Gradient is the magnitude of np.gradient of `filled`. Height h of a cell is
its elevation minus that of a PLANE fitted by least squares to the Ames line
(points every STEP along it, elevations from `filled`): the mapped line is
taken as the trace of one planar bed. The plane, its dip, and the misfit of
the line's points about it are printed.

Cells used: A_LO <= a_d8 < A_HI and at least EDGE from the DEM's edge.
Printed:
 1. Per area bin (AREA_PER_DECADE bins per decade): cells, median gradient,
    h at the 10th, 25th, 50th, 75th, 90th percentile.
 2. The table of median gradient, area bin by height band of BAND; a cell of
    the table with fewer than N_MIN cells is left blank. Below it, per height
    band, theta: minus the least-squares slope of log10 (median gradient)
    against log10 (bin-center area) over the bins printed in that band, for
    A < A_BREAK and for A >= A_BREAK.
 3. How much of the rank of the gradient each grouping accounts for: 1 minus
    (sum of squares of rank about the group means) / (sum of squares about the
    one mean), for area bins alone, height bands alone, and the two together.
    No cell is left out and nothing is fitted.
 4. h of the field heads.

Choices (Claude's, none fitted; each a proposal): A_LO 316 m^2, A_HI 1e5 m^2,
4 area bins per decade, BAND 8 m, N_MIN 30, A_BREAK 1e4 m^2 (the break of the
stacked slope-area plot, colluvial_alluvial/REPORT.md), STEP 5 m, EDGE 50 m
(head_profiles' rule).

    python3 dev/flowline_heads/caprock_elevation.py RASTERS DEM AMES HEADS OUT
"""
import json
import os
import sys

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from osgeo import gdal  # noqa: E402
from scipy.stats import rankdata  # noqa: E402

gdal.UseExceptions()
A_LO, A_HI = 10**2.5, 1e5   # m^2
AREA_PER_DECADE = 4
BAND = 8.0                  # m
N_MIN = 30
A_BREAK = 1e4               # m^2
STEP = 5.0                  # m
EDGE = 50.0                 # m


def ames_points(path):
    pts = []
    for f in json.load(open(path))['features']:
        g = f['geometry']
        parts = g['coordinates'] if g['type'] == 'MultiLineString' else [g['coordinates']]
        for p in parts:
            p = np.asarray(p, float)[:, :2]
            s = np.r_[0.0, np.cumsum(np.hypot(*np.diff(p, axis=0).T))]
            si = np.arange(0.0, s[-1], STEP)
            pts.append(np.column_stack((np.interp(si, s, p[:, 0]), np.interp(si, s, p[:, 1]))))
    return np.vstack(pts)


def explained(rank, *groups):
    """1 - SS(rank about the group means) / SS(rank about the one mean)."""
    key = np.zeros(rank.size, int)
    for g in groups:
        key = key * (g.max() + 1) + g
    _, inv = np.unique(key, return_inverse=True)
    mean = np.bincount(inv, rank) / np.bincount(inv)
    return 1.0 - ((rank - mean[inv])**2).sum() / ((rank - rank.mean())**2).sum()


def main(rasters, dem_path, ames_path, heads_path, out):
    gt = gdal.Open(dem_path).GetGeoTransform()
    dx = gt[1]
    d = np.load(os.path.join(rasters, 'rasters.npz'))
    z = d['filled'].astype(float)
    a = d['a_d8'].astype(float)
    nr, nc = z.shape
    gy, gx = np.gradient(z, dx)
    slope = np.hypot(gx, gy)
    print('RASTERS %s: %d x %d cells of %g m; elevation %.1f to %.1f m'
          % (rasters, nr, nc, dx, z.min(), z.max()))

    def rc(x, y):
        return (((gt[3] - y) / dx).astype(int), ((x - gt[0]) / dx).astype(int))

    pts = ames_points(ames_path)
    ins = ((pts[:, 0] > gt[0]) & (pts[:, 0] < gt[0] + nc * dx)
           & (pts[:, 1] < gt[3]) & (pts[:, 1] > gt[3] - nr * dx))
    pts = pts[ins]
    za = z[rc(pts[:, 0], pts[:, 1])]
    x0, y0 = pts.mean(axis=0)
    G = np.column_stack((np.ones(len(pts)), pts[:, 0] - x0, pts[:, 1] - y0))
    c = np.linalg.lstsq(G, za, rcond=None)[0]
    res = za - G @ c
    print('\nAmes line: %d points every %g m inside the DEM; elevation 25th, median, '
          '75th: %.1f, %.1f, %.1f m.' % ((len(pts),  STEP) + tuple(np.percentile(za, [25, 50, 75]))))
    print('Plane through them: %.1f m at the centroid; gradient %+.5f east, %+.5f north '
          '(dip %.2f m per km towards azimuth %.0f); misfit of the points about it: RMS '
          '%.1f m, 10th to 90th percentile %+.1f to %+.1f m (about the one mean: RMS %.1f m).'
          % (c[0], c[1], c[2], 1e3 * np.hypot(c[1], c[2]),
             np.degrees(np.arctan2(-c[1], -c[2])) % 360, res.std(),
             *np.percentile(res, [10, 90]), za.std()))
    ii, jj = np.indices(z.shape)
    xx = gt[0] + (jj + 0.5) * dx
    yy = gt[3] - (ii + 0.5) * dx
    h = z - (c[0] + c[1] * (xx - x0) + c[2] * (yy - y0))
    print('Plane elevation over the DEM: %.1f to %.1f m.' % ((z - h).min(), (z - h).max()))

    use = ((a >= A_LO) & (a < A_HI) & (jj * dx > EDGE) & (jj * dx < nc * dx - EDGE)
           & (ii * dx > EDGE) & (ii * dx < nr * dx - EDGE))
    A, S, H = a[use], slope[use], h[use]
    print('\nCells used: %g <= a_d8 < %g m^2 and >= %g m from the edge: %d (%.4f of the '
          'DEM). Gradient exactly 0 (pit-filled flats): %d of them.'
          % (A_LO, A_HI, EDGE, use.sum(), use.mean(), (S == 0).sum()))
    ea = 10**np.arange(np.log10(A_LO), np.log10(A_HI) + 1e-9, 1.0 / AREA_PER_DECADE)
    ia = np.clip(np.digitize(A, ea) - 1, 0, len(ea) - 2)
    eh = np.arange(np.floor(H.min() / BAND) * BAND, H.max() + BAND, BAND)
    ih = np.digitize(H, eh) - 1
    ca = np.sqrt(ea[:-1] * ea[1:])

    print('\n1. Per area bin. Columns: a_d8 [m^2]; cells; median gradient; h [m] at the '
          '10th, 25th, 50th, 75th, 90th percentile.')
    for k in range(len(ea) - 1):
        m = ia == k
        print('%7.0f-%-7.0f %6d %6.3f  %s' % (ea[k], ea[k + 1], m.sum(), np.median(S[m]),
              ' '.join('%+6.1f' % v for v in np.percentile(H[m], [10, 25, 50, 75, 90]))))

    print('\n2. Median gradient, height band (rows, h [m]) by area bin (columns, lower '
          'edge [m^2]); blank where fewer than %d cells. Last columns: cells in the band; '
          'theta for A < %g and for A >= %g m^2.' % (N_MIN, A_BREAK, A_BREAK))
    print('   h [m]   ' + ' '.join('%6.0f' % v for v in ea[:-1]) + '    cells  theta< theta>=')
    med = np.full((len(eh) - 1, len(ea) - 1), np.nan)
    for b in range(len(eh) - 1):
        for k in range(len(ea) - 1):
            m = (ih == b) & (ia == k)
            if m.sum() >= N_MIN:
                med[b, k] = np.median(S[m])
        if np.isfinite(med[b]).sum() == 0:
            continue
        th = []
        for side in (ca < A_BREAK, ca >= A_BREAK):
            g = side & np.isfinite(med[b]) & (med[b] > 0)
            th.append('%6.2f' % -np.polyfit(np.log10(ca[g]), np.log10(med[b, g]), 1)[0]
                      if g.sum() >= 3 else '      ')
        print('%+4.0f%+4.0f  ' % (eh[b], eh[b + 1])
              + ' '.join('%6.3f' % v if np.isfinite(v) else '      ' for v in med[b])
              + ' %8d  %s %s' % ((ih == b).sum(), th[0], th[1]))
    print('   (theta needs at least 3 printed bins on its side.)')

    rank = rankdata(S)
    print('\n3. Share of the sum of squares of the rank of the gradient (%d cells) '
          'accounted for by: area bin alone %.3f; height band alone %.3f; the two '
          'together (each cell of the table its own group) %.3f.'
          % (rank.size, explained(rank, ia), explained(rank, ih), explained(rank, ia, ih)))
    for name, m in (('A < %g m^2' % A_BREAK, A < A_BREAK), ('A >= %g m^2' % A_BREAK, A >= A_BREAK)):
        r = rankdata(S[m])
        print('   %s (%d cells): area bin %.3f; height band %.3f; together %.3f'
              % (name, m.sum(), explained(r, ia[m]), explained(r, ih[m]),
                 explained(r, ia[m], ih[m])))

    field = np.loadtxt(heads_path, delimiter=',', skiprows=1)
    hf = h[rc(field[:, 0], field[:, 1])]
    print('\n4. Field heads (%d): h [m] min, 10th, 25th, median, 75th, 90th, max: %s'
          % (len(hf), ', '.join('%+.1f' % v for v in np.percentile(hf, [0, 10, 25, 50, 75, 90, 100]))))

    fig, ax = plt.subplots(1, 2, figsize=(11, 4.6))
    rows = [b for b in range(len(eh) - 1) if np.isfinite(med[b]).sum() >= 3]
    cm = plt.get_cmap('viridis')
    for n, b in enumerate(rows):
        ax[0].plot(ca, med[b], '-o', ms=3, lw=1.5, color=cm(n / max(len(rows) - 1, 1)),
                   label='%+.0f to %+.0f m' % (eh[b], eh[b + 1]))
    allmed = [np.median(S[ia == k]) for k in range(len(ea) - 1)]
    ax[0].plot(ca, allmed, 'k--', lw=2, label='all heights')
    ax[0].axvline(A_BREAK, color='0.6', lw=0.8)
    ax[0].set(xscale='log', yscale='log', xlabel='Drainage area (D8) [m$^2$]',
              ylabel='Median gradient', title='By height against the Ames plane')
    ax[0].legend(fontsize=7, title='h', title_fontsize=7, loc='lower left')
    cb = plt.get_cmap('plasma')
    hc = 0.5 * (eh[:-1] + eh[1:])
    for k in range(len(ea) - 1):
        ax[1].plot(hc, med[:, k], '-o', ms=3, lw=1.5, color=cb(k / (len(ea) - 2)),
                   label='%.0f' % ea[k])
    ax[1].axvline(0, color='0.6', lw=0.8)
    ax[1].hist(hf, bins=eh, weights=np.full(hf.size, 0.004), bottom=0.0, color='0.8',
               label='field heads')
    ax[1].set(yscale='log', xlabel='h: elevation minus Ames plane [m]',
              ylabel='Median gradient', title='By drainage area')
    ax[1].legend(fontsize=7, title='a_d8 from [m$^2$]', title_fontsize=7, ncol=2)
    fig.suptitle('Mid Bailey Run, 2 m smoothing: gradient against drainage area and '
                 'against height relative to the Ames limestone', fontsize=10)
    fig.tight_layout()
    fig.savefig(out, dpi=150)
    print('\nFigure: %s' % out)


if __name__ == '__main__':
    print(__doc__)
    main(*sys.argv[1:6])
