"""Is the poor fit of the hillslope chi_h at Mid Bailey Run a break in D at
the cap rock? (Andy, 24 November 2026: "The hillslope chi values seem to not
do so well. Could this be about the break in D?")

With linear diffusion at steady state the hillslope gradient is G = (U/D) a,
and the curvature is -lap z = U/D, so both G / a and -lap z estimate U/D
[1/m] cell by cell. A break in D at a contact predicts that each is a step
function of height h against the Ames plane (caprock_elevation.py) and does
NOT depend on a inside a height band (G ~ a^1 there). A flux law that is not
linear in gradient predicts a dependence on a at every height.

Inputs as caprock_elevation.py, with RASTERS holding a_len (the 2 m smoothed,
pit-filled DEM and its traced lines) and LC the landscape l_c. Cells used:
convex (five-point Laplacian < 0), on the hillslope side of the 50/50 line
(a (A/A_0)^m < l_c), a >= A_MIN, and >= EDGE from the DEM's edge.
Printed, by height band of BAND: cells; median gradient; median -lap z;
median G / a; the exponent p of G ~ a^p (least squares on the medians of the
a bins of that band with >= N_MIN cells; 1 for linear diffusion); then the
table of median G by height band and a bin.

Choices (Claude's; proposals): BAND 8 m, a bins by factors of 2 from A_MIN
4 m, N_MIN 300, EDGE 50 m.

    python3 dev/flowline_heads/caprock_hillslope.py RASTERS DEM AMES LC OUT
"""
import os
import sys

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from osgeo import gdal  # noqa: E402
from scipy import ndimage  # noqa: E402

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import caprock_elevation as ce  # noqa: E402
import hillslope_channel_split as hs  # noqa: E402

gdal.UseExceptions()
BAND = 8.0
A_MIN = 4.0
N_MIN = 300
EDGE = 50.0


def main(rasters, dem_path, ames_path, lc, out):
    lc = float(lc)
    gt = gdal.Open(dem_path).GetGeoTransform()
    dx = gt[1]
    d = np.load(os.path.join(rasters, 'rasters.npz'))
    z = d['filled'].astype(float)
    A = d['a_d8'].astype(float)
    a = np.maximum(d['a_len'].astype(float), dx * dx) / dx
    nr, nc = z.shape
    gy, gx = np.gradient(z, dx)
    G = np.hypot(gx, gy)
    lap = ndimage.laplace(z) / dx**2
    pts = ce.ames_points(ames_path)
    ins = ((pts[:, 0] > gt[0]) & (pts[:, 0] < gt[0] + nc * dx)
           & (pts[:, 1] < gt[3]) & (pts[:, 1] > gt[3] - nr * dx))
    pts = pts[ins]
    za = z[((gt[3] - pts[:, 1]) / dx).astype(int), ((pts[:, 0] - gt[0]) / dx).astype(int)]
    x0, y0 = pts.mean(axis=0)
    c = np.linalg.lstsq(np.column_stack((np.ones(len(pts)), pts[:, 0] - x0, pts[:, 1] - y0)),
                        za, rcond=None)[0]
    ii, jj = np.indices(z.shape)
    h = z - (c[0] + c[1] * (gt[0] + (jj + 0.5) * dx - x0) + c[2] * (gt[3] - (ii + 0.5) * dx - y0))
    use = ((lap < 0) & (a * (A / hs.A_0) ** hs.M_OVER_N < lc) & (a >= A_MIN)
           & (jj * dx > EDGE) & (jj * dx < nc * dx - EDGE)
           & (ii * dx > EDGE) & (ii * dx < nr * dx - EDGE))
    print('RASTERS %s; l_c = %g m. Cells used: %d (%.3f of the DEM).'
          % (rasters, lc, use.sum(), use.mean()))
    a_, G_, L_, h_ = a[use], G[use], -lap[use], h[use]
    ea = A_MIN * 2.0 ** np.arange(0, 8)
    ia = np.clip(np.digitize(a_, ea) - 1, 0, len(ea) - 2)
    eh = np.arange(np.floor(h_.min() / BAND) * BAND, h_.max() + BAND, BAND)
    ih = np.digitize(h_, eh) - 1
    ca = np.sqrt(ea[:-1] * ea[1:])
    med = np.full((len(eh) - 1, len(ea) - 1), np.nan)
    print('\nBy height band. Columns: h [m]; cells; median gradient G; median -lap z '
          '[1/m]; median G / a [1/m]; p of G ~ a^p; then median G in the a bins from '
          + ', '.join('%g' % v for v in ea[:-1]) + ' m (blank: fewer than %d cells).' % N_MIN)
    rows = []
    for b in range(len(eh) - 1):
        m = ih == b
        if m.sum() < N_MIN:
            continue
        for k in range(len(ea) - 1):
            mk = m & (ia == k)
            if mk.sum() >= N_MIN:
                med[b, k] = np.median(G_[mk])
        g = np.isfinite(med[b])
        p = np.polyfit(np.log(ca[g]), np.log(med[b, g]), 1)[0] if g.sum() >= 3 else np.nan
        rows.append((b, np.median(L_[m]), np.median(G_[m] / a_[m]), p))
        print('%+4.0f%+4.0f %8d %6.3f %8.4f %8.4f %6.2f  ' % (
            eh[b], eh[b + 1], m.sum(), np.median(G_[m]), rows[-1][1], rows[-1][2], p)
            + ' '.join('%5.3f' % v if np.isfinite(v) else '     ' for v in med[b]))
    g = np.array([np.median(G_[ia == k]) for k in range(len(ea) - 1)])
    print('all heights: p = %.2f over the a bins; median -lap z %.4f; median G / a %.4f'
          % (np.polyfit(np.log(ca), np.log(g), 1)[0], np.median(L_), np.median(G_ / a_)))

    fig, ax = plt.subplots(1, 2, figsize=(11, 4.4))
    cm = plt.get_cmap('viridis')
    for n, (b, _, _, _) in enumerate(rows):
        ax[0].plot(ca, med[b], '-o', ms=3, color=cm(n / max(len(rows) - 1, 1)),
                   label='%+.0f to %+.0f m' % (eh[b], eh[b + 1]))
    ax[0].plot(ca, 0.3 * ca / ca[-1], color='0.6', lw=0.8, ls='--', label='$G \\propto a$')
    ax[0].set(xscale='log', yscale='log', xlabel='Specific catchment area $a$ [m]',
              ylabel='Median gradient', title='Hillslope gradient against $a$, by height')
    ax[0].legend(fontsize=7, title='h against the Ames plane', title_fontsize=7)
    hc = [0.5 * (eh[b] + eh[b + 1]) for b, _, _, _ in rows]
    ax[1].plot(hc, [r[1] for r in rows], '-o', color='#1f6fb4', label=r'median $-\nabla^2 z$')
    ax[1].plot(hc, [r[2] for r in rows], '-o', color='#c2571a', label='median $G / a$')
    ax[1].axvline(0, color='0.6', lw=0.8)
    ax[1].set(yscale='log', xlabel='h: elevation minus Ames plane [m]',
              ylabel='Apparent $U/D$ [1/m]', title='Two estimates of $U/D$, by height')
    ax[1].legend(fontsize=8)
    fig.suptitle('Mid Bailey Run, 2 m smoothing: convex hillslope cells', fontsize=10)
    fig.tight_layout()
    fig.savefig(out, dpi=150)
    print('\nFigure: %s' % out)


if __name__ == '__main__':
    print(__doc__)
    main(*sys.argv[1:6])
