"""The hillslope-to-fluvial switch as a line on the map, from chi with
diffusion, beside the known one. (Andy, 22 November 2026.)

Inputs: RUN and LINES as chi_diffusion_known.py (which must have been run:
LINES/rasters.npz; RUN/params.json); LC [m], the one l_c for the landscape
that chi_diffusion.py printed for `a from lines`.

chi_D's integrand has two terms, (A/A_0)^m for stream power and l_c / a for
diffusion. At every cell the share that is stream power's is
    F = v / (v + LC),   v = a (A / A_0)^m
(a = a_line / cell, floored at one cell; A the D8 area; A_0 and m
chi_diffusion.py's). F = 1/2 is the cross-over, a (A/A_0)^m = l_c. It uses
the DEM and LC only.
The known share is I = K A^m S / E, S the drop to the D8 receiver over the
step, from the run's own K, U and m (E = U; in a layered snapshot each
cell's own K and E: known_share.py; nan cells are left out of the counts)
(clipped to 0-1 for the figure only). In a layered snapshot the layer
contacts are drawn in yellow.
The black line is the 1/2 contour of each, on cell values, no smoothing.
The magenta line, the same on both rows, is where the ground's curvature is
zero: the 0 contour of the five-point Laplacian of the DEM,
(sum of the four edge neighbors - 4 z) / dx^2, no smoothing. Printed for
it: the cells with Laplacian >= 0 and the two shares there and just outside.
Printed: cells on each side of 1/2 by both, and the rank correlation.
Cells on the DEM's edge are left out of the counts.

    python3 dev/synthetic_landlab/chi_diffusion_domains.py RUN LINES LC OUT.png
"""
import os
import sys

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from scipy.stats import spearmanr  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(os.path.dirname(HERE), 'flowline_heads'))
sys.path.insert(0, os.path.dirname(os.path.dirname(HERE)))
import hillslope_channel_split as hs  # noqa: E402
from rivernetworkx import dreich  # noqa: E402
import known_share  # noqa: E402
from osgeo import gdal  # noqa: E402

ZOOM = (300.0, 700.0, 500.0, 900.0)   # m from the west and south edges: x0, x1, y0, y1
ZOOM2 = (425.0, 525.0, 635.0, 735.0)  # one valley's upper end, inside ZOOM


def main(run, lines, lc, out):
    lc = float(lc)
    p, fields, layered = known_share.load(run)
    U, K, m, dx = p['U_m_per_yr'], p['K'], p['m'], p['dx_m']
    r = np.load(os.path.join(lines, 'rasters.npz'))
    filled = r['filled']
    nr, nc = filled.shape
    fi = dreich.build_flowinfo(filled, cellsize=dx)
    dreich.contributing_area(fi)
    row_of, col_of, recv = fi['row_of'], fi['col_of'], fi['recv']
    area = fi['ncontrib'] * dx * dx
    z = filled[row_of, col_of].astype(float)
    step = np.where(fi['flc'] == 2, np.sqrt(2.0) * dx, dx)
    a = np.maximum(r['a_line'][row_of, col_of].astype(float), dx * dx) / dx
    v = a * (area / hs.A_0) ** hs.M_OVER_N
    F = np.zeros((nr, nc))
    F[row_of, col_of] = v / (v + lc)
    I = np.zeros((nr, nc))
    I[row_of, col_of] = known_share.share(p, fields, row_of, col_of, area,
                                          (z - z[recv]) / step)
    inner = np.zeros((nr, nc), bool)
    inner[1:-1, 1:-1] = True
    inner &= np.isfinite(I)
    I = np.nan_to_num(I)
    layer = (gdal.Open(os.path.join(run, 'layer_2m.tif')).ReadAsArray().astype(float)
             if layered else None)
    f, k = F[inner] >= 0.5, I[inner] >= 0.5
    print('l_c = %g m; a from the traced lines; A_0 = %g m^2; m = %g; U %g, K %g'
          % (lc, hs.A_0, hs.M_OVER_N, U, K))
    print('cells not on the edge%s: %d' % (' and with E enough for I' if layered else '',
                                           inner.sum()))
    print('  fluvial (>= 1/2) by chi_D: %d (%.4f); known: %d (%.4f)'
          % (f.sum(), f.mean(), k.sum(), k.mean()))
    print('  both fluvial %d; chi_D only %d; known only %d; both hillslope %d'
          % ((f & k).sum(), (f & ~k).sum(), (~f & k).sum(), (~f & ~k).sum()))
    print('  of the known fluvial cells, chi_D calls fluvial: %.3f; of chi_D\'s, '
          'known fluvial: %.3f' % ((f & k).sum() / k.sum(), (f & k).sum() / f.sum()))
    print('  rank correlation of F with I over those cells: %.3f'
          % spearmanr(F[inner], I[inner])[0])
    zf = filled.astype(float)
    lap = np.zeros((nr, nc))
    lap[1:-1, 1:-1] = (zf[:-2, 1:-1] + zf[2:, 1:-1] + zf[1:-1, :-2] + zf[1:-1, 2:]
                       - 4 * zf[1:-1, 1:-1]) / dx**2
    c = lap[inner] >= 0
    print('  Laplacian >= 0 (concave or flat): %d cells (%.4f); of them known '
          'fluvial (I >= 1/2) %.3f, fluvial by chi_D %.3f'
          % (c.sum(), c.mean(), (c & k).sum() / c.sum(), (c & f).sum() / c.sum()))
    print('    known I there: quartiles %.3f %.3f %.3f; F there: %.3f %.3f %.3f'
          % (tuple(np.percentile(I[inner][c], [25, 50, 75]))
             + tuple(np.percentile(F[inner][c], [25, 50, 75]))))
    print('  convex cells (Laplacian < 0) with known I >= 1/2: %d; with F >= 1/2: %d'
          % ((~c & k).sum(), (~c & f).sum()))
    print('  Laplacian [1/m] by known I (base U/D = %g): ' % (U / p['D_m2_per_yr']) + '; '.join(
        'I %.1f-%.1f: median %.5f' % (lo, hi, np.median(
            lap[inner][(I[inner] >= lo) & (I[inner] < hi)]))
        for lo, hi in ((0, 0.1), (0.4, 0.6), (0.6, 0.9))))
    for lo, hi in ((0, 0.1), (0.1, 0.3), (0.3, 0.5), (0.5, 0.7), (0.7, 0.9), (0.9, 9)):
        s = (I[inner] >= lo) & (I[inner] < hi)
        print('  known I in [%.1f, %s): %7d cells; F quartiles %.3f %.3f %.3f'
              % ((lo, '%.1f' % hi if hi < 9 else 'inf', s.sum())
                 + tuple(np.percentile(F[inner][s], [25, 50, 75]))))

    ext = (0, nc * dx, 0, nr * dx)
    fig, axs = plt.subplots(2, 3, figsize=(21, 14.6))
    rows = ((F, r'from $\chi$ with diffusion ($\ell_c$ = %g m; DEM only)' % lc),
            (np.clip(I, 0, 1), r'known: $K A^m S / U$'))
    for i, (g, name) in enumerate(rows):
        for j, win in enumerate((ext, ZOOM, ZOOM2)):
            ax = axs[i, j]
            im = ax.imshow(g, cmap='BrBG', vmin=0, vmax=1, extent=ext, interpolation='nearest')
            ax.contour(np.linspace(dx / 2, nc * dx - dx / 2, nc),
                       np.linspace(nr * dx - dx / 2, dx / 2, nr), g, levels=[0.5],
                       colors='k', linewidths=(0.5, 1.1, 2.0)[j])
            ax.contour(np.linspace(dx / 2, nc * dx - dx / 2, nc),
                       np.linspace(nr * dx - dx / 2, dx / 2, nr), lap, levels=[0.0],
                       colors='#e6007e', linewidths=(0.3, 0.8, 1.8)[j])
            if layered:
                ax.contour(np.linspace(dx / 2, nc * dx - dx / 2, nc),
                           np.linspace(nr * dx - dx / 2, dx / 2, nr), layer,
                           levels=np.arange(layer.min() + 0.5, layer.max()),
                           colors='#ffd400', linewidths=(0.4, 0.8, 1.4)[j])
            ax.set_xlim(win[0], win[1])
            ax.set_ylim(win[2], win[3])
            ax.set_xlabel('distance east [m]')
            ax.set_ylabel('distance north [m]')
            ax.set_title(name + ('', ': the outlined window', ': one valley\'s upper end')[j],
                         fontsize=11)
        x0, x1, y0, y1 = ZOOM
        axs[i, 0].plot([x0, x1, x1, x0, x0], [y0, y0, y1, y1, y0], color='0.3', lw=1)
        x0, x1, y0, y1 = ZOOM2
        axs[i, 1].plot([x0, x1, x1, x0, x0], [y0, y0, y1, y1, y0], color='0.3', lw=1)
    fig.tight_layout(rect=(0, 0.07, 1, 1))
    cb = fig.colorbar(im, cax=fig.add_axes([0.25, 0.05, 0.5, 0.012]), orientation='horizontal')
    cb.set_label('share of the work done by stream power (0 hillslope, 1 fluvial); '
                 'black line: share 1/2; magenta line: zero curvature of the ground'
                 + ('; yellow: layer contacts' if layered else ''))
    fig.savefig(out, dpi=120)
    print('figure: %s' % out)


if __name__ == '__main__':
    main(*sys.argv[1:5])
