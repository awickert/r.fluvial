"""The zero-curvature line and the 50/50 line of chi with diffusion on one
map, at each smoothing length. (Andy, 22 November 2026.)

Inputs (none is written to): DEM, the bare-earth GeoTIFF (SIGMA 0, and the
hillshade); SMOOTHED, the output directory of zero_curvature_heads.py and
chi_diffusion_smoothed.py (dem_sigma<SIGMA>m.tif, sigma<SIGMA>m/rasters.npz,
chi_diffusion_smoothed.txt); HEADS, the field heads; RASTERS0, the rasters
directory of the DEM itself.

Per SIGMA in zero_curvature_heads.SIGMAS, both lines are of the SAME smoothed
surface:
  zero curvature   the 0 contour of the five-point Laplacian of the smoothed
                   DEM (not pit-filled), as zero_curvature_heads.py;
  50/50            the 1/2 contour of F = v / (v + l_c), v = a (A / A_0)^m,
                   as chi_diffusion_smoothed.py: a, A from that surface's
                   rasters.npz, and l_c and the kind of `a` READ from the
                   line 'SIGMA <SIGMA> m: one l_c for the landscape ...' of
                   chi_diffusion_smoothed.txt (nothing is fitted here).
Printed per SIGMA: l_c and `a` as read; the share of the DEM that is concave
(Laplacian >= 0), that is fluvial (F >= 1/2), and that is both; and of the
fluvial cells, the share that are concave.
Figure SMOOTHED/curvature_chi_contours.png: hillshade of DEM (light from the
northwest at 45 degrees), PAD around the field heads.

    python3 dev/flowline_heads/curvature_chi_contours.py DEM SMOOTHED HEADS RASTERS0
"""
import os
import re
import sys

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib.colors import LightSource  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from osgeo import gdal  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.dirname(os.path.dirname(HERE)))
import hillslope_channel_split as hs  # noqa: E402
from rivernetworkx import dreich  # noqa: E402
from zero_curvature_heads import PAD, SIGMAS  # noqa: E402

gdal.UseExceptions()


def main(dem_path, smoothed, heads_path, rasters0):
    ds = gdal.Open(dem_path)
    gt = ds.GetGeoTransform()
    dx = gt[1]
    z0 = ds.ReadAsArray().astype(float)
    nr, nc = z0.shape
    x = gt[0] + (np.arange(nc) + 0.5) * dx
    y = gt[3] - (np.arange(nr) + 0.5) * dx
    field = np.loadtxt(heads_path, delimiter=',', skiprows=1)
    table = open(os.path.join(smoothed, 'chi_diffusion_smoothed.txt')).read()
    shade = LightSource(315, 45).hillshade(z0, vert_exag=2, dx=dx, dy=dx)
    fig, axs = plt.subplots(3, 4, figsize=(30, 27))
    for ax in axs.ravel()[len(SIGMAS):]:
        ax.axis('off')
    print('Columns: SIGMA [m]; l_c [m] and `a`, as read; share of the DEM concave '
          '(Laplacian >= 0); fluvial (F >= 1/2); both; of the fluvial cells, share concave; '
          'of the concave cells, share fluvial.')
    for sigma, ax in zip(SIGMAS, axs.ravel()):
        m = re.search(r'^SIGMA %g m: one l_c for the landscape \(a from (\w+)\) = (\S+) m'
                      % sigma, table, re.M)
        which, lc = m.group(1), float(m.group(2))
        zs = z0 if sigma == 0 else gdal.Open(os.path.join(
            smoothed, 'dem_sigma%gm.tif' % sigma)).ReadAsArray().astype(float)
        lap = np.full((nr, nc), np.nan)
        lap[1:-1, 1:-1] = (zs[:-2, 1:-1] + zs[2:, 1:-1] + zs[1:-1, :-2] + zs[1:-1, 2:]
                           - 4 * zs[1:-1, 1:-1]) / dx**2
        r = np.load(os.path.join(rasters0 if sigma == 0 else
                                 os.path.join(smoothed, 'sigma%gm' % sigma), 'rasters.npz'))
        fi = dreich.build_flowinfo(r['filled'], cellsize=dx)
        dreich.contributing_area(fi)
        row_of, col_of = fi['row_of'], fi['col_of']
        area = fi['ncontrib'] * dx * dx
        a = (np.maximum(r['a_line'][row_of, col_of].astype(float), dx * dx) / dx
             if which == 'lines' else area / dx)
        v = a * (area / hs.A_0) ** hs.M_OVER_N
        F = np.zeros((nr, nc))
        F[row_of, col_of] = v / (v + lc)
        inner = np.isfinite(lap)
        c, f = lap[inner] >= 0, F[inner] >= 0.5
        print('%5g  %6g %-5s  %.3f  %.3f  %.3f  %.3f  %.3f'
              % (sigma, lc, which, c.mean(), f.mean(), (c & f).mean(),
                 (c & f).sum() / f.sum(), (c & f).sum() / c.sum()))
        ax.imshow(shade, cmap='gray', vmin=0.1, vmax=1.0,
                  extent=(gt[0], gt[0] + nc * dx, gt[3] - nr * dx, gt[3]))
        ax.contour(x, y, lap, levels=[0.0], colors='#1f6fd0', linewidths=0.5)
        ax.contour(x, y, F, levels=[0.5], colors='#e8590c', linewidths=0.6)
        ax.scatter(field[:, 0], field[:, 1], s=45, facecolors='#ffd400', edgecolors='k',
                   linewidths=0.8, zorder=5)
        ax.set_xlim(field[:, 0].min() - PAD, field[:, 0].max() + PAD)
        ax.set_ylim(field[:, 1].min() - PAD, field[:, 1].max() + PAD)
        ax.set_title('smoothing %g m; $\\ell_c$ = %g m (a from %s)' % (sigma, lc, which))
    fig.legend(handles=[Line2D([], [], color='#1f6fd0', label='zero curvature of the smoothed DEM'),
                        Line2D([], [], color='#e8590c', label='50/50 line of chi with diffusion'),
                        Line2D([], [], marker='o', ls='', mfc='#ffd400', mec='k',
                               label='field head')],
               loc='lower right', bbox_to_anchor=(0.97, 0.12), fontsize=18, frameon=False)
    fig.tight_layout()
    out = os.path.join(smoothed, 'curvature_chi_contours.png')
    fig.savefig(out, dpi=80)
    print('figure: %s' % out)


if __name__ == '__main__':
    print(__doc__)
    main(*sys.argv[1:5])
