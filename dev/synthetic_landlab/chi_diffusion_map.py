"""Map of the heads that chi with diffusion gives on a synthetic landscape,
over the known tips. (Andy, 22 November 2026.)

Inputs: RUN and LINES as chi_diffusion_known.py (which must have been run:
LINES/rasters.npz, LINES/known_tips.csv); LC [m], the one l_c for the
landscape that chi_diffusion.py printed for `a from lines`.

A chi_D head is a cell where a (A / A_0)^m >= LC whose donor of largest D8
area is below LC (or that has no donor), not on the DEM's edge: the first
cell down a main stem past the cross-over, the rule of the known tips with
chi_diffusion.py's cross-over in place of I >= 1/2. a is a_line / cell
(floored at one cell), A the D8 area, A_0 and m chi_diffusion.py's.
Printed: the counts, and the distance from each kind of point to the nearest
of the other. Figure: hillshade (light from the northwest, 45 degrees), the
whole DEM and the window ZOOM.

    python3 dev/synthetic_landlab/chi_diffusion_map.py RUN LINES LC OUT.png
"""
import os
import sys

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib.colors import LightSource  # noqa: E402
from osgeo import gdal  # noqa: E402
from scipy.spatial import cKDTree  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(os.path.dirname(HERE), 'flowline_heads'))
sys.path.insert(0, os.path.dirname(os.path.dirname(HERE)))
import hillslope_channel_split as hs  # noqa: E402
from rivernetworkx import dreich  # noqa: E402

gdal.UseExceptions()
ZOOM = (300.0, 700.0, 500.0, 900.0)   # m from the west and south edges: x0, x1, y0, y1


def main(run, lines, lc, out):
    lc = float(lc)
    gt = gdal.Open(os.path.join(run, 'dem_2m.tif')).GetGeoTransform()
    dx = gt[1]
    r = np.load(os.path.join(lines, 'rasters.npz'))
    filled = r['filled'].astype(float)
    nr, nc = filled.shape
    fi = dreich.build_flowinfo(r['filled'], cellsize=dx)
    dreich.contributing_area(fi)
    row_of, col_of, recv, N = fi['row_of'], fi['col_of'], fi['recv'], fi['N']
    area = fi['ncontrib'] * dx * dx
    a = np.maximum(r['a_line'][row_of, col_of].astype(float), dx * dx) / dx
    v = a * (area / hs.A_0) ** hs.M_OVER_N
    node = np.arange(N)
    has = recv != node
    o = np.argsort(area[has], kind='stable')
    big = np.full(N, -1)
    big[recv[has][o]] = node[has][o]
    edge = (row_of == 0) | (col_of == 0) | (row_of == nr - 1) | (col_of == nc - 1)
    head = (v >= lc) & ((big < 0) | (v[np.maximum(big, 0)] < lc)) & ~edge & has
    x = (col_of + 0.5) * dx                 # m from the west edge
    y = (nr - row_of - 0.5) * dx            # m from the south edge
    hxy = np.column_stack((x[head], y[head]))
    k = np.loadtxt(os.path.join(lines, 'known_tips.csv'), delimiter=',', skiprows=1)
    kxy = np.column_stack((k[:, 0] - gt[0], k[:, 1] - (gt[3] - nr * dx)))
    print('l_c = %g m, a from the traced lines, A_0 = %g m^2, m = %g'
          % (lc, hs.A_0, hs.M_OVER_N))
    print('chi_D heads: %d; known tips (known_tips.csv): %d' % (len(hxy), len(kxy)))
    for name, p, t in (('chi_D head to the nearest known tip', hxy, kxy),
                       ('known tip to the nearest chi_D head', kxy, hxy)):
        d = cKDTree(t).query(p)[0]
        print('  %s [m]: 25th %.1f, median %.1f, 75th %.1f, 90th %.1f; within 5, 10, '
              '20 m: %.2f %.2f %.2f' % ((name,) + tuple(np.percentile(d, [25, 50, 75, 90]))
                                         + tuple(np.mean(d <= w) for w in (5, 10, 20))))

    shade = LightSource(315, 45).hillshade(filled, vert_exag=2, dx=dx, dy=dx)
    ext = (0, nc * dx, 0, nr * dx)
    fig, axs = plt.subplots(1, 2, figsize=(15, 8))
    for ax, win, s in ((axs[0], ext, 5), (axs[1], ZOOM, 34)):
        ax.imshow(shade, cmap='gray', extent=ext, vmin=0.1, vmax=1.0)
        ax.scatter(kxy[:, 0], kxy[:, 1], s=s * 2.6, facecolors='none', edgecolors='#1f6fd0',
                   linewidths=0.6 if s < 10 else 1.3,
                   label='known tip: stream power first does half the work (%d)' % len(kxy))
        ax.scatter(hxy[:, 0], hxy[:, 1], s=s, c='#e8590c', linewidths=0,
                   label=r'head from $\chi$ with diffusion, $\ell_c$ = %g m (%d)'
                   % (lc, len(hxy)))
        ax.set_xlim(win[0], win[1])
        ax.set_ylim(win[2], win[3])
        ax.set_xlabel('distance east [m]')
        ax.set_ylabel('distance north [m]')
    x0, x1, y0, y1 = ZOOM
    axs[0].plot([x0, x1, x1, x0, x0], [y0, y0, y1, y1, y0], color='k', lw=1)
    axs[0].set_title('uniform_dep0: whole landscape (open edge at the south)')
    axs[1].set_title('the outlined window')
    h, lab = axs[1].get_legend_handles_labels()
    fig.legend(h, lab, loc='lower center', ncols=2, frameon=False, fontsize=11)
    fig.tight_layout(rect=(0, 0.06, 1, 1))
    fig.savefig(out, dpi=130)
    print('figure: %s' % out)


if __name__ == '__main__':
    main(*sys.argv[1:5])
