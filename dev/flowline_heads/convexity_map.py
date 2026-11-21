"""The convexity = 0 lines in map view: do they draw continuous lines between
hillslope and valley domains? (Andy, 21 November 2026.)

Input: RASTERS (rasters.npz of flowline_convergence.py; `filled` and `a_d8`
are used), DEM (georeference), HEADS (field heads).

For each smoothing length in SIGMAS the Laplacian of the Gaussian-smoothed,
pit-filled DEM is computed; "concave" is Laplacian > 0. The VALLEY DOMAIN is
the concave ground that is connected (8 neighbors) to the D8 network of
drainage area >= A_STOP (head_profiles.A_STOP): the concave region one can
walk up from the trunk streams without crossing convex ground. Printed, per
smoothing: the share of the DEM that is concave; the share that is valley
domain; the number of separate concave patches and the share of concave
ground in the valley domain (1 would mean the lines are continuous and
enclose one connected domain); and how many field heads lie inside the
valley domain, with their straight-line distance to its edge.

The figure draws the valley domain's edge for each smoothing on the shaded
relief, with the field heads.

    python3 dev/flowline_heads/convexity_map.py RASTERS DEM HEADS OUT.png
"""
import os
import sys

import numpy as np
from osgeo import gdal
from scipy import ndimage

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import head_profiles as hp  # noqa: E402

gdal.UseExceptions()
SIGMAS = (2.0, 5.0, 10.0)                       # m
COLORS = {2.0: '#eda100', 5.0: '#eb6834', 10.0: '#1baf7a'}
PAD = 120.0


def main(rasters, dem_path, heads_path, out):
    gt = gdal.Open(dem_path).GetGeoTransform()
    dx = gt[1]
    r = np.load(os.path.join(rasters, 'rasters.npz'))
    z, a_d8 = r['filled'].astype(float), r['a_d8']
    nr, nc = z.shape
    trunk = a_d8 >= hp.A_STOP
    field = np.loadtxt(heads_path, delimiter=',', skiprows=1)
    fj = ((field[:, 0] - gt[0]) / dx).astype(int)
    fi_ = ((gt[3] - field[:, 1]) / dx).astype(int)
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    gy, gx = np.gradient(z, dx)
    shade = (gx - gy) / np.sqrt(2 * (1 + gx**2 + gy**2))
    extent = (gt[0], gt[0] + nc * dx, gt[3] - nr * dx, gt[3])
    fig, ax = plt.subplots(figsize=(15, 19))
    ax.imshow(shade, cmap='gray', extent=extent, vmin=-0.75, vmax=0.75)
    xs = gt[0] + (np.arange(nc) + 0.5) * dx
    ys = gt[3] - (np.arange(nr) + 0.5) * dx
    print('Columns: smoothing [m]; concave share of the DEM; valley-domain share; '
          'concave patches; share of concave ground in the valley domain; field heads '
          'inside the valley domain (of %d); distance from the field heads to its edge '
          '[m]: 25th percentile, median, 75th (inside or outside alike).' % len(field))
    for s in SIGMAS:
        zs = ndimage.gaussian_filter(z, s / dx)
        g0, g1 = np.gradient(zs, dx)
        lap = np.gradient(g0, dx, axis=0) + np.gradient(g1, dx, axis=1)
        concave = lap > 0
        lab, n = ndimage.label(concave, structure=np.ones((3, 3)))
        keep = np.unique(lab[trunk & concave])
        domain = np.isin(lab, keep[keep > 0])
        edge = np.where(domain, ndimage.distance_transform_edt(domain),
                        ndimage.distance_transform_edt(~domain)) * dx
        inside = domain[fi_, fj]
        print('  %4g | %.3f | %.3f | %6d | %.3f | %2d | %5.1f %5.1f %5.1f'
              % ((s, concave.mean(), domain.mean(), n, domain.sum() / concave.sum(),
                  inside.sum()) + tuple(np.percentile(edge[fi_, fj], [25, 50, 75]))))
        ax.contour(xs, ys, domain.astype(float), levels=[0.5], colors=COLORS[s],
                   linewidths=0.9)
        ax.plot([], [], color=COLORS[s], lw=1.5,
                label='Edge of the valley domain, smoothing %g m' % s)
    ax.scatter(field[:, 0], field[:, 1], s=75, marker='o', c='#2a78d6', zorder=5,
               edgecolors='white', linewidths=0.9,
               label='Field-mapped channel heads (Clubb et al., 2014)')
    ax.set_xlim(field[:, 0].min() - PAD, field[:, 0].max() + PAD)
    ax.set_ylim(field[:, 1].min() - PAD, field[:, 1].max() + PAD)
    ax.set_aspect('equal')
    ax.ticklabel_format(style='plain', useOffset=False)
    ax.set_xlabel('Easting [m], UTM zone 17N')
    ax.set_ylabel('Northing [m]')
    ax.set_title('Mid Bailey Run: the convexity = 0 line around concave ground connected '
                 'to the trunk streams', loc='left')
    ax.legend(loc='upper right', framealpha=0.95, fontsize=10)
    fig.tight_layout()
    fig.savefig(out, dpi=100)


if __name__ == '__main__':
    print(__doc__)
    main(*sys.argv[1:5])
