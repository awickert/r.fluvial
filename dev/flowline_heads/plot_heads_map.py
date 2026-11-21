"""Field-mapped channel heads, DrEICH heads, and the best-fitting GeoNet heads
on one shaded relief.

Inputs (none is written to):
  DEM      the 1 m bare-earth GeoTIFF the other scripts here use.
  HEADS    easting,northing of the field heads (Clubb et al., 2014).
  GEONET   heads_detail.csv of one GeoNet run made without its component cut;
           heads in skeleton components smaller than CUT cells, and heads
           with NaN geodesic distance, are left out (as geonet_optimize.py
           does). Which run and cut are the best fit is that script's output.
  CUT      the component cut [cells].

The DrEICH heads are computed here: rivernetworkx.dreich.extract_channel_heads
on DEM at its defaults, which are the parameters of Clubb et al. (2014)
(threshold 100 cells, m/n 0.525, A_0 1000 m^2, 10 connecting nodes, minimum
segment length 10, curvature window radius 7 m, tangential curvature threshold
0.1 per m). They are this repository's port of her method on this DEM, not
the heads she published.

Each set is scored against the field heads as geonet_optimize.py scores
(one-to-one matching inside the field survey), and the scores are printed.

    python3 dev/flowline_heads/plot_heads_map.py DEM HEADS GEONET CUT OUT.png
"""
import csv
import os
import sys

import numpy as np
from osgeo import gdal

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
import geonet_optimize as go  # noqa: E402
from rivernetworkx import dreich  # noqa: E402

gdal.UseExceptions()
PAD = 120.0     # m of map shown around the field heads


def main(dem_path, heads_path, geonet_path, cut, out):
    cut = float(cut)
    d = gdal.Open(dem_path)
    gt = d.GetGeoTransform()
    dem = d.GetRasterBand(1).ReadAsArray().astype('f4')
    dx = gt[1]
    nr, nc = dem.shape
    field = np.loadtxt(heads_path, delimiter=',', skiprows=1)
    with open(geonet_path) as f:
        rows = [r for r in csv.DictReader(f)
                if r['geodesic_nan'].strip().lower() not in ('1', 'true')
                and float(r['component_size']) >= cut]
    geonet = np.array([(float(r['easting']), float(r['northing'])) for r in rows])
    heads = dreich.extract_channel_heads(dem, cellsize=dx)
    dr = np.array([(gt[0] + (c + 0.5) * dx, gt[3] - (r + 0.5) * dx) for r, c in heads])
    np.savetxt(os.path.splitext(out)[0] + '_dreich_heads.csv', dr, delimiter=',',
               fmt='%.1f', header='easting,northing', comments='')
    print('field heads: %d. Columns: set; heads on the DEM; in the field survey (hull '
          '+ %g m); then for r = %s m: matched, precision, recall, F1.'
          % (len(field), go.BUFFER, ', '.join('%g' % r for r in go.RADII)))
    for name, g in (('DrEICH (this repository\'s port, defaults)', dr),
                    ('GeoNet %s, cut %g' % (os.path.basename(os.path.dirname(geonet_path)),
                                            cut), geonet)):
        s = go.score(g, field)
        print('  %-48s %5d %5d | ' % (name, len(g), s[0]) + ' | '.join(
            '%3d %.2f %.2f %.2f' % tuple(s[1 + 4 * q:5 + 4 * q]) for q in range(len(go.RADII))))

    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    gy, gx = np.gradient(dem.astype(float), dx)
    shade = (gx - gy) / np.sqrt(2 * (1 + gx**2 + gy**2))      # lit from the northwest
    extent = (gt[0], gt[0] + nc * dx, gt[3] - nr * dx, gt[3])
    fig, ax = plt.subplots(figsize=(15, 19))
    ax.imshow(shade, cmap='gray', extent=extent, vmin=-0.75, vmax=0.75)
    ring = dict(edgecolors='white', linewidths=0.9)
    ax.scatter(dr[:, 0], dr[:, 1], s=42, marker='^', c='#eb6834', zorder=3, **ring,
               label='DrEICH heads (this repository\'s port of Clubb et al., 2014, '
                     'at their parameters): %d on the DEM' % len(dr))
    ax.scatter(geonet[:, 0], geonet[:, 1], s=40, marker='s', c='#1baf7a', zorder=4, **ring,
               label='GeoNet heads, best fit to the field heads: %d on the DEM'
                     % len(geonet))
    ax.scatter(field[:, 0], field[:, 1], s=75, marker='o', c='#2a78d6', zorder=5, **ring,
               label='Field-mapped channel heads (Clubb et al., 2014): %d' % len(field))
    ax.set_xlim(field[:, 0].min() - PAD, field[:, 0].max() + PAD)
    ax.set_ylim(field[:, 1].min() - PAD, field[:, 1].max() + PAD)
    ax.set_aspect('equal')
    ax.ticklabel_format(style='plain', useOffset=False)
    ax.set_xlabel('Easting [m], UTM zone 17N')
    ax.set_ylabel('Northing [m]')
    ax.set_title('Mid Bailey Run, Ohio: channel heads on the 1 m lidar shaded relief',
                 loc='left')
    ax.legend(loc='upper right', framealpha=0.95, fontsize=10)
    fig.tight_layout()
    fig.savefig(out, dpi=100)


if __name__ == '__main__':
    print(__doc__)
    main(*sys.argv[1:6])
