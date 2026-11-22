"""Is there a different rock at the hillcrest and below at Mid Bailey Run?
(Andy, 22 November 2026.)

Inputs: RASTERS (rasters.npz of flowline_convergence.py; `filled` and `a_d8`
are used), DEM (georeference), HEADS (field heads, easting,northing),
AMES (GeoJSON, in the DEM's coordinate system, of the line unit "a - Ames
limestone" from the Ohio Division of Geological Survey's 1:24,000 bedrock
geology, layer "Units Line" of
gis.ohiodnr.gov/arcgis/rest/services/DGS_Services/Bedrock_Geology_24K_AGOL;
downloaded 22 November 2026 for the DEM's bounding box). The unit polygon
layer of the same service has one polygon over the whole DEM: Conemaugh Group
(Pennsylvanian; "Shale, siltstone, sandstone, mudstone, and lesser amounts of
limestone and coal"; "350 to 490 feet").

Elevation and gradient are of the pit-filled DEM after a Gaussian of SIGMA.
Printed:
 1. Per elevation band of BAND: hillslope cells (a_d8 < A_HILL); their median
    gradient; the share steeper than STEEP; their median Laplacian; and the
    number of field heads.
 2. Elevation along the mapped Ames limestone line, sampled every STEP, inside
    the DEM.
 3. For each field head: its elevation minus the elevation of the nearest
    sampled point of the Ames line (straight-line nearest, any distance), and
    the same for comparison cells: N_DRAW cells per head drawn at random
    (seed 0) from all cells whose a_d8 is within AREA_TOL (a factor) of the
    head's and at least EDGE from the DEM's edge (head_profiles' rule).

Choices (Claude's, none fitted): SIGMA 2 m, A_HILL 500 m^2, BAND 4 m,
STEEP 0.5, STEP 5 m. A 1:24,000 line is good to about 12 m on the ground
(US map accuracy standard, 1/50 inch), so where the ground slopes at 0.4 its
elevation is good to about 5 m.

    python3 dev/flowline_heads/mbr_geology.py RASTERS DEM HEADS AMES
"""
import json
import os
import sys

import numpy as np
from osgeo import gdal
from scipy import ndimage
from scipy.spatial import cKDTree

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import head_profiles as hp  # noqa: E402

gdal.UseExceptions()
SIGMA = 2.0      # m
A_HILL = 500.0   # m^2
BAND = 4.0       # m
STEEP = 0.5
STEP = 5.0       # m


def pcts(v):
    return '%.1f, %.1f, %.1f, %.1f, %.1f, %.1f, %.1f' % tuple(
        np.percentile(v, [0, 10, 25, 50, 75, 90, 100]))


def main(rasters, dem_path, heads_path, ames_path):
    gt = gdal.Open(dem_path).GetGeoTransform()
    dx = gt[1]
    d = np.load(os.path.join(rasters, 'rasters.npz'))
    a_d8 = d['a_d8'].astype(float)
    z = ndimage.gaussian_filter(d['filled'].astype(float), SIGMA / dx)
    nr, nc = z.shape
    gy, gx = np.gradient(z, dx)
    slope = np.hypot(gx, gy)
    lap = ndimage.laplace(z) / dx**2
    print('DEM %s: %d x %d cells of %g m; elevation %.1f to %.1f m'
          % (os.path.basename(dem_path), nr, nc, dx, z.min(), z.max()))

    def rc(x, y):
        return (((gt[3] - y) / dx).astype(int), ((x - gt[0]) / dx).astype(int))

    field = np.loadtxt(heads_path, delimiter=',', skiprows=1)
    zh = z[rc(field[:, 0], field[:, 1])]
    print('field heads: %d; elevation [m] min, 10th, 25th, median, 75th, 90th, max: %s'
          % (len(field), pcts(zh)))

    hill = a_d8 < A_HILL
    print('\n1. Elevation bands of %g m. Hillslope cells: a_d8 < %g m^2 (%d cells, '
          '%.2f of the DEM). Columns: band [m]; hillslope cells; median gradient; '
          'share steeper than %g; median Laplacian [1/m]; field heads.'
          % (BAND, A_HILL, hill.sum(), hill.mean(), STEEP))
    for b0 in np.arange(np.floor(z.min() / BAND) * BAND, z.max(), BAND):
        m = hill & (z >= b0) & (z < b0 + BAND)
        if m.sum() < 1000:
            continue
        print('%3.0f-%3.0f %8d %6.3f %6.3f %+8.4f %3d'
              % (b0, b0 + BAND, m.sum(), np.median(slope[m]), (slope[m] > STEEP).mean(),
                 np.median(lap[m]), ((zh >= b0) & (zh < b0 + BAND)).sum()))

    pts = []
    feats = json.load(open(ames_path))['features']
    for f in feats:
        g = f['geometry']
        parts = g['coordinates'] if g['type'] == 'MultiLineString' else [g['coordinates']]
        for p in parts:
            p = np.asarray(p, float)[:, :2]
            s = np.r_[0.0, np.cumsum(np.hypot(*np.diff(p, axis=0).T))]
            si = np.arange(0.0, s[-1], STEP)
            pts.append(np.column_stack((np.interp(si, s, p[:, 0]), np.interp(si, s, p[:, 1]))))
    pts = np.vstack(pts)
    ins = ((pts[:, 0] > gt[0]) & (pts[:, 0] < gt[0] + nc * dx)
           & (pts[:, 1] < gt[3]) & (pts[:, 1] > gt[3] - nr * dx))
    print('\n2. Ames limestone line: %d features, %d points every %g m, %d inside the '
          'DEM (%.0f m of line).' % (len(feats), len(pts), STEP, ins.sum(), ins.sum() * STEP))
    pts = pts[ins]
    za = z[rc(pts[:, 0], pts[:, 1])]
    print('   elevation along it [m] min, 10th, 25th, median, 75th, 90th, max: %s' % pcts(za))
    print('   gradient at its points, median: %.3f; share steeper than %g: %.3f'
          % (np.median(slope[rc(pts[:, 0], pts[:, 1])]), STEEP,
             (slope[rc(pts[:, 0], pts[:, 1])] > STEEP).mean()))
    for name, cut in (('northing', 1), ('easting', 0)):
        q = np.percentile(pts[:, cut], [0, 25, 50, 75, 100])
        print('   median elevation by %s quarter (low to high): %s' % (name, ', '.join(
            '%.1f' % np.median(za[(pts[:, cut] >= q[i]) & (pts[:, cut] <= q[i + 1])])
            for i in range(4))))

    tree = cKDTree(pts)

    def above(x, y):
        dist, i = tree.query(np.column_stack((x, y)))
        return z[rc(x, y)] - za[i], dist

    dh, dist = above(field[:, 0], field[:, 1])
    ii, jj = np.indices(z.shape)
    ok = ((jj * dx > hp.EDGE) & (jj * dx < nc * dx - hp.EDGE)
          & (ii * dx > hp.EDGE) & (ii * dx < nr * dx - hp.EDGE)).ravel()
    idx = np.flatnonzero(ok)
    af = a_d8.ravel()[idx]
    order = np.argsort(af)
    rng = np.random.default_rng(0)
    pick = []
    ah = a_d8[rc(field[:, 0], field[:, 1])]
    for a in ah:
        i0, i1 = np.searchsorted(af[order], [a / hp.AREA_TOL, a * hp.AREA_TOL])
        pick.extend(rng.choice(idx[order[i0:i1]], hp.N_DRAW).tolist())
    pick = np.array(pick)
    cx = gt[0] + (pick % nc + 0.5) * dx
    cy = gt[3] - (pick // nc + 0.5) * dx
    dc, distc = above(cx, cy)
    print('\n3. Elevation minus that of the nearest point of the Ames line [m]: '
          'min, 10th, 25th, median, 75th, 90th, max; interquartile range; share '
          'within 0 to +20 m; median distance to that point [m]. Comparison cells: '
          '%d per head, a_d8 within a factor %g of the cell at the head coordinate, '
          '>= %g m from the edge, seed 0.' % (hp.N_DRAW, hp.AREA_TOL, hp.EDGE))
    for name, v, dd in (('field heads (%d)' % len(dh), dh, dist),
                        ('comparison cells (%d)' % len(dc), dc, distc)):
        q = np.percentile(v, [25, 75])
        print('   %-24s %s; IQR %.1f; %.2f; %.0f'
              % (name, pcts(v), q[1] - q[0], ((v >= 0) & (v <= 20)).mean(), np.median(dd)))
    print('   field heads above the line: %d of %d; comparison cells: %.2f'
          % ((dh > 0).sum(), len(dh), (dc > 0).mean()))
    print('   standard deviation of head elevation: %.1f m; of head elevation minus '
          'Ames elevation: %.1f m' % (zh.std(), dh.std()))


if __name__ == '__main__':
    main(*sys.argv[1:5])
