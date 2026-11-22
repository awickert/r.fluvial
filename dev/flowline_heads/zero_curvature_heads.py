"""Valley heads on a real DEM as the turnarounds of the zero-curvature line.
(Andy, 22 November 2026; the method of dev/synthetic_landlab/zero_curvature_tips.py.)

Inputs (none is written to): DEM, a bare-earth GeoTIFF in meters (used as it
is: NOT pit-filled, since filling makes flats); HEADS, easting,northing of
field heads, one header line; RASTERS, the directory of rasters.npz
(flowline_convergence.py; only `a_d8`, for the comparison cells).

For each SIGMA in SIGMAS:
  the DEM after a Gaussian of standard deviation SIGMA [m] (edges: nearest
  value; SIGMA 0 is the DEM itself) is WRITTEN to OUT/dem_sigma<SIGMA>m.tif
  (float32, the DEM's georeference), for other tests on the same surfaces;
  its five-point Laplacian, (sum of the four edge neighbors - 4 z) / dx^2;
  the Laplacian's 0 contour, traced with matplotlib's contouring and
  resampled every DS along its length (pieces of fewer than 2 W / DS + 1
  points cannot hold a chord and are counted but give no turnaround);
  the turn [degrees] at each point between chords W = max(W_OVER_SIGMA *
  SIGMA, W_MIN) long, positive TOWARDS the concave side (read EPS to the
  line's left); TURNAROUNDS are its local maxima within W either way of at
  least TURN_MIN. They are written to OUT/turnarounds_sigma<SIGMA>m.csv
  (easting, northing, turn).

Scoring, as geonet_compare.py: turnarounds inside the field survey (the
convex hull of the field heads grown by BUFFER); recall at r (field heads
with a turnaround within r) and precision at r (in-survey turnarounds with
a field head within r), r in RADII. Beside the recall, the same for
COMPARISON CELLS: N_DRAW per head, drawn at random (seed 0) from cells whose
a_d8 is within AREA_TOL of the cell at the head and at least EDGE from the
DEM's edge (head_profiles' rule). Also the elevation of the nearest
turnaround minus the field head's, on the DEM itself.

Figure OUT/map.png: for each SIGMA in FIG_SIGMAS, the hillshade of the DEM
around the field heads (PAD beyond them), the zero-curvature line, the
turnarounds and the field heads.

Choices (Claude's, none fitted): FIG_SIGMAS, PAD, SIGMAS (Andy's 1 to 128 m, and 0), DS,
W_OVER_SIGMA (from the synthetic sweep, where turnarounds first appeared at
chords of about 4 SIGMA), W_MIN, TURN_MIN, EPS; BUFFER and RADII are
geonet_compare's.

    python3 dev/flowline_heads/zero_curvature_heads.py DEM HEADS RASTERS OUT
"""
import os
import sys

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib.colors import LightSource  # noqa: E402
from matplotlib.path import Path  # noqa: E402
from osgeo import gdal  # noqa: E402
from scipy.ndimage import gaussian_filter, map_coordinates, maximum_filter1d  # noqa: E402
from scipy.spatial import ConvexHull, cKDTree  # noqa: E402

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import head_profiles as hp  # noqa: E402
from geonet_compare import BUFFER, RADII, _dist_to_polygon  # noqa: E402

gdal.UseExceptions()
SIGMAS = (0.0, 1.0, 2.0, 4.0, 8.0, 16.0, 32.0, 48.0, 64.0, 96.0, 128.0)   # m
DS = 0.5              # m
W_OVER_SIGMA = 4.0
W_MIN = 4.0           # m
TURN_MIN = 90.0       # degrees
EPS = 0.5             # m
FIG_SIGMAS = (4.0, 8.0, 16.0, 32.0, 48.0, 64.0, 96.0, 128.0)
PAD = 120.0           # m


def turnarounds(lap, x, y, w):
    """Trace the 0 contour of lap (x, y the cell centers) and return its
    turnarounds (n, 2), every local maximum's turn, the number of pieces, the
    pieces long enough for a chord, and the line's length [m]."""
    nr, nc = lap.shape
    dx = x[1] - x[0]
    fig = plt.figure()
    segs = [s for s in plt.contour(x, y, lap, levels=[0.0]).allsegs[0] if len(s) > 2]
    plt.close(fig)
    lap0 = np.nan_to_num(lap)
    k = int(round(w / DS))
    pts, turns, length, used = [], [], 0.0, 0
    for s in segs:
        d = np.r_[0.0, np.cumsum(np.hypot(*np.diff(s, axis=0).T))]
        length += d[-1]
        si = np.arange(0.0, d[-1], DS)
        n = len(si)
        if n < 2 * k + 1:
            continue
        used += 1
        q = np.column_stack((np.interp(si, d, s[:, 0]), np.interp(si, d, s[:, 1])))
        closed = bool(np.allclose(s[0], s[-1]))
        i = np.arange(n)
        if closed:
            a, b = q[(i - k) % n], q[(i + k) % n]
        else:
            a, b = q[np.clip(i - k, 0, n - 1)], q[np.clip(i + k, 0, n - 1)]
        v1, v2 = q - a, b - q
        t = np.degrees(np.arctan2(v1[:, 0] * v2[:, 1] - v1[:, 1] * v2[:, 0],
                                  (v1 * v2).sum(axis=1)))
        tang = np.gradient(q, axis=0)
        tang /= np.maximum(np.hypot(tang[:, 0], tang[:, 1]), 1e-12)[:, None]
        lx, ly = q[:, 0] - EPS * tang[:, 1], q[:, 1] + EPS * tang[:, 0]
        left = np.sign(np.median(map_coordinates(
            lap0, [(y[0] - ly) / dx, (lx - x[0]) / dx], order=1)))
        t = t * left
        if not closed:
            t[:k] = -np.inf
            t[n - k:] = -np.inf
        peak = (t > 0) & (t >= maximum_filter1d(t, 2 * k + 1, mode='wrap' if closed
                                                else 'nearest'))
        pts.append(q[peak])
        turns.append(t[peak])
    pts = np.vstack(pts) if pts else np.zeros((0, 2))
    turns = np.concatenate(turns) if turns else np.zeros(0)
    return pts, turns, len(segs), used, length


def main(dem_path, heads_path, rasters, out):
    os.makedirs(out, exist_ok=True)
    ds = gdal.Open(dem_path)
    gt = ds.GetGeoTransform()
    dx = gt[1]
    z = ds.ReadAsArray().astype(float)
    nr, nc = z.shape
    x = gt[0] + (np.arange(nc) + 0.5) * dx
    y = gt[3] - (np.arange(nr) + 0.5) * dx
    field = np.loadtxt(heads_path, delimiter=',', skiprows=1)
    hull = Path(field[ConvexHull(field).vertices])
    ftree = cKDTree(field)

    def rc(px, py):
        return (((gt[3] - py) / dx).astype(int), ((px - gt[0]) / dx).astype(int))

    # comparison cells (head_profiles' rule, as mbr_geology.py)
    a_d8 = np.load(os.path.join(rasters, 'rasters.npz'))['a_d8'].astype(float)
    ii, jj = np.indices(z.shape)
    ok = ((jj * dx > hp.EDGE) & (jj * dx < nc * dx - hp.EDGE)
          & (ii * dx > hp.EDGE) & (ii * dx < nr * dx - hp.EDGE)).ravel()
    idx = np.flatnonzero(ok)
    af = a_d8.ravel()[idx]
    order = np.argsort(af)
    rng = np.random.default_rng(0)
    pick = []
    for a in a_d8[rc(field[:, 0], field[:, 1])]:
        i0, i1 = np.searchsorted(af[order], [a / hp.AREA_TOL, a * hp.AREA_TOL])
        pick.extend(rng.choice(idx[order[i0:i1]], hp.N_DRAW).tolist())
    pick = np.array(pick)
    comp = np.column_stack((gt[0] + (pick % nc + 0.5) * dx, gt[3] - (pick // nc + 0.5) * dx))
    print('DEM %s: %d x %d cells of %g m (not pit-filled). Field heads: %d. Comparison '
          'cells: %d (%d per head, a_d8 within a factor %g, >= %g m from the edge, seed 0).'
          % (os.path.basename(dem_path), nr, nc, dx, len(field), len(comp), hp.N_DRAW,
             hp.AREA_TOL, hp.EDGE))
    print('Chord W = max(%g SIGMA, %g m); turnaround: local maximum of the turn towards '
          'the concave side >= %g degrees.' % (W_OVER_SIGMA, W_MIN, TURN_MIN))

    shade = LightSource(315, 45).hillshade(z, vert_exag=2, dx=dx, dy=dx)
    fig, axs = plt.subplots(2, 4, figsize=(30, 17))
    panels = dict(zip(FIG_SIGMAS, axs.ravel()))
    for sigma in SIGMAS:
        zs = gaussian_filter(z, sigma / dx, mode='nearest') if sigma > 0 else z
        tif = os.path.join(out, 'dem_sigma%gm.tif' % sigma)
        if sigma > 0:
            o = gdal.GetDriverByName('GTiff').Create(tif, nc, nr, 1, gdal.GDT_Float32,
                                                     ['COMPRESS=DEFLATE', 'PREDICTOR=3'])
            o.SetGeoTransform(gt)
            o.SetProjection(ds.GetProjection())
            o.GetRasterBand(1).WriteArray(zs.astype('f4'))
            o = None
        lap = np.full((nr, nc), np.nan)
        lap[1:-1, 1:-1] = (zs[:-2, 1:-1] + zs[2:, 1:-1] + zs[1:-1, :-2] + zs[1:-1, 2:]
                           - 4 * zs[1:-1, 1:-1]) / dx**2
        w = max(W_OVER_SIGMA * sigma, W_MIN)
        pts, turns, pieces, used, length = turnarounds(lap, x, y, w)
        sel = turns >= TURN_MIN
        t = pts[sel]
        np.savetxt(os.path.join(out, 'turnarounds_sigma%gm.csv' % sigma),
                   np.column_stack((t, turns[sel])), delimiter=',',
                   header='easting,northing,turn_degrees', comments='', fmt='%.2f')
        print('\nSIGMA = %g m%s; W = %g m' % (sigma, '' if sigma == 0 else
                                               ' (smoothed DEM written to %s)' % tif, w))
        print('  concave cells (Laplacian >= 0): %.3f of the DEM. Zero-curvature line: %d '
              'pieces (%d long enough for a chord), %.0f km'
              % (np.nanmean(lap >= 0), pieces, used, length / 1000))
        print('  local maxima of the turn, by size [degrees]: ' + '; '.join(
            '%d-%d: %d' % (lo, lo + 15, ((turns >= lo) & (turns < lo + 15)).sum())
            for lo in range(0, 180, 15)))
        inside = hull.contains_points(t) | (np.array(
            [_dist_to_polygon(p, hull.vertices) for p in t]) <= BUFFER) if len(t) else \
            np.zeros(0, bool)
        print('  turnarounds: %d; inside the field survey (hull + %g m): %d'
              % (len(t), BUFFER, inside.sum()))
        if sigma in panels:
            ax = panels[sigma]
            ax.imshow(shade, cmap='gray', extent=(x[0] - dx / 2, x[-1] + dx / 2,
                                                  y[-1] - dx / 2, y[0] + dx / 2))
            ax.contour(x, y, lap, levels=[0.0], colors='#e6007e', linewidths=0.5)
            ax.scatter(field[:, 0], field[:, 1], s=60, facecolors='none', edgecolors='#1f6fd0',
                       linewidths=1.5, label='field head (%d)' % len(field))
            ax.scatter(t[:, 0], t[:, 1], s=16, c='#e8590c', linewidths=0,
                       label='turnaround (%d on the DEM)' % len(t))
            ax.set_xlim(field[:, 0].min() - PAD, field[:, 0].max() + PAD)
            ax.set_ylim(field[:, 1].min() - PAD, field[:, 1].max() + PAD)
            ax.set_title('smoothing %g m, chord %g m; magenta: zero curvature' % (sigma, w))
            ax.set_xlabel('easting [m]')
            ax.set_ylabel('northing [m]')
            ax.legend(loc='lower left', fontsize=9)
        if not len(t):
            continue
        tree = cKDTree(t)
        df, nearest = tree.query(field)
        dc = tree.query(comp)[0]
        dg = ftree.query(t[inside])[0] if inside.any() else np.zeros(0)
        print('  radius [m]:                       ' + ' '.join('%5g' % r for r in RADII))
        print('  recall (field heads):             ' + ' '.join(
            '%5.2f' % np.mean(df <= r) for r in RADII))
        print('  the same for comparison cells:    ' + ' '.join(
            '%5.2f' % np.mean(dc <= r) for r in RADII))
        print('  precision (in-survey turnarounds):' + ' '.join(
            ' %5.2f' % np.mean(dg <= r) if inside.any() else '   nan' for r in RADII))
        print('  distance from a field head to the nearest turnaround [m]: 25th %.1f, median '
              '%.1f, 75th %.1f; comparison cells: %.1f, %.1f, %.1f'
              % (tuple(np.percentile(df, [25, 50, 75])) + tuple(np.percentile(dc, [25, 50, 75]))))
        dz = z[rc(t[nearest, 0], t[nearest, 1])] - z[rc(field[:, 0], field[:, 1])]
        print('  elevation of that turnaround minus the field head\'s [m]: 25th %.1f, median '
              '%.1f, 75th %.1f; turnaround higher: %d of %d'
              % (tuple(np.percentile(dz, [25, 50, 75])) + ((dz > 0).sum(), len(dz))))
    fig.tight_layout()
    fig.savefig(os.path.join(out, 'map.png'), dpi=110)
    print('\nfigure: %s' % os.path.join(out, 'map.png'))


if __name__ == '__main__':
    print(__doc__)
    main(*sys.argv[1:5])
