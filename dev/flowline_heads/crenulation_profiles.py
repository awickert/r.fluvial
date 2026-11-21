"""Contour crenulation as an angle, along the flow paths through field heads.

A crenulation is a contour bending upslope into a valley. Lines of steepest
descent cross contours at right angles, so the angle through which a contour
turns between two of its points is the angle between the descent directions
at those points: a crenulation IS a convergence of flow lines, and its
measure is a dimensionless angle. This script computes, for every cell,

    turn(L) = the angle [degrees] between the directions of steepest descent
              at the two points a distance L either way ALONG THE CONTOUR
              through the cell; positive where they converge (a valley),
              negative where they diverge (a nose)

for each L in LENGTHS, and tabulates it along the D8 flow path through each
field head against distance from the head, with the same quantity at cells
of the same D8 area drawn at random. 0 is a straight contour; 180 is two
slopes facing each other. The classical crenulation criterion of a V with an
interior angle under 53 degrees (Oguchi, 1997, as cited in
dev/divide_heads/literature/CRENULATION_AND_DD_REVIEWS.md; not read by me) is
a turn of more than 127 degrees.

L is a length and so a scale. What is looked for is not one L but how turn
depends on L: across a notch the turn is there at the smallest L; across a
smooth hollow of radius r it grows as L / r.

Inputs (none is written to):
  RASTERS  the directory with rasters.npz from flowline_convergence.py; only
           `filled`, the pit-filled DEM, is used. Its gradient is by centered
           differences, unsmoothed.
  DEM      the GeoTIFF it came from (georeference only).
  HEADS    easting,northing of the field heads, one header line.

How the contour is followed: from the cell center, STEP at a time
perpendicular to the local gradient (bilinear in the unit descent vector),
with one Newton step back to the starting elevation after each. Field heads
are put on their paths, and comparison cells drawn, as head_profiles.py does
(SNAP_DIST, N_DRAW, AREA_TOL, EDGE, A_STOP are its; the first of its two
SNAP_DISTS is used).

Choices: LENGTHS, STEP, HALF and BIN (the table), and those inherited above.

    python3 dev/flowline_heads/crenulation_profiles.py RASTERS DEM HEADS
"""
import os
import sys

import numpy as np
from osgeo import gdal
from scipy.ndimage import map_coordinates
from scipy.spatial import cKDTree

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
import head_profiles as hp  # noqa: E402
from rivernetworkx import dreich  # noqa: E402

gdal.UseExceptions()
LENGTHS = (2.0, 5.0, 10.0, 20.0)     # m, either way along the contour
STEP = 1.0                           # m
V_TURN = 127.0                       # degrees: the classical 53-degree V


def turn_rasters(z, dx):
    """{L: turn(L) in degrees} on the grid of z (row, col index space)."""
    gr, gc = np.gradient(z, dx)                   # d/drow, d/dcol (per m)
    g = np.hypot(gr, gc)
    g[g == 0] = np.nan
    dr, dc = -gr / g, -gc / g                     # unit descent
    dr0, dc0 = np.nan_to_num(dr), np.nan_to_num(dc)
    rows, cols = np.indices(z.shape).astype(float)

    def at(arr, r, c):
        return map_coordinates(arr, [r, c], order=1, mode='nearest')

    out, ends = {}, {}
    for side in (+1, -1):
        r, c = rows.copy(), cols.copy()
        for k in range(1, int(round(max(LENGTHS) / STEP)) + 1):
            ur, uc = at(dr0, r, c), at(dc0, r, c)
            n = np.hypot(ur, uc)
            n[n == 0] = 1.0
            # along the contour: the descent direction turned a quarter turn
            r = r + side * (uc / n) * STEP / dx
            c = c - side * (ur / n) * STEP / dx
            # back onto the starting elevation
            dz = at(z, r, c) - z
            pr, pc = at(gr, r, c), at(gc, r, c)
            p2 = pr**2 + pc**2
            p2[p2 == 0] = np.inf
            r = np.clip(r - dz * pr / p2 / dx, 0, z.shape[0] - 1)
            c = np.clip(c - dz * pc / p2 / dx, 0, z.shape[1] - 1)
            if any(abs(k * STEP - L) < 1e-9 for L in LENGTHS):
                ur, uc = at(dr0, r, c), at(dc0, r, c)
                n = np.hypot(ur, uc)
                n[n == 0] = 1.0
                ends[(side, k * STEP)] = (r.copy(), c.copy(), ur / n, uc / n)
    for L in LENGTHS:
        ra, ca, ura, uca = ends[(+1, L)]
        rb, cb, urb, ucb = ends[(-1, L)]
        ang = np.degrees(np.arccos(np.clip(ura * urb + uca * ucb, -1, 1)))
        nr, nc = ra - rb, ca - cb
        conv = (urb - ura) * nr + (ucb - uca) * nc     # > 0: they converge
        out[L] = np.where(conv >= 0, ang, -ang)
    return out


def main(rasters, dem_path, heads_path):
    gt = gdal.Open(dem_path).GetGeoTransform()
    dx = gt[1]
    filled = np.load(os.path.join(rasters, 'rasters.npz'))['filled']
    nr, nc = filled.shape
    turn = turn_rasters(filled.astype(float), dx)
    fi = dreich.build_flowinfo(filled, cellsize=dx)
    dreich.contributing_area(fi)
    dreich.distance_from_outlet(fi)
    row_of, col_of, fd = fi['row_of'], fi['col_of'], fi['fd']
    area = fi['ncontrib'] * dx * dx
    x = gt[0] + (col_of + 0.5) * dx
    y = gt[3] - (row_of + 0.5) * dx
    a_stop = int(hp.A_STOP / dx**2)
    tn = {L: turn[L][row_of, col_of] for L in LENGTHS}
    print('over all cells, turn(L) [degrees]: ' + '; '.join(
        'L = %g m: median %.1f, 90th percentile %.1f, 99th %.1f, fraction over %g: %.4f'
        % ((L,) + tuple(np.nanpercentile(tn[L], [50, 90, 99])) + (V_TURN, np.mean(tn[L] > V_TURN)))
        for L in LENGTHS))
    field = np.loadtxt(heads_path, delimiter=',', skiprows=1)
    tree = cKDTree(np.column_stack((x, y)))
    snap = hp.SNAP_DISTS[0]
    heads = []
    for fx, fy in field:
        near = np.array(tree.query_ball_point((fx, fy), snap))
        path, _ = hp.main_stem(fi, near[np.argmax(area[near])], a_stop)
        heads.append(path[np.argmin(np.hypot(x[path] - fx, y[path] - fy))])
    heads = np.array(heads)
    rng = np.random.default_rng(0)
    ok = ((x > gt[0] + hp.EDGE) & (x < gt[0] + nc * dx - hp.EDGE)
          & (y < gt[3] - hp.EDGE) & (y > gt[3] - nr * dx + hp.EDGE))
    order = np.argsort(area)
    pick = []
    for a in area[heads]:
        i0, i1 = np.searchsorted(area[order], [a / hp.AREA_TOL, a * hp.AREA_TOL])
        cand = order[i0:i1]
        pick.extend(rng.choice(cand[ok[cand]], hp.N_DRAW).tolist())

    def table(nodes, name):
        s_all, t_all, a_all = [], {L: [] for L in LENGTHS}, []
        for h in np.asarray(nodes).tolist():
            path, k0 = hp.main_stem(fi, h, a_stop)
            s_all.append(fd[path[k0]] - fd[path])
            a_all.append(area[path])
            for L in LENGTHS:
                t_all[L].append(tn[L][path])
        s, a = np.concatenate(s_all), np.concatenate(a_all)
        t = {L: np.concatenate(t_all[L]) for L in LENGTHS}
        print('\n%s: %d paths (heads put on their paths within %g m). Distance along '
              'the path from the head, negative above. Columns: distance bin [m]; '
              'cells; median A_D8 [m^2]; then for L = %s m: median turn(L) [degrees] '
              'and, in parentheses, the fraction of cells with turn(L) > %g.'
              % (name, len(nodes), snap, ', '.join('%g' % L for L in LENGTHS), V_TURN))
        for b0 in np.arange(-hp.HALF, hp.HALF, hp.BIN):
            m = (s >= b0) & (s < b0 + hp.BIN)
            if m.any():
                print('  %5.0f to %5.0f | %6d | %8.0f | ' % (b0, b0 + hp.BIN, m.sum(),
                                                            np.median(a[m]))
                      + ' | '.join('%6.1f (%.2f)' % (np.nanmedian(t[L][m]),
                                                     np.mean(t[L][m] > V_TURN))
                                   for L in LENGTHS))

    table(heads, 'Field heads')
    table(pick, 'Same-area cells')


if __name__ == '__main__':
    print(__doc__)
    main(*sys.argv[1:4])
