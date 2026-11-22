"""Do lines of true steepest descent say where flow becomes a line?

D8 routing sends all of a cell's water to one neighbor, so its drainage area
makes a "channel" of every flow path whether or not the ground gathers the
flow. Lines of steepest descent on the DEM's own triangles
(rivernetworkx.contoured) do not: on a plane they run side by side, and they
join only where the surface turns them into one another. This script traces a
line from every SEED_SPACING-th cell center and counts, at each cell, the lines
that pass through it (a line is counted once at the cell center nearest each
of its points). It writes, as rasters on the DEM's grid (.npy, row 0 north):

  a_line   count * (SEED_SPACING * cell)^2 [m^2]: the area whose lines pass
           through the cell.
  a_len    [m^2] (length of line inside the cell) * (SEED_SPACING * cell)^2
           / cell. A cell crossed at an angle t from the grid axis catches
           lines over a width cos t + sin t - STEP sin t cos t cells, so
           a_line / cell is too large by that factor as a specific catchment
           area (dev/synthetic_landlab/a_line_width_test.py); length of line
           per cell area is lines per unit width whatever the direction, so
           a_len / cell is the specific catchment area without that bias.
           Each point of a line carries half the steps on either side of it.
  a_lost   [m^2] the same for lines that STALLED upstream: each stalled
           line's last cell, carried down the D8 path from there. A line that
           stalls (nearly all on pit-filled ground) is missing from a_line
           everywhere below, so a_line is a lower bound and a_line + a_lost
           an upper one, were every stalled line to have gone the way D8 goes.
  a_d8     [m^2] the D8 drainage area.
  filled   [m] the pit-filled surface, which D8 routes over and the lines
           descend (a contoured.RasterSurface with a node at each cell center).

head_profiles.py reads these along the flow paths through field-mapped heads.

Input: DEM, a bare-earth GeoTIFF in meters without holes; not written to.
Pits are filled with rivernetworkx.dreich.fill (min_slope 1e-4).

Choices, none of them a result (constants below): SEED_SPACING; STEP; A_STOP
(lines end on the D8 paths of at least this drainage area, where a_line is
set to a_d8 less a_lost; it has to lie well below the heads of interest).

    python3 dev/flowline_heads/flowline_convergence.py DEM OUTDIR
"""
import os
import sys
import time

import numpy as np
from osgeo import gdal

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
import rivernetworkx as rnx  # noqa: E402
from rivernetworkx import contoured as cg  # noqa: E402
from rivernetworkx import dreich  # noqa: E402

gdal.UseExceptions()
SEED_SPACING = 2      # cells between seeds, each way
STEP = 0.5            # of a cell: the lines' step
A_STOP = 5e4          # m^2: lines end on D8 paths of at least this area
BATCH = 20000         # lines traced at a time (memory only)


def network_records(fi, channel, x, y):
    """The D8 paths through the cells of ``channel`` as build_graph records,
    cut at their heads and confluences (as dev/contoured_trout.py does)."""
    N, recv = fi['N'], fi['recv']
    node = np.arange(N)
    flows = channel & (recv != node) & channel[recv]
    donors = np.bincount(recv[flows], minlength=N)
    start = channel & (donors != 1)
    records = []
    for first in np.flatnonzero(start).tolist():
        path = [first]
        while True:
            r = int(recv[path[-1]])
            if r == path[-1] or not channel[r]:
                tostream = 0
                break
            path.append(r)
            if start[r]:
                tostream = r + 1
                break
        if len(path) > 1:
            records.append({'cat': first + 1, 'tostream': tostream,
                            'x': x[path], 'y': y[path]})
    return records


def main(dem_path, outdir):
    t0 = time.perf_counter()
    d = gdal.Open(dem_path)
    gt = d.GetGeoTransform()
    band = d.GetRasterBand(1)
    dem = band.ReadAsArray().astype(float)
    nodata = band.GetNoDataValue()
    dx = gt[1]
    nr, nc = dem.shape
    bad = ~np.isfinite(dem) | (dem == nodata if nodata is not None else False)
    print('DEM %s: %d x %d cells of %g m; no-data cells %d; elevation %.1f to %.1f m'
          % (dem_path, nr, nc, dx, bad.sum(), dem[~bad].min(), dem[~bad].max()))
    assert not bad.any(), 'this script wants a DEM clip without holes'
    from scipy.ndimage import gaussian_filter
    print('roughness (standard deviation of z minus z smoothed with a 2 m Gaussian): '
          '%.3f m' % np.std(dem - gaussian_filter(dem, 2.0 / dx)))
    xc = gt[0] + (np.arange(nc) + 0.5) * dx
    yc = gt[3] - (np.arange(nr) + 0.5) * dx
    filled = dreich.fill(dem.astype('f4'), cellsize=dx).astype(float)
    print('filled: %d cells raised, by a median of %.3f m and at most %.2f m'
          % ((filled > dem).sum(), np.median((filled - dem)[filled > dem]),
             (filled - dem).max()))
    fi = dreich.build_flowinfo(filled.astype('f4'), cellsize=dx)
    dreich.contributing_area(fi)
    dreich.build_svector(fi)
    dreich.distance_from_outlet(fi)
    N, row_of, col_of = fi['N'], fi['row_of'], fi['col_of']
    assert N == nr * nc
    area = fi['ncontrib'] * dx * dx
    x, y = xc[col_of], yc[row_of]

    # ---- the lines, counted cell by cell
    channel = area >= A_STOP
    net = cg.NetworkIndex(rnx.build_graph(network_records(fi, channel, x, y)))
    surface = cg.RasterSurface(filled[::-1], x0=xc[0], y0=yc[-1], dx=dx)
    si, sj = np.meshgrid(np.arange(SEED_SPACING // 2, nr, SEED_SPACING),
                         np.arange(SEED_SPACING // 2, nc, SEED_SPACING), indexing='ij')
    si, sj = si.ravel(), sj.ravel()
    seeds = ~channel[fi['NodeIndex'][si, sj]]
    si, sj = si[seeds], sj[seeds]
    count = np.zeros(nr * nc, dtype=np.int64)
    inside = np.zeros(nr * nc)
    lost = np.zeros(nr * nc, dtype=np.int64)
    ended = {s: 0 for s in (cg.ARRIVED, cg.STALLED, cg.LEFT, cg.UNFINISHED)}
    length = []
    print('stop network: D8 cells of A_D8 >= %g m^2: %d' % (A_STOP, channel.sum()))
    print('seeds: %d (every %d cells each way, off the stop network); step %g m'
          % (si.size, SEED_SPACING, STEP * dx), flush=True)
    t1 = time.perf_counter()
    for b in range(0, si.size, BATCH):
        lines = cg.trace(surface, net, xc[sj[b:b + BATCH]], yc[si[b:b + BATCH]],
                         step=STEP * dx, reach=0.5 * dx)
        for line in lines:
            ended[line.status] += 1
            length.append(line.s[-1])
            jj = np.clip(np.rint((line.x - xc[0]) / dx).astype(int), 0, nc - 1)
            ii = np.clip(np.rint((yc[0] - line.y) / dx).astype(int), 0, nr - 1)
            count[np.unique(ii * nc + jj)] += 1
            ds = np.diff(line.s)
            inside += np.bincount(ii * nc + jj, 0.5 * (np.r_[0.0, ds] + np.r_[ds, 0.0]),
                                  minlength=nr * nc)
            if line.status in (cg.STALLED, cg.UNFINISHED):
                lost[ii[-1] * nc + jj[-1]] += 1
        if (b // BATCH) % 10 == 0:
            print('   %d of %d lines, %.0f s' % (min(b + BATCH, si.size), si.size,
                                                 time.perf_counter() - t1), flush=True)
    length = np.array(length)
    print('lines: ' + ', '.join('%s %d' % kv for kv in ended.items()))
    print('their lengths [m]: 10th percentile %.0f, median %.0f, 90th %.0f, max %.0f'
          % (tuple(np.percentile(length, [10, 50, 90])) + (length.max(),)))
    # Stalled (and unfinished) lines, carried down the D8 paths below where
    # they stopped; the cell they stopped on is in a_line already.
    recv = fi['recv']
    flat_of = row_of * nc + col_of
    lost_n = lost[flat_of]
    below = np.zeros(N, dtype=np.int64)
    for k in np.flatnonzero(lost_n).tolist():
        c = lost_n[k]
        while recv[k] != k:
            k = int(recv[k])
            below[k] += c
    cell = (SEED_SPACING * dx) ** 2
    a_lost = np.zeros((nr, nc))
    a_lost[row_of, col_of] = below * cell
    a_d8 = np.zeros((nr, nc))
    a_d8[row_of, col_of] = area
    a_line = (count * cell).reshape(nr, nc)
    stop = np.zeros((nr, nc), dtype=bool)
    stop[row_of, col_of] = channel
    a_line[stop] = (a_d8 - a_lost)[stop]
    a_len = (inside * cell / dx).reshape(nr, nc)
    a_len[stop] = a_line[stop]
    for name, arr in (('a_line', a_line), ('a_len', a_len), ('a_lost', a_lost), ('a_d8', a_d8),
                      ('filled', filled)):
        np.save(os.path.join(outdir, name + '.npy'), arr.astype('f4'))
    off = ~stop
    print('off the stop network, sum of a_line / sum of a_d8: %.3f; with a_lost: %.3f'
          % (a_line[off].sum() / a_d8[off].sum(),
             (a_line + a_lost)[off].sum() / a_d8[off].sum()))
    print('off the stop network, sum of a_len / sum of a_d8: %.3f'
          % (a_len[off].sum() / a_d8[off].sum()))
    print('time: %.0f s' % (time.perf_counter() - t0))


if __name__ == '__main__':
    os.makedirs(sys.argv[2], exist_ok=True)
    print(__doc__)
    main(*sys.argv[1:3])
