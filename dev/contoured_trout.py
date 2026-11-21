"""Build the landscape-contoured grid (rivernetworkx.contoured) on the Trout Creek
catchment, southeastern Minnesota, from its lidar-derived 5 m DEM.

Inputs, and what each is for (all under TROUT; none is written to):
  LongProfiles_5m/TroutCreek_DEM_5m.tif   the surface. 5 m, UTM 15N; band name
      SE_UMVDEM5m. Pits are filled with rivernetworkx.dreich.fill (min_slope
      1e-4, as in the LSDTopoTools run beside it), and the FILLED surface is
      what the lines descend, held as a contoured.RasterSurface.
  LongProfiles_5m/chi/TroutCreek_5m_AllBasins.bil   the catchment: its cells
      of basin 38. Everything is cut to that basin's bounding box plus MARGIN.
  LongProfiles_5m/trout5m_channel_extraction_Dsources.csv   the channel heads:
      the 311 DrEICH (chi-z) heads LSDTopoTools found on this DEM, x and y.
      The network is every D8 flow path (dreich.build_flowinfo) from a head
      in the basin down to where it leaves the basin, cut into segments at
      the heads and confluences. Grid 1.
Seeds: for every pair of basin cells side by side in a row or a column that
first drain to different segments, neither segment below the other on one
flow path (the 'ridgelines' of the landscape demo), one seed a quarter of a
cell either side of their shared edge. Mates.
Lines: contoured.trace with STEP and REACH. Grid 2.

Nothing is filtered: every seed gives a line and the summary counts how each
ended. Parameters (the constants below) are choices, not results.

    python3 dev/contoured_trout.py [outdir [heads.csv label]]

With a second argument, the network starts at the heads in that file instead
(id,x,y with one header line, as the DrEICH sources file is laid out), and
`label` names them in the figures; everything else is the same.
"""
import os
import sys
import time

import numpy as np
from osgeo import gdal

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import rivernetworkx as rnx  # noqa: E402
from rivernetworkx import contoured as cg  # noqa: E402
from rivernetworkx import dreich  # noqa: E402

gdal.UseExceptions()
TROUT = os.path.expanduser(
    '~/Dropbox/Papers/Completed/TroutCreek_Erosion_Shanti_AGeS2/LongProfiles_5m')
BASIN = 38
MARGIN = 20        # cells of DEM kept around the basin's bounding box
STEP = 2.0         # m, the lines' step
REACH = 2.5        # m, half a cell: a line that close to a channel has arrived
OFFSET = 0.25      # of a cell: how far either side of a divide the seeds sit


def read(path):
    d = gdal.Open(path)
    gt = d.GetGeoTransform()
    return d.GetRasterBand(1).ReadAsArray().astype(float), gt


def main(outdir, heads_csv=None, label='DrEICH'):
    heads_csv = heads_csv or TROUT + '/trout5m_channel_extraction_Dsources.csv'
    print('heads read from %s (%s)' % (heads_csv, label))
    t = [time.perf_counter()]
    dem, gt = read(TROUT + '/TroutCreek_DEM_5m.tif')
    basin, _ = read(TROUT + '/chi/TroutCreek_5m_AllBasins.bil')
    dx = gt[1]
    rows, cols = np.nonzero(basin == BASIN)
    r0, r1 = max(rows.min() - MARGIN, 0), min(rows.max() + MARGIN + 1, dem.shape[0])
    c0, c1 = max(cols.min() - MARGIN, 0), min(cols.max() + MARGIN + 1, dem.shape[1])
    dem, inb = dem[r0:r1, c0:c1], (basin[r0:r1, c0:c1] == BASIN)
    nr, nc = dem.shape
    # Cell centers; row 0 is the north.
    xc = gt[0] + (c0 + np.arange(nc) + 0.5) * dx
    yc = gt[3] - (r0 + np.arange(nr) + 0.5) * dx
    print('DEM cut to %d x %d cells of %g m; basin %d: %d cells, %.2f km^2'
          % (nr, nc, dx, BASIN, inb.sum(), inb.sum() * dx**2 / 1e6))

    filled = dreich.fill(dem.astype('f4'), cellsize=dx).astype(float)
    print('filled: %d cells raised, by a median of %.3f m and at most %.2f m'
          % ((filled > dem).sum(), np.median((filled - dem)[filled > dem]),
             (filled - dem).max()))
    fi = dreich.build_flowinfo(filled.astype('f4'), cellsize=dx)
    t.append(time.perf_counter())
    N, recv = fi['N'], fi['recv']
    row_of, col_of, index = fi['row_of'], fi['col_of'], fi['NodeIndex']
    x, y = xc[col_of], yc[row_of]
    inside = inb[row_of, col_of]
    node = np.arange(N)

    # ---- grid 1: the network, from the heads down
    src = np.loadtxt(heads_csv, delimiter=',', skiprows=1, usecols=(1, 2))
    hj = np.floor((src[:, 0] - gt[0]) / dx).astype(int) - c0
    hi = np.floor((gt[3] - src[:, 1]) / dx).astype(int) - r0
    ok = (hi >= 0) & (hi < nr) & (hj >= 0) & (hj < nc)
    heads = index[hi[ok], hj[ok]]
    heads = np.unique(heads[(heads >= 0) & inside[heads]])
    channel = np.zeros(N, dtype=bool)
    for h in heads.tolist():
        k = h
        while inside[k] and not channel[k]:
            channel[k] = True
            if recv[k] == k:
                break
            k = recv[k]
    flows = channel & (recv != node) & channel[recv]
    donors = np.bincount(recv[flows], minlength=N)
    start = channel & (donors != 1)
    seg_of = np.full(N, -1)
    records = []
    for first in np.flatnonzero(start).tolist():
        path = [first]
        seg_of[first] = first
        while True:
            r = int(recv[path[-1]])
            if r == path[-1] or not channel[r]:
                tostream = 0
                break
            path.append(r)
            if start[r]:
                tostream = r + 1
                break
            seg_of[r] = first
        if len(path) > 1:
            records.append({'cat': first + 1, 'tostream': tostream,
                            'x': x[path], 'y': y[path]})
        else:
            seg_of[first] = -1
    net = rnx.build_graph(records)
    print('heads in the basin: %d of %d; channel cells %d; segments %d'
          % (heads.size, len(src), channel.sum(), len(records)))

    # ---- seeds: either side of the divides between segments
    first = np.where(channel, node, recv)
    while True:
        nxt = np.where(channel[first], first, recv[first])
        if np.array_equal(nxt, first):
            break
        first = nxt
    label = np.where(channel[first] & inside, seg_of[first], -1)
    below = {}
    for rec in records:
        if rec['tostream']:
            below[rec['cat'] - 1] = seg_of[rec['tostream'] - 1] \
                if seg_of[rec['tostream'] - 1] >= 0 else rec['tostream'] - 1
    def path_down(s):
        out = {s}
        while s in below:
            s = below[s]
            out.add(s)
        return out
    down = {rec['cat'] - 1: path_down(rec['cat'] - 1) for rec in records}
    lab2 = np.full((nr, nc), -1)
    lab2[row_of, col_of] = label
    pieces = []
    for a, b in ((lab2[:, :-1], lab2[:, 1:]), (lab2[:-1], lab2[1:])):
        i, j = np.nonzero((a != b) & (a >= 0) & (b >= 0))
        for ii, jj, p, q in zip(i.tolist(), j.tolist(), a[i, j].tolist(),
                                b[i, j].tolist()):
            if q not in down.get(p, ()) and p not in down.get(q, ()):
                pieces.append((ii, jj, a is lab2[:, :-1]))
    pr = np.array([p[0] for p in pieces])
    pc = np.array([p[1] for p in pieces])
    along_row = np.array([p[2] for p in pieces])
    ax_, ay_ = xc[pc], yc[pr]
    bx_ = np.where(along_row, xc[np.minimum(pc + 1, nc - 1)], ax_)
    by_ = np.where(along_row, ay_, yc[np.minimum(pr + 1, nr - 1)])
    mx, my = (ax_ + bx_) / 2, (ay_ + by_) / 2
    ux, uy = (bx_ - ax_) * OFFSET, (by_ - ay_) * OFFSET
    sx = np.concatenate((mx - ux, mx + ux))
    sy = np.concatenate((my - uy, my + uy))
    mate = np.concatenate((np.arange(len(pieces)), np.arange(len(pieces))))
    t.append(time.perf_counter())

    # ---- grid 2: the lines. RasterSurface wants rows that run south to north.
    surface = cg.RasterSurface(filled[::-1], x0=xc[0], y0=yc[-1], dx=dx)
    lines = cg.trace(surface, net, sx, sy, step=STEP, reach=REACH, divide=mate)
    t.append(time.perf_counter())
    grid = cg.ContouredGrid(net, lines)
    kind, of, at, parent = grid.as_tree()
    t.append(time.perf_counter())

    status = [line.status for line in lines]
    print('seeds: %d (two beside each of %d divide pieces)' % (len(lines), len(pieces)))
    print('lines: ' + ', '.join('%s %d' % (s, status.count(s)) for s in
                                (cg.ARRIVED, cg.STALLED, cg.LEFT, cg.UNFINISHED)))
    L = np.array([line.s[-1] for line in lines if line.status == cg.ARRIVED])
    print('arrived lines\' lengths [m]: min %.0f, 10th percentile %.0f, median %.0f, '
          '90th percentile %.0f, max %.0f' % (L.min(), np.percentile(L, 10),
                                              np.median(L), np.percentile(L, 90),
                                              L.max()))
    drop = np.array([line.z[0] - line.z[-1] for line in lines
                     if line.status == cg.ARRIVED])
    print('their fall [m]: median %.1f, 90th percentile %.1f, max %.1f'
          % (np.median(drop), np.percentile(drop, 90), drop.max()))
    both = [p for p in grid.mates().values()
            if all(lines[k].status == cg.ARRIVED for k in p)]
    print('pieces whose two lines both arrived: %d; their feet are on different '
          'segments: %d' % (len(both),
                            sum(lines[a].foot[0] != lines[b].foot[0] for a, b in both)))
    feet = {}
    for line in lines:
        if line.foot:
            feet.setdefault(line.foot[0], set()).add(line.bank)
    print('segments with a line on them: %d of %d; with lines from both banks: %d'
          % (len(feet), len(records), sum(v >= {1, -1} for v in feet.values())))
    has = parent >= 0
    print('tree: %d points (%d network, %d line); every point before the one it '
          'passes to: %s; points that pass off the map: %d'
          % (kind.size, (kind == 'network').sum(), (kind == 'line').sum(),
             bool(np.all(parent[has] > np.arange(kind.size)[has])), (~has).sum()))
    print('time [s]: read, fill, route %.1f; network and seeds %.1f; trace %.1f; '
          'tree %.1f' % tuple(np.diff(t)))
    # Where the lines that stalled stopped: how far the fill had raised the ground.
    st = [line for line in lines if line.status == cg.STALLED]
    if st:
        raised = filled - dem
        ex = np.array([l.x[-1] for l in st])
        ey = np.array([l.y[-1] for l in st])
        jj = np.clip(((ex - xc[0]) / dx).round().astype(int), 0, nc - 1)
        ii = np.clip(((yc[0] - ey) / dx).round().astype(int), 0, nr - 1)
        print('stalled lines: %d stopped on ground the fill had raised (a filled '
              'pit, flat to 1e-4); %d on ground it had not'
              % ((raised[ii, jj] > 0).sum(), (raised[ii, jj] == 0).sum()))

        g = np.hypot(*surface.gradient(ex, ey))
        d = grid.index.nearest(ex, ey)[0]
        top = np.hypot(*surface.gradient(np.array([l.x[0] for l in st]),
                                         np.array([l.y[0] for l in st])))
        fell = np.array([l.z[0] - l.z[-1] for l in st])
        print('    where they stopped, the slope of the surface: 10th percentile '
              '%.4f, median %.4f, 90th %.4f (at their seeds: median %.3f)'
              % (np.percentile(g, 10), np.median(g), np.percentile(g, 90),
                 np.median(top)))
        print('    they had come %.0f m (median) and fallen %.1f m, and were %.0f m '
              '(median; 10th %.0f, 90th %.0f) from the nearest channel'
              % (np.median([l.s[-1] for l in st]), np.median(fell), np.median(d),
                 np.percentile(d, 10), np.percentile(d, 90)))
        ar = [l for l in lines if l.status == cg.ARRIVED]
        ga = np.hypot(*surface.gradient(
            np.array([l.x[-2] if l.x.size > 1 else l.x[-1] for l in ar]),
            np.array([l.y[-2] if l.y.size > 1 else l.y[-1] for l in ar])))
        print('    for comparison, the slope one point above the foot of the lines '
              'that arrived: median %.4f' % np.median(ga))

    # ---- figures
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.collections import LineCollection
    gy, gx = np.gradient(filled, dx)
    shade = (gx - gy) / np.sqrt(2 * (1 + gx**2 + gy**2))
    extent = (xc[0] - dx / 2, xc[-1] + dx / 2, yc[-1] - dx / 2, yc[0] + dx / 2)
    cats = sorted(feet)
    rng = np.random.default_rng(0)
    hue = dict(zip(cats, rng.permutation(len(cats))))

    def draw(ax, lw):
        ax.imshow(np.where(inb, shade, np.nan), cmap='gray', extent=extent,
                  vmin=-0.5, vmax=0.5, alpha=0.9)
        ok_ = [np.column_stack((l.x, l.y)) for l in lines if l.status == cg.ARRIVED]
        col = [plt.cm.tab20(hue[l.foot[0]] % 20) for l in lines
               if l.status == cg.ARRIVED]
        ax.add_collection(LineCollection(ok_, colors=col, linewidths=lw))
        bad = [np.column_stack((l.x, l.y)) for l in lines if l.status != cg.ARRIVED]
        ax.add_collection(LineCollection(bad, colors='red', linewidths=2 * lw))
        ax.add_collection(LineCollection(
            [np.column_stack((r['x'], r['y'])) for r in records],
            colors='navy', linewidths=3 * lw))
        ax.set_aspect('equal')

    fig, ax = plt.subplots(figsize=(16, 14))
    draw(ax, 0.15)
    ax.set_xlim(extent[0], extent[1])
    ax.set_ylim(extent[2], extent[3])
    ax.set_xlabel('Easting [m]')
    ax.set_ylabel('Northing [m]')
    ax.set_title('Trout Creek, 5 m DEM. Grid 1: the network from the %s heads '
                 '(navy). Grid 2: lines of steepest descent from beside the divides,\n'
                 'colored by the segment each reaches; red: did not arrive' % label)
    fig.tight_layout()
    fig.savefig(os.path.join(outdir, 'contoured_trout.png'), dpi=110)
    # A closer look: 1.5 km about the middle of the basin.
    cx, cy = x[inside].mean(), y[inside].mean()
    fig, ax = plt.subplots(figsize=(13, 13))
    draw(ax, 0.6)
    ax.set_xlim(cx - 750, cx + 750)
    ax.set_ylim(cy - 750, cy + 750)
    ax.set_xlabel('Easting [m]')
    ax.set_ylabel('Northing [m]')
    ax.set_title('Trout Creek, 5 m DEM: 1.5 km about the middle of the basin')
    fig.tight_layout()
    fig.savefig(os.path.join(outdir, 'contoured_trout_detail.png'), dpi=90)


if __name__ == '__main__':
    out = sys.argv[1] if len(sys.argv) > 1 else os.path.join(
        os.path.dirname(os.path.abspath(__file__)), 'contoured_trout')
    os.makedirs(out, exist_ok=True)
    print(__doc__)
    main(out, *sys.argv[2:4])
