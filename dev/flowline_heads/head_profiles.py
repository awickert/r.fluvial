"""R = A_line / A_D8 along the flow paths through field-mapped channel heads.

Reads what flowline_convergence.py wrote (a_line, a_lost, a_d8, filled) and
the field heads, and tabulates, against distance along the flow path from each
head, the share of the D8 drainage area that lines of true steepest descent
carry through the same cell:

    R    = a_line / a_d8                  lines counted at the path's cell
    R3   = (largest a_line among the cell and its 8 neighbors) / a_d8
           (a thread of lines one cell beside the D8 path is the same thread)
    Rup  = (a_line + a_lost) / a_d8       were stalled lines to follow D8

Inputs (none is written to):
  RASTERS  the output directory of flowline_convergence.py, and the DEM it
           was run on (for the georeference only).
  HEADS    easting,northing of the field heads, one header line (Clubb et
           al., 2014, doi:10.1002/2013WR015167; Channel_head_coords.xlsx of
           Edinburgh DataShare 10283/524).

How a field head is put on a flow path: among the cells within SNAP_DIST of
its coordinates, the one of largest a_d8 names the valley; the flow path
through that cell (up its largest donors to a crest, down to A_STOP) is the
valley's path; the head is the cell of that path nearest the coordinates.
Nothing about a_line enters. Every head is kept, and how far each was moved
is printed.

Comparison cells: for each field head, N_DRAW cells drawn at random (seed 0)
from all cells whose a_d8 is within AREA_TOL (a factor) of the head's, at
least EDGE from the DEM's edge. Same drainage area, any place.

Where the thread starts: on each path, the first cell of the reach that keeps
R3 >= THETA all the way down to A_STOP (the cell below the lowest one with
R3 < THETA). Its distance along the path from the head, and its a_d8 against
the head's, say whether the lines' own thread begins at the mapped head.

Choices, none of them a result: SNAP_DIST (both values are run), A_STOP (as in
the tracing), HALF and BIN (the table), NEAR and FAR (the before-and-after
windows), THETAS (all are run), N_DRAW, AREA_TOL, EDGE.

    python3 dev/flowline_heads/head_profiles.py RASTERS DEM HEADS
"""
import os
import sys

import numpy as np
from osgeo import gdal

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
from rivernetworkx import dreich  # noqa: E402

gdal.UseExceptions()
SNAP_DISTS = (10.0, 20.0)   # m
A_STOP = 5e4                # m^2, as flowline_convergence.py
HALF, BIN = 150.0, 20.0     # m
NEAR, FAR = 10.0, 30.0      # m: "above" is FAR..NEAR above the head, "below" NEAR..FAR below
THETAS = (0.3, 0.5, 0.7)    # share of the D8 area that makes a thread
N_DRAW = 20
AREA_TOL = 1.1
EDGE = 50.0                 # m


def main_stem(fi, node, a_stop_cells):
    """The flow path through ``node``: up its largest donors to a crest, and
    down to the first cell of at least ``a_stop_cells``. Returns the nodes
    and the index of ``node`` among them."""
    delta, ds, ncon, recv = fi['delta'], fi['donorstack'], fi['ncontrib'], fi['recv']
    up, cur = [], int(node)
    while True:
        donors = [int(d) for d in ds[delta[cur]:delta[cur + 1]] if d != cur]
        if not donors:
            break
        cur = max(donors, key=lambda d: ncon[d])
        up.append(cur)
    down, cur = [], int(node)
    while ncon[cur] < a_stop_cells and recv[cur] != cur:
        cur = int(recv[cur])
        down.append(cur)
    return np.array(up[::-1] + [int(node)] + down), len(up)


def main(rasters, dem_path, heads_path):
    gt = gdal.Open(dem_path).GetGeoTransform()
    dx = gt[1]
    filled = np.load(os.path.join(rasters, 'filled.npy'))
    a_line = np.load(os.path.join(rasters, 'a_line.npy')).astype(float)
    a_lost = np.load(os.path.join(rasters, 'a_lost.npy')).astype(float)
    nr, nc = filled.shape
    fi = dreich.build_flowinfo(filled, cellsize=dx)
    dreich.contributing_area(fi)
    dreich.distance_from_outlet(fi)
    row_of, col_of, fd = fi['row_of'], fi['col_of'], fi['fd']
    area = fi['ncontrib'] * dx * dx
    assert np.array_equal(area.astype('f4'),
                          np.load(os.path.join(rasters, 'a_d8.npy'))[row_of, col_of])
    x = gt[0] + (col_of + 0.5) * dx
    y = gt[3] - (row_of + 0.5) * dx
    from scipy.ndimage import maximum_filter
    from scipy.spatial import cKDTree
    al = a_line[row_of, col_of]
    al3 = maximum_filter(a_line, 3)[row_of, col_of]
    lo = a_lost[row_of, col_of]
    a_stop = int(A_STOP / dx**2)
    field = np.loadtxt(heads_path, delimiter=',', skiprows=1)
    inside = ((field[:, 0] > gt[0] + EDGE) & (field[:, 0] < gt[0] + nc * dx - EDGE)
              & (field[:, 1] < gt[3] - EDGE) & (field[:, 1] > gt[3] - nr * dx + EDGE))
    print('field heads: %d; at least %g m inside the DEM: %d'
          % (len(field), EDGE, inside.sum()))
    field = field[inside]
    tree = cKDTree(np.column_stack((x, y)))

    def profiles(nodes, name):
        rows = []
        for n, h in enumerate(nodes.tolist()):
            path, k0 = main_stem(fi, h, a_stop)
            s = fd[path[k0]] - fd[path]                  # + downstream of the head
            rows.append(np.column_stack((np.full(path.size, n), s, area[path],
                                         al[path], al3[path], lo[path])))
        tab = np.vstack(rows)
        np.savetxt(os.path.join(rasters, 'profiles_%s.csv' % name), tab, delimiter=',',
                   fmt=('%d', '%.2f', '%.0f', '%.0f', '%.0f', '%.0f'), comments='',
                   header='path,distance_below_head_m,A_D8_m2,A_line_m2,'
                          'A_line_3x3max_m2,A_lost_m2')
        return tab

    def table(tab, name):
        n = int(tab[:, 0].max()) + 1
        print('\n%s: %d paths. Distance is along the path, negative above the head. '
              'Columns: distance bin [m]; cells; median A_D8 [m^2]; R 25th '
              'percentile, median, 75th; median R3; median Rup; fraction of cells '
              'with R3 >= 0.5.' % (name, n))
        for b0 in np.arange(-HALF, HALF, BIN):
            m = (tab[:, 1] >= b0) & (tab[:, 1] < b0 + BIN)
            if not m.any():
                continue
            A = tab[m, 2]
            R, R3, Rup = tab[m, 3] / A, tab[m, 4] / A, (tab[m, 3] + tab[m, 5]) / A
            print('  %5.0f to %5.0f | %6d | %8.0f | %5.2f %5.2f %5.2f | %5.2f | %5.2f | %5.2f'
                  % ((b0, b0 + BIN, m.sum(), np.median(A)) + tuple(np.percentile(
                      R, [25, 50, 75])) + (np.median(R3), np.median(Rup),
                                           np.mean(R3 >= 0.5))))
        # each path's own before and after
        d = []
        for k in range(n):
            t = tab[tab[:, 0] == k]
            up = (t[:, 1] <= -NEAR) & (t[:, 1] >= -FAR)
            dn = (t[:, 1] >= NEAR) & (t[:, 1] <= FAR)
            if up.any() and dn.any():
                d.append((np.median(t[up, 4] / t[up, 2]), np.median(t[dn, 4] / t[dn, 2])))
        d = np.array(d)
        print('  per path, median R3 over the %g-%g m above and the %g-%g m below the '
              'head (%d paths with both): above, median over paths %.2f (25th %.2f, '
              '75th %.2f); below, %.2f (%.2f, %.2f); paths where below > above: %.2f; '
              'paths with above < 0.5 <= below: %.2f'
              % ((NEAR, FAR, NEAR, FAR, len(d), np.median(d[:, 0]))
                 + tuple(np.percentile(d[:, 0], [25, 75])) + (np.median(d[:, 1]),)
                 + tuple(np.percentile(d[:, 1], [25, 75]))
                 + (np.mean(d[:, 1] > d[:, 0]), np.mean((d[:, 0] < 0.5) & (d[:, 1] >= 0.5)))))
        return d

    def thread_starts(tab, name):
        from scipy.stats import spearmanr
        print('\n%s: where the thread starts. Columns: THETA; paths with a start; '
              'start minus head along the path [m] (negative: the thread starts above '
              'the head): 10th percentile, 25th, median, 75th, 90th; fraction of paths '
              'with the start within 10, 20, 30 m of the head; A_D8 at the start [m^2]: '
              '25th percentile, median, 75th; Spearman rank correlation between A_D8 at '
              'the start and A_D8 at the head.' % name)
        for theta in THETAS:
            e = []
            for k in range(int(tab[:, 0].max()) + 1):
                t = tab[tab[:, 0] == k]
                low = np.flatnonzero(t[:, 4] / t[:, 2] < theta)
                i = low[-1] + 1 if low.size else 0
                if i < len(t):
                    e.append((t[i, 1], t[i, 2], t[np.argmin(np.abs(t[:, 1])), 2]))
            e = np.array(e)
            print('  %.1f | %4d | %5.0f %5.0f %5.0f %5.0f %5.0f | %.2f %.2f %.2f | '
                  '%6.0f %6.0f %6.0f | %5.2f'
                  % ((theta, len(e)) + tuple(np.percentile(e[:, 0], [10, 25, 50, 75, 90]))
                     + tuple(np.mean(np.abs(e[:, 0]) <= w) for w in (10, 20, 30))
                     + tuple(np.percentile(e[:, 1], [25, 50, 75]))
                     + (spearmanr(e[:, 1], e[:, 2])[0],)))

    tabs = {}
    for snap in SNAP_DISTS:
        heads, moved = [], []
        for fx, fy in field:
            near = np.array(tree.query_ball_point((fx, fy), snap))
            path, _ = main_stem(fi, near[np.argmax(area[near])], a_stop)
            dist = np.hypot(x[path] - fx, y[path] - fy)
            heads.append(path[np.argmin(dist)])
            moved.append(dist.min())
        heads, moved = np.array(heads), np.array(moved)
        print('\n=== SNAP_DIST %g m: heads moved by a median of %.1f m (90th percentile '
              '%.1f, max %.1f); A_D8 at the head [m^2]: 10th percentile %.0f, median '
              '%.0f, 90th %.0f, max %.0f; heads at or above A_STOP: %d'
              % ((snap, np.median(moved), np.percentile(moved, 90), moved.max())
                 + tuple(np.percentile(area[heads], [10, 50, 90]))
                 + (area[heads].max(), (area[heads] >= A_STOP).sum())))
        tabs[snap] = profiles(heads, 'field_heads_snap%g' % snap)
        table(tabs[snap], 'Field heads')
        thread_starts(tabs[snap], 'Field heads')
        rng = np.random.default_rng(0)
        ok = ((x > gt[0] + EDGE) & (x < gt[0] + nc * dx - EDGE)
              & (y < gt[3] - EDGE) & (y > gt[3] - nr * dx + EDGE))
        order = np.argsort(area)
        pick = []
        for a in area[heads]:
            i0, i1 = np.searchsorted(area[order], [a / AREA_TOL, a * AREA_TOL])
            cand = order[i0:i1]
            cand = cand[ok[cand]]
            pick.extend(rng.choice(cand, N_DRAW).tolist())
        pick = np.array(pick)
        print('\ncomparison cells: %d (%d per head); A_D8 median %.0f m^2'
              % (pick.size, N_DRAW, np.median(area[pick])))
        tabs[(snap, 'c')] = profiles(pick, 'same_area_snap%g' % snap)
        table(tabs[(snap, 'c')], 'Same-area cells')
        thread_starts(tabs[(snap, 'c')], 'Same-area cells')

    # ---- figure: every head's R3 against distance, and the medians
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    fig, axes = plt.subplots(1, len(SNAP_DISTS), figsize=(8 * len(SNAP_DISTS), 6),
                             sharey=True)
    centers = np.arange(-HALF, HALF, 5.0) + 2.5
    for ax, snap in zip(np.atleast_1d(axes), SNAP_DISTS):
        for tab, color, label in ((tabs[(snap, 'c')], 'C1', 'same-area cells'),
                                  (tabs[snap], 'C0', 'field heads')):
            R3 = tab[:, 4] / tab[:, 2]
            if color == 'C0':
                for k in range(int(tab[:, 0].max()) + 1):
                    m = (tab[:, 0] == k) & (np.abs(tab[:, 1]) <= HALF)
                    ax.plot(tab[m, 1], R3[m], color='C0', lw=0.4, alpha=0.35)
            q = np.array([np.percentile(R3[np.abs(tab[:, 1] - c) <= 2.5], [25, 50, 75])
                          if (np.abs(tab[:, 1] - c) <= 2.5).any() else [np.nan] * 3
                          for c in centers])
            ax.fill_between(centers, q[:, 0], q[:, 2], color=color, alpha=0.25)
            ax.plot(centers, q[:, 1], color=color, lw=2.5, label=label + ' (median, quartiles)')
        ax.axvline(0, color='k', lw=0.8)
        ax.set_ylim(0, 1.5)
        ax.set_xlabel('Distance along the flow path from the head [m]; downstream positive')
        ax.set_title('Heads put on their paths within %g m' % snap)
    np.atleast_1d(axes)[0].set_ylabel('R3: share of the D8 drainage area that lines of\n'
                                      'steepest descent carry through the same cell')
    np.atleast_1d(axes)[0].legend(loc='upper left')
    fig.tight_layout()
    fig.savefig(os.path.join(rasters, 'head_profiles.png'), dpi=110)


if __name__ == '__main__':
    print(__doc__)
    main(*sys.argv[1:4])
