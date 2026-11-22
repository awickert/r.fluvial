"""Every head of the 50/50 line of chi with diffusion, and the long profile
through each. (Andy, 22 November 2026: "Find all channel heads from the 2-m
smoothing. Trace long profiles up all of these.")

Inputs (none is written to):
  RASTERS  directory with rasters.npz of flowline_convergence.py on the DEM:
           `filled` (pit-filled DEM, row 0 north) and `a_line` (area whose
           traced lines of steepest descent pass through the cell, m^2).
  DEM      the DEM that RASTERS was made from (georeference, and its
           elevations before pit filling).
  RAW      a second DEM on the same grid whose elevations are sampled along
           each profile (for Mid Bailey Run: the 1 m lidar DEM before any
           smoothing). Give DEM again where there is none.
  LC       l_c [m], the one cross-over length for the landscape that
           chi_diffusion.py fitted (a from the traced lines).
  OUT      output directory.

Definitions, with a = max(a_line, one cell) / dx [m], A the D8 drainage area
from rivernetworkx.dreich.build_flowinfo + contributing_area on `filled`
[m^2], A_0 and m those of hillslope_channel_split.py:
  v = a (A / A_0)^m,   F = v / (v + LC),   "fluvial": F >= 1/2.
  HEAD (the rule used throughout): a fluvial cell with a D8 receiver other
      than itself that NONE of its D8 donors (all of them, not only the
      largest) is fluvial, and that is at least EDGE from every side of
      the DEM. The count under the rule of
      dev/synthetic_landlab/chi_diffusion_map.py (the donor of LARGEST D8
      area is not fluvial) is printed beside it for comparison only.
  PROFILE of a head: up the donor of largest D8 area (ties: the donor of
      largest node index) from the head until a cell without donors (the
      crest); down the D8 receivers from the head to the first cell with
      A >= A_STOP, which is kept, or to a cell that is its own receiver (the
      DEM's edge).
Nothing is filtered: every head gets a profile and a row of attributes.

Two attributes exist because the D8 path and the thread of traced lines are
not the same cells (a D8 path often runs one cell beside the thread, and a
thread's side cells have small D8 areas and no fluvial donor):
  tip8    1 if none of the head's 8 neighbors is both fluvial and higher on
          `filled`: the head is an upper end of the 50/50 line as drawn, not
          a cell on the side of it.
  F3      F with a_line replaced by the largest a_line among the cell and its
          8 neighbors (head_profiles.py's R3: "a thread of lines one cell
          beside the D8 path is the same thread"). stays3, L_fluv3 and
          n_gap3 are stays, L_fluv and n_gap with F3 in place of F.

Choices, none of them a result: EDGE and A_STOP (head_profiles.py's, as the
task set them); SLOPE_WINDOW (the reach over which the windowed slope is
taken; ca_transition.py reruns its tables with it halved and doubled, which
is why three are stored).

Written to OUT:
  heads.csv      one row per head; columns are defined in its header line and
                 printed below.
  profiles.npz   every profile's cells end to end, crest first. `start[i]` to
                 `start[i+1]` are the cells of profile i; `k_head[i]` is the
                 index of the head within its profile. Per-cell arrays:
      node       node index of rivernetworkx.dreich (row-major over the DEM)
      x, y       cell center [m]
      dist       distance along the path from the head [m], + downstream
      z          elevation on `filled` [m]
      z_dem      elevation on DEM (before pit filling) [m]
      z_raw      elevation on RAW [m]
      area       D8 drainage area A [m^2]
      a_line     area from the traced lines [m^2] (not floored)
      slope      drop to the D8 receiver over the step, on `filled` [-]
      slope_w<W> drop on `filled` from the cell to the cell W / dx steps
                 down its D8 path, over the path length between them [-],
                 for W = SLOPE_WINDOW / 2, SLOPE_WINDOW, 2 SLOPE_WINDOW
                 (nan where the path ends sooner)
      chi        sum of step (A_0 / A)^m upstream from the profile's last
                 cell [m]: ordinary chi
      chi_D      sum of step / ((A / A_0)^m + LC / a) upstream from the
                 profile's last cell [m]: chi with diffusion
      F          the stream-power share
      F3         the same with the 3 x 3 largest a_line (above)

    python3 dev/flowline_heads/ca_heads_profiles.py RASTERS DEM RAW LC OUT
"""
import os
import sys

import numpy as np
from osgeo import gdal
from scipy.ndimage import maximum_filter

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.dirname(os.path.dirname(HERE)))
import head_profiles as hp  # noqa: E402
import hillslope_channel_split as hs  # noqa: E402
from rivernetworkx import dreich  # noqa: E402

gdal.UseExceptions()
EDGE = hp.EDGE              # m
A_STOP = hp.A_STOP          # m^2
SLOPE_WINDOW = 10.0         # m; a proposal


def walk(start, nxt, stop):
    """Follow ``nxt`` from every node of ``start`` at once until ``stop`` is
    true at the node reached (that node is kept) or nxt is negative or the
    node itself. Returns (which start, step number, node), sorted by start
    and step; step 0 (the start itself) is not included."""
    idx = np.arange(start.size)
    cur = start.copy()
    alive = ~stop[cur]
    out_i, out_k, out_n = [], [], []
    k = 0
    while alive.any():
        idx, cur = idx[alive], cur[alive]
        n = nxt[cur]
        go = (n >= 0) & (n != cur)
        idx, cur = idx[go], n[go]
        k += 1
        out_i.append(idx)
        out_k.append(np.full(idx.size, k))
        out_n.append(cur)
        alive = ~stop[cur]
    if not out_i:
        return (np.zeros(0, int),) * 3
    i, kk, n = np.concatenate(out_i), np.concatenate(out_k), np.concatenate(out_n)
    o = np.lexsort((kk, i))
    return i[o], kk[o], n[o]


def main(rasters, dem_path, raw_path, lc, out):
    lc = float(lc)
    os.makedirs(out, exist_ok=True)
    ds = gdal.Open(dem_path)
    gt = ds.GetGeoTransform()
    dx = gt[1]
    z_dem = ds.ReadAsArray().astype(float)
    raw = gdal.Open(raw_path)
    assert raw.GetGeoTransform() == gt and raw.RasterXSize == ds.RasterXSize, 'RAW grid differs'
    z_raw = raw.ReadAsArray().astype(float)
    r = np.load(os.path.join(rasters, 'rasters.npz'))
    filled = r['filled']
    nr, nc = filled.shape
    print('INPUTS')
    print('  RASTERS %s/rasters.npz: filled (D8 routing, elevations), a_line (a)' % rasters)
    print('  DEM     %s: georeference; z_dem. %d x %d cells of %g m' % (dem_path, nr, nc, dx))
    print('  RAW     %s: z_raw' % raw_path)
    print('PARAMETERS')
    print('  LC = %g m (command line; the landscape l_c of chi_diffusion.py, a from lines)' % lc)
    print('  A_0 = %g m^2, m = %g (hillslope_channel_split.A_0, M_OVER_N)' % (hs.A_0, hs.M_OVER_N))
    print('  EDGE = %g m, A_STOP = %g m^2 (head_profiles.py; set by the task)' % (EDGE, A_STOP))
    print('  SLOPE_WINDOW = %g m (this script; a proposal; stored at half and double too)'
          % SLOPE_WINDOW)

    fi = dreich.build_flowinfo(filled, cellsize=dx)
    dreich.contributing_area(fi)
    dreich.distance_from_outlet(fi)
    row_of, col_of, recv, N = fi['row_of'], fi['col_of'], fi['recv'], fi['N']
    fd = fi['fd'].astype(float)
    area = fi['ncontrib'] * dx * dx
    zf = filled[row_of, col_of].astype(float)
    al = r['a_line'][row_of, col_of].astype(float)
    a = np.maximum(al, dx * dx) / dx
    aterm = (area / hs.A_0) ** hs.M_OVER_N
    v = a * aterm
    F = v / (v + lc)
    fluv = F >= 0.5
    v3 = np.maximum(maximum_filter(r['a_line'], 3)[row_of, col_of].astype(float),
                    dx * dx) / dx * aterm
    F3 = v3 / (v3 + lc)
    fluv3 = F3 >= 0.5
    node = np.arange(N)
    has = recv != node
    step = np.where(fi['flc'] == 2, np.sqrt(2.0) * dx, dx)
    x = gt[0] + (col_of + 0.5) * dx
    y = gt[3] - (row_of + 0.5) * dx
    inside = ((x > gt[0] + EDGE) & (x < gt[0] + nc * dx - EDGE)
              & (y < gt[3] - EDGE) & (y > gt[3] - nr * dx + EDGE))
    # donors
    n_fluv_don = np.bincount(recv[has & fluv], minlength=N)
    o = np.argsort(area[has], kind='stable')
    big = np.full(N, -1)
    big[recv[has][o]] = node[has][o]            # donor of largest area (last written wins)
    head_any = fluv & (n_fluv_don == 0)
    head_big = fluv & ((big < 0) | ~fluv[np.maximum(big, 0)])
    print('\nMASKS (cells of %d)' % N)
    print('  fluvial, F >= 1/2: %d (%.4f of the DEM)' % (fluv.sum(), fluv.mean()))
    print('  fluvial with no fluvial D8 donor: %d' % head_any.sum())
    print('    of these, their own receiver (edge or pit): %d' % (head_any & ~has).sum())
    print('    of these, with a receiver and >= %g m inside the DEM = HEADS: %d'
          % (EDGE, (head_any & has & inside).sum()))
    print('  for comparison only, the largest-donor rule (fluvial; donor of largest area not '
          'fluvial or absent; with a receiver; inside): %d' % (head_big & has & inside).sum())
    heads = np.flatnonzero(head_any & has & inside)
    nh = heads.size
    # tip8: no fluvial 8-neighbor that is higher (heads are >= EDGE inside, so all 8 exist)
    fl2 = np.zeros((nr, nc), bool)
    fl2[row_of, col_of] = fluv
    hr, hc = row_of[heads], col_of[heads]
    higher = np.zeros(nh, bool)
    n_nb = np.zeros(nh, int)
    for dr in (-1, 0, 1):
        for dc in (-1, 0, 1):
            if dr or dc:
                f = fl2[hr + dr, hc + dc]
                n_nb += f
                higher |= f & (filled[hr + dr, hc + dc] > filled[hr, hc])
    tip8 = ~higher

    # ---- down from each head to A >= A_STOP or the edge
    stop = (area >= A_STOP) | ~has
    di, dk, dn = walk(heads, np.where(has, recv, -1), stop)
    # ---- up the largest donors to the crest
    ui, uk, un = walk(heads, big, np.zeros(N, bool))
    n_up = np.bincount(ui, minlength=nh)
    n_dn = np.bincount(di, minlength=nh)
    length = n_up + 1 + n_dn
    start = np.r_[0, np.cumsum(length)]
    prof = np.empty(start[-1], dtype=np.int64)
    pid = np.repeat(np.arange(nh), length)
    k_head = n_up.copy()
    prof[start[:-1] + k_head] = heads
    prof[start[ui] + n_up[ui] - uk] = un
    prof[start[di] + n_up[di] + dk] = dn
    dist = fd[heads][pid] - fd[prof]
    last = start[1:] - 1
    print('\nPROFILES: %d; cells in all %d (unique cells %d). Length in cells: min %d, '
          'median %d, max %d' % (nh, prof.size, np.unique(prof).size, length.min(),
                                 np.median(length), length.max()))

    # ---- windowed slope: per node, the node k steps down
    slope1 = np.where(has, (zf - zf[recv]) / step, np.nan)
    sw = {}
    for w in (SLOPE_WINDOW / 2, SLOPE_WINDOW, SLOPE_WINDOW * 2):
        k = max(1, int(round(w / dx)))
        t, ok = node.copy(), np.ones(N, bool)
        for _ in range(k):
            ok &= recv[t] != t
            t = recv[t]
        with np.errstate(invalid='ignore', divide='ignore'):
            sw[w] = np.where(ok, (zf - zf[t]) / (fd - fd[t]), np.nan)
        print('  slope_w%g: drop over %d steps down the D8 path' % (w, k))

    # ---- chi and chi_D upstream from each profile's last cell
    def upstream_sum(wt):
        w_ = wt[prof].copy()
        w_[last] = 0.0                     # the step out of the last cell is not in the path
        c = np.cumsum(w_)
        tot = c[last]
        return tot[pid] - c + w_           # sum over cells from this one to the one above last

    chi = upstream_sum(step / aterm)
    chi_d = upstream_sum(step / (aterm + lc / a))

    # ---- attributes of each head
    isdown = np.zeros(prof.size, bool)
    isdown[start[di] + n_up[di] + dk] = True
    nonfl = isdown & ~fluv[prof]
    # first non-fluvial cell below the head
    pos = np.arange(prof.size)
    first_nf = np.full(nh, -1)
    idx_nf = pos[nonfl]
    pn = pid[nonfl]
    u, f0 = np.unique(pn, return_index=True)
    first_nf[u] = idx_nf[f0]
    end_area = area[prof[last]]
    reach = end_area >= A_STOP
    l_fluv = np.where(first_nf >= 0, dist[np.maximum(first_nf, 0)], dist[last])
    n_gap = np.bincount(pn, minlength=nh)
    gap_len = np.bincount(pn, weights=step[prof[nonfl]], minlength=nh)
    stays = (first_nf < 0) & reach
    nonfl3 = isdown & ~fluv3[prof]
    first_nf3 = np.full(nh, -1)
    u3, f3 = np.unique(pid[nonfl3], return_index=True)
    first_nf3[u3] = pos[nonfl3][f3]
    l_fluv3 = np.where(first_nf3 >= 0, dist[np.maximum(first_nf3, 0)], dist[last])
    n_gap3 = np.bincount(pid[nonfl3], minlength=nh)
    stays3 = (first_nf3 < 0) & reach
    l_down = dist[last]
    cols = [
        ('head', np.arange(nh), '%d', 'index of the head and of its profile in profiles.npz'),
        ('x', x[heads], '%.2f', 'easting of the cell center [m]'),
        ('y', y[heads], '%.2f', 'northing of the cell center [m]'),
        ('z', zf[heads], '%.2f', 'elevation of the head on `filled` [m]'),
        ('A_d8', area[heads], '%.0f', 'D8 drainage area at the head [m^2]'),
        ('a_line', al[heads], '%.0f', 'area from the traced lines at the head [m^2]'),
        ('F', F[heads], '%.3f', 'stream-power share at the head'),
        ('L_crest', -dist[start[:-1]], '%.1f', 'path length from the crest to the head [m]'),
        ('L_down', l_down, '%.1f', 'path length from the head to the profile\'s last cell [m]'),
        ('A_end', end_area, '%.0f', 'D8 area at the profile\'s last cell [m^2]'),
        ('reaches', reach.astype(int), '%d', '1 if the last cell has A >= A_STOP (0: the path '
         'left the DEM first)'),
        ('L_fluv', l_fluv, '%.1f', 'path length from the head to the first cell below it with '
         'F < 1/2 [m]; L_down if there is none'),
        ('stays', stays.astype(int), '%d', '1 if every cell from the head to the last cell has '
         'F >= 1/2 and reaches = 1'),
        ('n_gap', n_gap, '%d', 'cells below the head with F < 1/2'),
        ('L_gap', gap_len, '%.1f', 'summed D8 steps out of those cells [m]'),
        ('tip8', tip8.astype(int), '%d', '1 if no 8-neighbor of the head is fluvial and higher '
         'on `filled`'),
        ('n_nb', n_nb, '%d', 'fluvial cells among the head\'s 8 neighbors'),
        ('L_fluv3', l_fluv3, '%.1f', 'L_fluv with F3 (3 x 3 largest a_line) in place of F'),
        ('stays3', stays3.astype(int), '%d', 'stays with F3 in place of F'),
        ('n_gap3', n_gap3, '%d', 'n_gap with F3 in place of F'),
    ]
    print('\nCOLUMNS of heads.csv')
    for name, _, _, what in cols:
        print('  %-8s %s' % (name, what))
    np.savetxt(os.path.join(out, 'heads.csv'), np.column_stack([c[1] for c in cols]),
               delimiter=',', fmt=[c[2] for c in cols], comments='',
               header=','.join(c[0] for c in cols))
    np.savez_compressed(
        os.path.join(out, 'profiles.npz'), start=start, k_head=k_head, node=prof,
        x=x[prof].astype('f8'), y=y[prof].astype('f8'), dist=dist.astype('f4'),
        z=zf[prof].astype('f4'), z_dem=z_dem[row_of, col_of][prof].astype('f4'),
        z_raw=z_raw[row_of, col_of][prof].astype('f4'), area=area[prof].astype('f4'),
        a_line=al[prof].astype('f4'), slope=slope1[prof].astype('f4'),
        chi=chi.astype('f4'), chi_D=chi_d.astype('f4'), F=F[prof].astype('f4'),
        F3=F3[prof].astype('f4'),
        lc=lc, dx=dx, gt=np.array(gt), shape=np.array([nr, nc]),
        **{'slope_w%g' % w: s[prof].astype('f4') for w, s in sw.items()})

    q = lambda v_: tuple(np.percentile(v_, [10, 25, 50, 75, 90]))   # noqa: E731
    print('\nHEADS: %d. Percentiles over heads: 10th, 25th, median, 75th, 90th.' % nh)
    for name in ('A_d8', 'a_line', 'F', 'z', 'L_crest', 'L_down', 'L_fluv', 'n_gap'):
        val = dict((c[0], c[1]) for c in cols)[name]
        print('  %-8s %10.1f %10.1f %10.1f %10.1f %10.1f' % ((name,) + q(val)))
    print('  reaches A_STOP: %d; leaves the DEM first: %d' % (reach.sum(), (~reach).sum()))
    print('  stays = 1 (fluvial all the way to A_STOP): %d; stays = 0: %d'
          % (stays.sum(), (~stays).sum()))
    print('  the head is the only fluvial cell of its run (the receiver has F < 1/2): %d'
          % (l_fluv <= np.sqrt(2) * dx + 1e-6).sum())
    print('  L_fluv [m] at least 5, 10, 20, 50, 100: %s'
          % ' '.join('%d' % (l_fluv >= w).sum() for w in (5, 10, 20, 50, 100)))
    print('  reaches and L_gap [m] at most 0, 2, 5, 10, 20: %s'
          % ' '.join('%d' % (reach & (gap_len <= w)).sum() for w in (0, 2, 5, 10, 20)))
    print('  tip8 = 1: %d (of which with no fluvial neighbor at all: %d); tip8 = 0: %d'
          % (tip8.sum(), (tip8 & (n_nb == 0)).sum(), (~tip8).sum()))
    print('  stays3 = 1: %d' % stays3.sum())
    print('  cross-table, heads: tip8 & stays %d; tip8 & stays3 %d; tip8 & reaches %d; '
          'tip8 & stays3 & L_down >= 50 m: %d'
          % ((tip8 & stays).sum(), (tip8 & stays3).sum(), (tip8 & reach).sum(),
             (tip8 & stays3 & (l_down >= 50)).sum()))
    for name, m_ in (('tip8 & stays3', tip8 & stays3), ('tip8 = 0', ~tip8)):
        print('  %s (%d): A_d8 [m^2] %s; a_line / A_d8 %s; L_down [m] %s' % (
            (name, m_.sum()) + tuple(' '.join('%.3g' % t for t in q(val[m_]))
                                     for val in (area[heads], al[heads] / area[heads],
                                                 l_down))))
    filled_cells = (zf[prof] - z_dem[row_of, col_of][prof]) > 1e-3
    print('  profile cells raised by pit filling by more than 1 mm: %.4f of all profile cells; '
          '%.4f of those below a head' % (filled_cells.mean(), filled_cells[isdown].mean()))
    print('wrote %s/heads.csv and profiles.npz' % out)


if __name__ == '__main__':
    print(__doc__)
    main(*sys.argv[1:6])
