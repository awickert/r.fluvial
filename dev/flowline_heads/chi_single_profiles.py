"""Is there a kink in chi-z along a single flow path through a field head?

The chi-z head finder (rivernetworkx.dreich._calculate_channel_head) assumes
that a profile from hilltop to channel is two straight pieces in chi-z with a
break at the head, and takes the best two-piece split. dev/divide_heads/
chiz_stem_tracking.py found that the split moves when the profile's
DOWNSTREAM end moves. Since chi is integrated upstream from that end, moving
the end only adds a constant to chi above it: the curve's shape cannot
change, only how much of it the fit is shown. This script looks at the curve.

For N_PROFILES field heads (those at the 0, 20, ..., 100th percentiles of D8
area at the head, so that nobody picks them) it takes the D8 path from the
hilltop through the head down to the first cell of drainage area >= A_STOP,
and computes, with the pit-filled elevations:

  chi      as dreich._build_channel_chi does: zero at the downstream end,
           summing dx * (A_0 / A)^(m/n) upstream, A_0 and m/n the dreich
           defaults (the values of Clubb et al., 2014).
  k        the local slope dz/dchi, by least squares over WINDOW path cells.
           On a channel that is straight in chi-z, k is constant.
  k_ch     the median k over the reach where the drainage area is at least
           CH_FRAC of the largest on the path's own stem (its last cell, on
           the stream it joins, left out): the lowest reach, channel by any
           account here;
           k / k_ch is tabulated.
  split    the head _calculate_channel_head returns when the profile is cut
           at the first cell of drainage area >= A_end, for each A_end in
           A_ENDS; and the one _calculate_channel_head_uppermost returns.

Inputs (none is written to): RASTERS (rasters.npz; `filled`), DEM
(georeference), HEADS (field heads; put on their paths as head_profiles.py
does, within its first SNAP_DISTS).

Choices: N_PROFILES and how they are picked, A_STOP (head_profiles'), CH_FRAC,
WINDOW, A_ENDS; A_0, m/n, and min_segment_length are dreich's defaults.

    python3 dev/flowline_heads/chi_single_profiles.py RASTERS DEM HEADS OUT.png
"""
import os
import sys

import numpy as np
from osgeo import gdal
from scipy.ndimage import gaussian_filter
from scipy.spatial import cKDTree

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
import head_profiles as hp  # noqa: E402
from rivernetworkx import dreich  # noqa: E402
from rivernetworkx import valleyheads as vh  # noqa: E402

gdal.UseExceptions()
N_PROFILES = 6
CH_FRAC = 0.5
WINDOW = 15                  # cells
A_ENDS = (2000, 5000, 10000, 20000, 50000)     # m^2
A_0, M_OVER_N, MIN_SEG = 1000.0, 0.525, 10     # dreich defaults


def main(rasters, dem_path, heads_path, out):
    gt = gdal.Open(dem_path).GetGeoTransform()
    dx = gt[1]
    filled = np.load(os.path.join(rasters, 'rasters.npz'))['filled']
    fi = dreich.build_flowinfo(filled, cellsize=dx)
    dreich.contributing_area(fi)
    dreich.distance_from_outlet(fi)
    row_of, col_of, fd = fi['row_of'], fi['col_of'], fi['fd']
    area = fi['ncontrib'] * dx * dx
    x = gt[0] + (col_of + 0.5) * dx
    y = gt[3] - (row_of + 0.5) * dx
    zs = gaussian_filter(filled.astype(float), 2.0 / dx)
    g0, g1 = np.gradient(zs, dx)
    lap = (np.gradient(g0, dx, axis=0) + np.gradient(g1, dx, axis=1))[row_of, col_of]
    field = np.loadtxt(heads_path, delimiter=',', skiprows=1)
    tree = cKDTree(np.column_stack((x, y)))
    a_stop = int(hp.A_STOP / dx**2)
    heads = []
    for fx, fy in field:
        near = np.array(tree.query_ball_point((fx, fy), hp.SNAP_DISTS[0]))
        path, _ = hp.main_stem(fi, near[np.argmax(area[near])], a_stop)
        heads.append(path[np.argmin(np.hypot(x[path] - fx, y[path] - fy))])
    heads = np.array(heads)
    order = np.argsort(area[heads])
    pick = heads[order[np.round(np.linspace(0, len(heads) - 1, N_PROFILES)).astype(int)]]

    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    fig, axes = plt.subplots(N_PROFILES, 2, figsize=(15, 4.2 * N_PROFILES))
    print('Columns per profile: distance along the path from the field head [m] '
          '(negative above); D8 area [m^2]; chi [m]; elevation [m]; k / k_ch.')
    for n, h in enumerate(pick.tolist()):
        path, k0 = hp.main_stem(fi, h, a_stop)
        nodeseq, chi, elev = dreich._build_channel_chi(fi, filled, int(path[0]),
                                                       int(path[-1]), A_0, M_OVER_N)
        assert nodeseq == path.tolist()
        chi, elev = np.asarray(chi, float), np.asarray(elev, float)
        s = fd[path[k0]] - fd[path]
        a = area[path]
        k = np.full(len(path), np.nan)
        hw = WINDOW // 2
        for i in range(hw, len(path) - hw):
            k[i] = np.polyfit(chi[i - hw:i + hw + 1], elev[i - hw:i + hw + 1], 1)[0]
        ch = a >= CH_FRAC * a[:-1].max()      # the path's last cell is the stream it joins
        ch[-1] = False
        k_ch = np.nanmedian(k[ch])
        i_cv = vh.uppermost_sustained(lap[path] > 0, 20, 0.8)
        splits = {}
        for a_end in A_ENDS:
            if a.max() < a_end:
                continue
            e = int(np.argmax(a >= a_end))
            sub = path[:e + 1]
            ns, c2, e2 = dreich._build_channel_chi(fi, filled, int(sub[0]), int(sub[-1]),
                                                   A_0, M_OVER_N)
            hd = dreich._calculate_channel_head(ns, c2, e2, MIN_SEG)
            hu = dreich._calculate_channel_head_uppermost(ns, c2, e2, MIN_SEG)
            splits[a_end] = (int(np.flatnonzero(path == hd)[0]) if hd in path else -1,
                             int(np.flatnonzero(path == hu)[0]) if hu in path else -1)
        print('\nprofile %d: field head A_D8 %.0f m^2; path %d cells, %.0f m; k_ch %.4f; '
              'convexity = 0 point %.0f m from the head'
              % (n + 1, a[k0], len(path), s[-1] - s[0], k_ch,
                 s[i_cv] if i_cv >= 0 else np.nan))
        print('  best split, by where the profile is cut (A_end m^2: distance from the '
              'field head m): ' + '; '.join('%g: %.0f' % (ae, s[v[0]])
                                            for ae, v in splits.items() if v[0] >= 0))
        print('  uppermost split, the same: ' + '; '.join(
            '%g: %.0f' % (ae, s[v[1]]) for ae, v in splits.items() if v[1] >= 0))
        for target in (-100, -75, -50, -30, -20, -10, 0, 10, 20, 30, 50, 75, 100, 150, 200):
            i = int(np.argmin(np.abs(s - target)))
            if abs(s[i] - target) < 2:
                print('  %6.0f | %7.0f | %8.1f | %7.2f | %5.2f'
                      % (s[i], a[i], chi[i], elev[i], k[i] / k_ch))
        ax = axes[n, 0]
        ax.plot(chi, elev, color='0.15', lw=1.6)
        fit = np.polyfit(chi[ch], elev[ch], 1)
        ax.plot(chi, np.polyval(fit, chi), color='0.6', lw=0.9, ls='--',
                label='line fitted to the lowest reach (A at least %g of its largest)' % CH_FRAC)
        ax.plot(chi[k0], elev[k0], 'o', color='#2a78d6', ms=9, mec='white',
                label='field head')
        if i_cv >= 0:
            ax.plot(chi[i_cv], elev[i_cv], 's', color='#1baf7a', ms=8, mec='white',
                    label='convexity = 0 point')
        for j, (ae, v) in enumerate(splits.items()):
            if v[0] >= 0:
                ax.plot(chi[v[0]], elev[v[0]], '^', color='#eb6834', ms=8, mec='white',
                        label='best split, profile cut at each A_end' if j == 0 else None)
                ax.annotate('%g' % ae, (chi[v[0]], elev[v[0]]), textcoords='offset points',
                            xytext=(5, -12), fontsize=8)
        ax.set_ylim(elev.min() - 1, elev.max() + 1)
        ax.set_xlabel('$\\chi$ [m]')
        ax.set_ylabel('Elevation $z$ [m]')
        ax.set_title('Profile %d: field head at %.0f m$^2$' % (n + 1, a[k0]), loc='left')
        if n == 0:
            ax.legend(fontsize=8, loc='lower right')
        ax = axes[n, 1]
        ax.semilogx(a, k / k_ch, color='0.15', lw=1.4)
        ax.axhline(1, color='0.6', lw=0.9, ls='--')
        ax.axvline(a[k0], color='#2a78d6', lw=1.5)
        if i_cv >= 0:
            ax.axvline(a[i_cv], color='#1baf7a', lw=1.5)
        ax.set_ylim(0, 3)
        ax.set_xlabel('D8 drainage area [m$^2$]')
        ax.set_ylabel('Local d$z$/d$\\chi$, relative to the channel reach')
    fig.tight_layout()
    fig.savefig(out, dpi=90)


if __name__ == '__main__':
    print(__doc__)
    main(*sys.argv[1:5])
