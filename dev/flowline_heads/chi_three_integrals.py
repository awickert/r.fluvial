"""The three chi integrals written out along one drainage. (Andy, 22 November
2026: "Pick a characteristic drainage. Give me the chi integral, the
hillslope-chi integral, and the full channel-hillslope chi integral for it.")

Along one flow path, from its lower end (x = 0) upstream to the crest, with
A the D8 drainage area, a the specific catchment area from the traced lines
(a_len / cell, the length of traced line per cell, floored at one cell), A_0 and m those of
hillslope_channel_split.py, and l_c the one value for the landscape
(argument LC, from chi_diffusion_smoothed.txt):

    channel:           chi   = sum dx / (A / A_0)^m                   [m]
    hillslope:         chi_h = sum dx / (l_c / a) = (sum a dx) / l_c  [m]
    channel-hillslope: chi_D = sum dx / [ (A / A_0)^m + l_c / a ]     [m]

Each step dx (cell or diagonal) takes A and a of its upstream cell, as in
chi_diffusion.fit. The integrand of chi_D is the harmonic combination of the
other two: 1 / (1/i_c + 1/i_h), so it follows whichever is SMALLER.

The path is crest to the first cell of A >= A_end (the last of
hillslope_channel_split.A_ENDS), through a field head snapped as in
chi_diffusion.py (SNAP = head_profiles.SNAP_DISTS[0]; SNAP 0, from
chi_three_integrals_known.py, takes the cell at the coordinate). The drainage is the
field head whose D8 area at the snapped cell is nearest the median over all
field heads with a full path (Claude's choice of "characteristic"; a
proposal), or nearest another QUANTILE of it (optional last argument). Rasters are those of the smoothed, pit-filled DEM in RASTERS.

Printed: the path; one line z ~ each chi over the whole path (slope and RMS
misfit; nothing else is fitted, and l_c is not fitted to this path); the
cross-over cell a (A/A_0)^m >= l_c; a table every EVERY m along the path.
All cells go to OUT.csv; the figure to OUT.png. A second figure, OUT_parts.png, is
each chi against elevation over its own part ALONE, with one least-squares
line: the channel chi from the head to the lower end (after Perron and
Royden, 2013), and the hillslope chi_h from the crest to the head. A third,
OUT_residual.png, is elevation minus the one line z ~ chi_D fitted over the
whole path, against distance and against chi_D.

    python3 dev/flowline_heads/chi_three_integrals.py RASTERS DEM HEADS LC OUT [QUANTILE]
"""
import os
import sys

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from osgeo import gdal  # noqa: E402
from scipy.spatial import cKDTree  # noqa: E402

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
import head_profiles as hp  # noqa: E402
import hillslope_channel_split as hs  # noqa: E402
from rivernetworkx import dreich  # noqa: E402

gdal.UseExceptions()
EVERY = 10.0   # m, spacing of the printed table


def main(rasters, dem_path, heads_path, lc, out, snap=hp.SNAP_DISTS[0], ks_known=None,
         site='Mid Bailey Run', quantile=0.5):
    lc = float(lc)
    gt = gdal.Open(dem_path).GetGeoTransform()
    dx = gt[1]
    r = np.load(os.path.join(rasters, 'rasters.npz'))
    filled = r['filled']
    fi = dreich.build_flowinfo(filled, cellsize=dx)
    dreich.contributing_area(fi)
    dreich.distance_from_outlet(fi)
    row_of, col_of, fd = fi['row_of'], fi['col_of'], fi['fd']
    area = fi['ncontrib'] * dx * dx
    z_n = filled[row_of, col_of].astype(float)
    a = np.maximum(r['a_len'][row_of, col_of].astype(float), dx * dx) / dx
    x = gt[0] + (col_of + 0.5) * dx
    y = gt[3] - (row_of + 0.5) * dx
    step = np.where(fi['flc'] == 2, np.sqrt(2.0) * dx, dx)
    field = np.loadtxt(heads_path, delimiter=',', skiprows=1)
    tree = cKDTree(np.column_stack((x, y)))
    a_stop = int(hp.A_STOP / dx**2)
    cands = []
    for k, (fx, fy) in enumerate(field):
        if snap == 0:           # the head is the cell at the coordinate
            h = int(tree.query((fx, fy))[1])
        else:
            near = np.array(tree.query_ball_point((fx, fy), snap))
            path, _ = hp.main_stem(fi, near[np.argmax(area[near])], a_stop)
            h = path[np.argmin(np.hypot(x[path] - fx, y[path] - fy))]
        path, k0 = hp.main_stem(fi, h, a_stop)
        if area[path].max() >= hs.A_ENDS[-1]:
            cands.append((k, path, k0))
    ah = np.array([area[p[k0]] for _, p, k0 in cands])
    pick = int(np.argmin(np.abs(np.log(ah / np.quantile(ah, quantile)))))
    k, path, k0 = cands[pick]
    e = int(np.argmax(area[path] >= hs.A_ENDS[-1])) + 1
    p = path[:e]
    print('RASTERS %s; l_c = %g m; A_0 = %g m^2; m = %g' % (rasters, lc, hs.A_0, hs.M_OVER_N))
    print('Heads with a full path: %d of %d; D8 area at the snapped head, 25th, '
          'median, 75th: %.0f, %.0f, %.0f m^2.' % ((len(cands), len(field))
                                                    + tuple(np.percentile(ah, [25, 50, 75]))))
    print('Quantile of that area asked for: %g.' % quantile)
    print('Chosen: head %d (row of HEADS, from 0) at %.1f, %.1f; snapped cell A = '
          '%.0f m^2.' % (k, field[k, 0], field[k, 1], ah[pick]))

    s = fd[p] - fd[p[-1]]                      # distance upstream of the lower end
    ic = 1.0 / (area[p] / hs.A_0) ** hs.M_OVER_N
    ih = a[p] / lc
    iD = 1.0 / (1.0 / ic + 1.0 / ih)

    def integrate(i):
        w = (step[p] * i)[:-1]
        return np.r_[np.cumsum(w[::-1])[::-1], 0.0]

    chi, chi_h, chi_D = integrate(ic), integrate(ih), integrate(iD)
    v = a[p] * (area[p] / hs.A_0) ** hs.M_OVER_N
    cross = int(np.flatnonzero(v >= lc)[0]) if (v >= lc).any() else e - 1
    print('Path: %d cells, %.0f m from crest to lower end; crest %.1f m, head '
          '%.1f m, lower end %.1f m (A = %.0f m^2).'
          % (e, s[0], z_n[p[0]], z_n[p[k0]], z_n[p[-1]], area[p[-1]]))
    print('Head %.0f m and cross-over (first cell from the crest with a (A/A_0)^m '
          '>= l_c) %.0f m upstream of the lower end; A at the cross-over %.0f m^2.'
          % (s[k0], s[cross], area[p[cross]]))
    print('\nTotals at the crest: chi = %.1f m; chi_h = %.1f m; chi_D = %.1f m. Share of '
          'chi_D accumulated above the cross-over: %.2f; of the relief: %.2f.'
          % (chi[0], chi_h[0], chi_D[0], 1 - chi_D[cross] / chi_D[0],
             (z_n[p[0]] - z_n[p[cross]]) / (z_n[p[0]] - z_n[p[-1]])))
    print('One line z ~ chi over the whole path (least squares, unweighted)%s:'
          % ('' if ks_known is None else '; the known k_s = U / (K A_0^m) is %.4g and the '
             'known slope against chi_h is k_s = U l_c / D too' % ks_known))
    for name, c in (('chi  ', chi), ('chi_h', chi_h), ('chi_D', chi_D)):
        k1, k0_ = np.polyfit(c, z_n[p], 1)
        print('  %s: slope %.4g, RMS misfit %.2f m' % (name, k1, (z_n[p] - k1 * c - k0_).std()))
    for name, m_ in (('above', slice(0, cross + 1)), ('below', slice(cross, e))):
        print('  %s the cross-over alone:' % name, '; '.join(
            '%s slope %.4g, RMS %.2f m' % ((nm,) + (lambda q: (q[0], (z_n[p][m_] - np.polyval(q, c[m_])).std()))(
                np.polyfit(c[m_], z_n[p][m_], 1))) for nm, c in (('chi', chi), ('chi_h', chi_h), ('chi_D', chi_D))))

    tab = np.column_stack((s, z_n[p], area[p], a[p], ic, ih, iD, chi, chi_h, chi_D))
    hdr = 'x_up_m,z_m,A_d8_m2,a_len_m,integrand_chi,integrand_chi_h,integrand_chi_D,chi_m,chi_h_m,chi_D_m'
    np.savetxt(out + '.csv', tab, delimiter=',', header=hdr, comments='', fmt='%.6g')
    print('\nEvery %g m (x upstream of the lower end [m]; z [m]; A [m^2]; a [m]; the three '
          'integrands [-]; chi, chi_h, chi_D [m]); H = head, X = cross-over:' % EVERY)
    keep = sorted(set(np.searchsorted(-s, -np.arange(s[0], -1, -EVERY)).clip(0, e - 1).tolist()
                      + [0, k0, cross, e - 1]))
    for i in keep:
        print('%6.1f %7.2f %8.0f %8.1f  %9.4f %9.4f %9.4f  %8.2f %9.2f %8.2f %s'
              % (tuple(tab[i]) + (('H' if i == k0 else '') + ('X' if i == cross else ''),)))

    fig, ax = plt.subplots(2, 3, figsize=(13, 7.5))
    col = {'chi': '#1f6fb4', 'chi_h': '#c2571a', 'chi_D': '#222222'}
    lab = {'chi': r'channel $\chi$', 'chi_h': r'hillslope $\chi_h$', 'chi_D': r'channel–hillslope $\chi_D$'}

    def marks(axis, xs):
        axis.axvline(xs[k0], color='0.5', lw=0.8, ls='--')
        axis.axvline(xs[cross], color='0.5', lw=0.8, ls=':')

    ax[0, 0].plot(s, z_n[p], 'k')
    ax[0, 0].set(xlabel='Distance upstream of the lower end [m]', ylabel='Elevation [m]',
                 title='Long profile')
    marks(ax[0, 0], s)
    ax[0, 0].text(s[k0], z_n[p].min(), ' head', rotation=90, va='bottom', fontsize=8)
    ax[0, 0].text(s[cross], z_n[p].min(), ' cross-over', rotation=90, va='bottom', fontsize=8)
    ax[0, 1].plot(s, area[p], color='#1f6fb4', label=r'$A$ (D8) [m$^2$]')
    ax[0, 1].plot(s, a[p], color='#c2571a', label=r'$a$ (traced lines) [m]')
    ax[0, 1].set(yscale='log', xlabel='Distance upstream of the lower end [m]', title='Inputs')
    ax[0, 1].legend(fontsize=8)
    marks(ax[0, 1], s)
    for nm, i in (('chi', ic), ('chi_h', ih), ('chi_D', iD)):
        ax[0, 2].plot(s, i, color=col[nm], lw=2.5 if nm == 'chi_D' else 1.3, label=lab[nm])
    ax[0, 2].set(yscale='log', xlabel='Distance upstream of the lower end [m]',
                 ylabel='Integrand [-]', title='Integrands')
    ax[0, 2].legend(fontsize=8)
    marks(ax[0, 2], s)
    for j, (nm, c) in enumerate((('chi', chi), ('chi_h', chi_h), ('chi_D', chi_D))):
        ax[1, j].plot(c, z_n[p], color=col[nm], lw=2)
        q = np.polyfit(c, z_n[p], 1)
        ax[1, j].plot(c, np.polyval(q, c), color='0.6', lw=0.8)
        ax[1, j].plot(c[[k0, cross]], z_n[p][[k0, cross]], 'o', mfc='w', mec='k', ms=6)
        ax[1, j].annotate('head', (c[k0], z_n[p[k0]]), fontsize=8,
                          xytext=(6, -10), textcoords='offset points')
        ax[1, j].annotate('cross-over', (c[cross], z_n[p[cross]]), fontsize=8,
                          xytext=(6, 4), textcoords='offset points')
        ax[1, j].set(xlabel=lab[nm] + ' [m]', ylabel='Elevation [m]',
                     title='RMS about one line: %.2f m' % (z_n[p] - np.polyval(q, c)).std())
    fig.suptitle('One drainage at %s: head %d, $l_c$ = %g m, rasters %s'
                 % (site, k, lc, os.path.basename(os.path.normpath(rasters))), fontsize=10)
    fig.tight_layout()
    fig.savefig(out + '.png', dpi=150)

    # each chi against elevation over its own part alone: the channel (head to lower
    # end; Perron and Royden, 2013) and the hillslope (crest to head)
    fig, ax = plt.subplots(1, 2, figsize=(10.4, 4.4))
    parts = (('channel', 'head to lower end', 'chi', chi, slice(k0, e), e - 1),
             ('hillslope', 'crest to head', 'chi_h', chi_h, slice(0, k0 + 1), k0))
    for axis, (part, span, nm, c, sl, base) in zip(ax, parts):
        cz, cc = z_n[p][sl], c[sl] - c[base]
        q = np.polyfit(cc, cz, 1)
        rms = (cz - np.polyval(q, cc)).std()
        print('%sThe %s alone, %s (%d cells, %.0f m along the path, A %.0f to %.0f m^2): '
              'one line z ~ %s, %s measured from the lower cell of the part: slope %.4g%s, '
              'intercept %.2f m (that cell %.2f m), RMS misfit %.2f m, R^2 %.4f.'
              % ('\n' if part == 'channel' else '', part, span, cz.size, s[sl][0] - s[sl][-1],
                 area[p][sl][0], area[p][sl][-1], nm, nm, q[0],
                 '' if ks_known is None else ' (known k_s %.4g)' % ks_known,
                 q[1], z_n[p[base]], rms, np.corrcoef(cc, cz)[0, 1]**2))
        axis.plot(cc, cz, 'o', ms=3, color=col[nm], label='%s cells, %s' % (part, span))
        axis.plot(cc, np.polyval(q, cc), color='k', lw=1,
                  label='least squares: slope %.4g, RMS %.2f m' % (q[0], rms))
        if ks_known is not None:
            axis.plot(cc, z_n[p[base]] + ks_known * cc, color='0.5', lw=1, ls='--',
                      label='known $k_s$ = %.4g, from the lower cell' % ks_known)
        axis.set(xlabel=lab[nm] + ' above the lower cell of the part [m]',
                 ylabel='Elevation [m]', title='The %s alone' % part)
        axis.legend(fontsize=8)
    fig.suptitle('%s: head %d; $A_0$ = %g m$^2$, $m/n$ = %g, $l_c$ = %g m'
                 % (site, k, hs.A_0, hs.M_OVER_N, lc), fontsize=10)
    fig.tight_layout()
    fig.savefig(out + '_parts.png', dpi=150)
    # what the one line z ~ chi_D over the whole path leaves
    q = np.polyfit(chi_D, z_n[p], 1)
    res = z_n[p] - np.polyval(q, chi_D)
    print('Residual of the one line z ~ chi_D over the whole path (slope %.4g%s; elevation '
          'minus the line) [m]: min %+.2f at %.0f m upstream of the lower end, max %+.2f at '
          '%.0f m; RMS %.2f; crest to head: mean %+.2f, RMS %.2f; head to lower end: mean '
          '%+.2f, RMS %.2f.'
          % (q[0], '' if ks_known is None else ', known k_s %.4g' % ks_known, res.min(),
             s[res.argmin()], res.max(), s[res.argmax()], np.sqrt((res**2).mean()),
             res[:k0 + 1].mean(), np.sqrt((res[:k0 + 1]**2).mean()),
             res[k0:].mean(), np.sqrt((res[k0:]**2).mean())))
    fig, ax = plt.subplots(1, 2, figsize=(10.4, 4.2), sharey=True)
    for axis, xs, xl in ((ax[0], s, 'Distance upstream of the lower end [m]'),
                         (ax[1], chi_D, lab['chi_D'] + ' [m]')):
        axis.axhline(0, color='0.6', lw=0.8)
        axis.plot(xs[k0:], res[k0:], color=col['chi'], lw=2, label='head to lower end')
        axis.plot(xs[:k0 + 1], res[:k0 + 1], color=col['chi_h'], lw=2, label='crest to head')
        axis.plot(xs[[k0, cross]], res[[k0, cross]], 'o', mfc='w', mec='k', ms=6)
        axis.annotate('head', (xs[k0], res[k0]), fontsize=8, xytext=(4, -12),
                      textcoords='offset points')
        axis.annotate('cross-over', (xs[cross], res[cross]), fontsize=8, xytext=(4, 6),
                      textcoords='offset points')
        axis.set(xlabel=xl)
    ax[0].set(ylabel=r'Elevation minus the one line in $\chi_D$ [m]')
    ax[0].legend(fontsize=8)
    fig.suptitle('%s: head %d; residual of one line $z$ ~ $\\chi_D$ over the whole path '
                 '(slope %.4g, $l_c$ = %g m)' % (site, k, q[0], lc), fontsize=10)
    fig.tight_layout()
    fig.savefig(out + '_residual.png', dpi=150)
    ret = dict(k=k, s=s, z=z_n[p], A=area[p], a=a[p], chi=chi, chi_h=chi_h, chi_D=chi_D,
               k0=k0, cross=cross, lc=lc, site=site)
    print('\nAll cells: %s.csv; figures: %s.png, %s_parts.png, %s_residual.png' % (out, out, out, out))

    return ret

if __name__ == '__main__':
    print(__doc__)
    main(*sys.argv[1:6], **({'quantile': float(sys.argv[6])} if len(sys.argv) > 6 else {}))
