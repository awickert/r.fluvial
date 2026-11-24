"""One limiting gradient S_c and one length lam per height band against the
Ames limestone, and the hillslope chi that follows. (Andy, 24 November 2026:
"Fit one per band, yes. Try that.")

The rule is that of chi_roering.py: G = S_c R(a / lam),
R(x) = (sqrt(1 + x^2) - 1) / x. Cells, height h against the Ames plane, the
bands of BAND and the bins of a are those of caprock_hillslope.py (convex
cells on the hillslope side of the 50/50 line of LC, a >= A_MIN, >= EDGE from
the edge). Four rules are fitted to the table of MEDIAN gradient by band and
a bin (cells of the table with >= N_MIN DEM cells; least squares in log G,
each cell of the table counted once):
    linear, one U/D            G = (U/D) a
    linear, U/D per band
    Roering, one S_c and lam   lam searched over LAM_GRID
    Roering, S_c and lam per band
Printed: each rule's parameters; its RMS misfit to the table [log10 G]; and,
per band, the check nothing was fitted to: the rule's crest curvature
(U/D, or S_c / (2 lam)) over the band's median -lap z.

Then the hillslope chi with NOTHING fitted to the path: for each field head
with a full path (as chi_roering.py), from the head up to the crest,
    z_pred - z_head = sum of dx * G_rule(h, a)
with each step taking its upstream cell. Printed per rule: predicted over
observed relief (crest minus head), and the RMS of z_pred - z along the
hillslope. Paths with a cell in a band that has no fit are left out of every
rule and counted.

Choices (Claude's; proposals): those of caprock_hillslope.py; LAM_GRID; a
band is fitted if it has >= 3 cells of the table.

    python3 dev/flowline_heads/chi_roering_bands.py RASTERS DEM AMES HEADS LC OUT
"""
import os
import sys

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from osgeo import gdal  # noqa: E402
from scipy import ndimage  # noqa: E402
from scipy.spatial import cKDTree  # noqa: E402

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
import caprock_elevation as ce  # noqa: E402
import caprock_hillslope as ch  # noqa: E402
import head_profiles as hp  # noqa: E402
import hillslope_channel_split as hs  # noqa: E402
from chi_roering import R  # noqa: E402
from rivernetworkx import dreich  # noqa: E402

gdal.UseExceptions()
LAM_GRID = np.logspace(0, 4, 81)   # m
RULES = ('linear, one U/D', 'linear, U/D per band', 'Roering, one S_c and lam',
         'Roering, S_c and lam per band')
COLORS = ('#c2571a', '#e0a070', '#7a3fa0', '#1f6fb4')


def fit_linear(ca, g):
    return np.exp(np.mean(np.log(g) - np.log(ca)))


def fit_roering(ca, g):
    """S_c and lam: least squares in log G over LAM_GRID."""
    lr = np.log(R(ca[None, :] / LAM_GRID[:, None]))
    ls = np.mean(np.log(g)[None, :] - lr, axis=1)
    j = int(np.argmin(((np.log(g)[None, :] - lr - ls[:, None])**2).sum(axis=1)))
    return np.exp(ls[j]), LAM_GRID[j]


def main(rasters, dem_path, ames_path, heads_path, lc, out):
    lc = float(lc)
    gt = gdal.Open(dem_path).GetGeoTransform()
    dx = gt[1]
    d = np.load(os.path.join(rasters, 'rasters.npz'))
    filled = d['filled']
    z = filled.astype(float)
    A = d['a_d8'].astype(float)
    a = np.maximum(d['a_len'].astype(float), dx * dx) / dx
    nr, nc = z.shape
    gy, gx = np.gradient(z, dx)
    G = np.hypot(gx, gy)
    lap = ndimage.laplace(z) / dx**2
    pts = ce.ames_points(ames_path)
    ins = ((pts[:, 0] > gt[0]) & (pts[:, 0] < gt[0] + nc * dx)
           & (pts[:, 1] < gt[3]) & (pts[:, 1] > gt[3] - nr * dx))
    pts = pts[ins]
    za = z[((gt[3] - pts[:, 1]) / dx).astype(int), ((pts[:, 0] - gt[0]) / dx).astype(int)]
    x0, y0 = pts.mean(axis=0)
    c = np.linalg.lstsq(np.column_stack((np.ones(len(pts)), pts[:, 0] - x0, pts[:, 1] - y0)),
                        za, rcond=None)[0]
    ii, jj = np.indices(z.shape)
    h = z - (c[0] + c[1] * (gt[0] + (jj + 0.5) * dx - x0) + c[2] * (gt[3] - (ii + 0.5) * dx - y0))
    use = ((lap < 0) & (a * (A / hs.A_0) ** hs.M_OVER_N < lc) & (a >= ch.A_MIN)
           & (jj * dx > ch.EDGE) & (jj * dx < nc * dx - ch.EDGE)
           & (ii * dx > ch.EDGE) & (ii * dx < nr * dx - ch.EDGE))
    a_, G_, L_, h_ = a[use], G[use], -lap[use], h[use]
    ea = ch.A_MIN * 2.0 ** np.arange(0, 8)
    ia = np.clip(np.digitize(a_, ea) - 1, 0, len(ea) - 2)
    h0 = np.floor(h.min() / ch.BAND) * ch.BAND
    eh = np.arange(h0, h.max() + ch.BAND, ch.BAND)
    ih = np.digitize(h_, eh) - 1
    ca = np.sqrt(ea[:-1] * ea[1:])
    nb = len(eh) - 1
    med = np.full((nb, len(ca)), np.nan)
    curv = np.full(nb, np.nan)
    for b in range(nb):
        for k in range(len(ca)):
            m = (ih == b) & (ia == k)
            if m.sum() >= ch.N_MIN:
                med[b, k] = np.median(G_[m])
        if (ih == b).sum() >= ch.N_MIN:
            curv[b] = np.median(L_[ih == b])
    ok = np.isfinite(med)
    fitted = ok.sum(axis=1) >= 3
    print('RASTERS %s; l_c = %g m. Cells used: %d. Height bands of %g m with a fit (>= 3 '
          'cells of the table): %d, from %+.0f to %+.0f m; cells of the table in them: %d.'
          % (rasters, lc, use.sum(), ch.BAND, fitted.sum(), eh[fitted.argmax()],
             eh[nb - fitted[::-1].argmax()], ok[fitted].sum()))
    okf = ok & fitted[:, None]
    bb, kk = np.nonzero(okf)
    # the four rules: par[rule] = (S_c or U/D per band, lam per band)
    ud1 = fit_linear(ca[kk], med[bb, kk])
    sc1, lam1 = fit_roering(ca[kk], med[bb, kk])
    par = {RULES[0]: (np.full(nb, ud1), None), RULES[1]: (np.full(nb, np.nan), None),
           RULES[2]: (np.full(nb, sc1), np.full(nb, lam1)),
           RULES[3]: (np.full(nb, np.nan), np.full(nb, np.nan))}
    for b in np.flatnonzero(fitted):
        par[RULES[1]][0][b] = fit_linear(ca[ok[b]], med[b, ok[b]])
        par[RULES[3]][0][b], par[RULES[3]][1][b] = fit_roering(ca[ok[b]], med[b, ok[b]])

    def grad(rule, band, av):
        s, lam = par[rule]
        return s[band] * av if lam is None else s[band] * R(av / lam[band])

    print('\nOne U/D: %.5f 1/m. One S_c and lam: S_c %.3f, lam %.3g m (U/D = S_c / (2 lam) '
          '= %.5f 1/m).' % (ud1, sc1, lam1, sc1 / (2 * lam1)))
    print('RMS misfit to the table [log10 G]: ' + '; '.join(
        '%s %.3f' % (rule, np.sqrt(np.mean((np.log10(med[bb, kk]) - np.log10(grad(rule, bb, ca[kk])))**2)))
        for rule in RULES))
    print('\nPer band. Columns: h [m]; cells; median -lap z [1/m]; linear U/D [1/m] and its '
          'ratio to -lap z; Roering S_c, lam [m], S_c / (2 lam) [1/m] and its ratio to '
          '-lap z; RMS misfit to the band\'s row of the table [log10 G], linear and Roering.')
    for b in np.flatnonzero(fitted):
        ud, (sc, lam) = par[RULES[1]][0][b], (par[RULES[3]][0][b], par[RULES[3]][1][b])
        r_ = [np.sqrt(np.mean((np.log10(med[b, ok[b]]) - np.log10(grad(rule, b, ca[ok[b]])))**2))
              for rule in (RULES[1], RULES[3])]
        print('%+4.0f%+4.0f %8d %8.4f   %8.5f %5.2f   %5.3f %7.3g %8.5f %5.2f   %.3f %.3f'
              % (eh[b], eh[b + 1], (ih == b).sum(), curv[b], ud, ud / curv[b], sc, lam,
                 sc / (2 * lam), sc / (2 * lam) / curv[b], r_[0], r_[1]))
    edge = (par[RULES[3]][1] == LAM_GRID[0]) | (par[RULES[3]][1] == LAM_GRID[-1])
    print('bands with lam at an end of its grid (%g or %g m): %d'
          % (LAM_GRID[0], LAM_GRID[-1], (edge & fitted).sum()))

    # ---- the hillslope chi along the field-head paths, nothing fitted to a path
    fi = dreich.build_flowinfo(filled, cellsize=dx)
    dreich.contributing_area(fi)
    row_of, col_of = fi['row_of'], fi['col_of']
    area = fi['ncontrib'] * dx * dx
    z_n, a_n = z[row_of, col_of], a[row_of, col_of]
    band_n = np.clip(((h[row_of, col_of] - h0) // ch.BAND).astype(int), 0, nb - 1)
    x = gt[0] + (col_of + 0.5) * dx
    y = gt[3] - (row_of + 0.5) * dx
    step = np.where(fi['flc'] == 2, np.sqrt(2.0) * dx, dx)
    field = np.loadtxt(heads_path, delimiter=',', skiprows=1)
    tree = cKDTree(np.column_stack((x, y)))
    a_stop = int(hp.A_STOP / dx**2)
    res = {rule: [] for rule in RULES}
    left_out = 0
    for fx, fy in field:
        near = np.array(tree.query_ball_point((fx, fy), hp.SNAP_DISTS[0]))
        path, _ = hp.main_stem(fi, near[np.argmax(area[near])], a_stop)
        hd = path[np.argmin(np.hypot(x[path] - fx, y[path] - fy))]
        path, k0 = hp.main_stem(fi, hd, a_stop)
        p = path[:k0 + 1]
        if area[path].max() < hs.A_ENDS[-1] or k0 < 2:
            continue
        if not fitted[band_n[p]].all():
            left_out += 1
            continue
        for rule in RULES:
            w = (step[p] * grad(rule, band_n[p], a_n[p]))[:-1]
            zp = z_n[p[-1]] + np.r_[np.cumsum(w[::-1])[::-1], 0.0]
            res[rule].append(((zp[0] - z_n[p[-1]]) / (z_n[p[0]] - z_n[p[-1]]),
                              np.sqrt(np.mean((zp - z_n[p])**2)), z_n[p[0]] - z_n[p[-1]],
                              zp[0] - z_n[p[-1]]))
    n = len(res[RULES[0]])
    print('\nHillslope chi from the head up to the crest, nothing fitted to the path: %d '
          'field-head paths (%d more left out: a cell in a band without a fit). Observed '
          'relief crest minus head [m]: 25th %.1f, median %.1f, 75th %.1f.'
          % ((n, left_out) + tuple(np.percentile(np.array(res[RULES[0]])[:, 2], [25, 50, 75]))))
    print('Columns: rule; predicted over observed relief, 25th, median, 75th; share of paths '
          'within a factor 1.5; RMS of z_pred - z along the hillslope [m], 25th, median, 75th.')
    for rule in RULES:
        t = np.array(res[rule])
        print('  %-30s %5.2f %5.2f %5.2f   %.2f   %5.2f %5.2f %5.2f'
              % ((rule,) + tuple(np.percentile(t[:, 0], [25, 50, 75]))
                 + (np.mean((t[:, 0] > 1 / 1.5) & (t[:, 0] < 1.5)),)
                 + tuple(np.percentile(t[:, 1], [25, 50, 75]))))

    fig, ax = plt.subplots(2, 2, figsize=(11.5, 9))
    cm = plt.get_cmap('viridis')
    fb = np.flatnonzero(fitted)
    xx = np.logspace(np.log10(ea[0]), np.log10(ea[-1]), 100)
    for i, b in enumerate(fb):
        col = cm(i / max(len(fb) - 1, 1))
        ax[0, 0].plot(ca, med[b], 'o', ms=4, color=col, label='%+.0f to %+.0f m' % (eh[b], eh[b + 1]))
        ax[0, 0].plot(xx, grad(RULES[3], b, xx), '-', lw=1, color=col)
    ax[0, 0].plot(xx, grad(RULES[0], 0, xx), '--', color='0.5', lw=1, label='linear, one U/D')
    ax[0, 0].set(xscale='log', yscale='log', ylim=(0.02, 1.0), xlabel='Specific catchment area $a$ [m]',
                 ylabel='Median gradient', title='Table (points) and Roering rule per band (lines)')
    ax[0, 0].legend(fontsize=7, ncol=2, title='h against the Ames plane', title_fontsize=7)
    hc = 0.5 * (eh[:-1] + eh[1:])
    ax[0, 1].plot(hc[fb], par[RULES[3]][0][fb], '-o', color=COLORS[3])
    ax[0, 1].axhline(sc1, color=COLORS[2], lw=1, ls='--')
    ax[0, 1].axvline(0, color='0.6', lw=0.8)
    ax[0, 1].set(xlabel='h: elevation minus Ames plane [m]', ylabel='$S_c$',
                 title='Limiting gradient per band (dashed: one for all)')
    ax[1, 0].plot(hc[fb], par[RULES[3]][1][fb], '-o', color=COLORS[3])
    ax[1, 0].axhline(lam1, color=COLORS[2], lw=1, ls='--')
    ax[1, 0].axvline(0, color='0.6', lw=0.8)
    ax[1, 0].set(yscale='log', xlabel='h: elevation minus Ames plane [m]',
                 ylabel=r'$\lambda$ [m]', title=r'$\lambda$ per band (dashed: one for all)')
    lim = [1, 1]
    for rule, col in zip(RULES, COLORS):
        t = np.array(res[rule])
        ax[1, 1].plot(t[:, 2], t[:, 3], 'o', ms=4, mfc='none', mec=col, label=rule)
        lim = [min(lim[0], t[:, 2:].min()), max(lim[1], t[:, 2:].max())]
    ax[1, 1].plot(lim, lim, color='0.5', lw=0.8)
    ax[1, 1].set(xscale='log', yscale='log', xlabel='Observed relief, crest minus head [m]',
                 ylabel='Predicted relief [m]', title='Hillslope relief, nothing fitted to the path')
    ax[1, 1].legend(fontsize=7)
    fig.suptitle('Mid Bailey Run, 2 m smoothing: hillslope rules fitted per height band', fontsize=11)
    fig.tight_layout()
    fig.savefig(out, dpi=140)
    print('\nFigure: %s' % out)


if __name__ == '__main__':
    print(__doc__)
    main(*sys.argv[1:7])
