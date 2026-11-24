"""A chi integral for hillslopes with a limiting gradient (Roering et al.,
1999), in place of linear diffusion. (Andy, 24 November 2026: "Test an
alternative chi integral with a Roering-like nonlinear diffusion rule.")

The rule: the flux is q = D S / (1 - (S / S_c)^2). At steady state q = U a
(a the specific catchment area), so with x = a / lam,
lam = S_c D / (2 U) [m],
    S = S_c R(x),   R(x) = (sqrt(1 + x^2) - 1) / x.
R -> x / 2 for small x (linear diffusion, S = (U/D) a) and -> 1 for large x
(S = S_c). Then
    hillslope:          z - z_head = S_c * chi_R,
                        chi_R = sum of dx * R(a / lam)                   [m]
one shape parameter, lam, and the slope of the line is S_c: the analogue of
chi_h, to which it reduces as lam -> infinity (slope U/D = S_c / (2 lam)).
With the channel blended in as chi_D does (gradients add harmonically;
k_s = U / (K A_0^m), r = S_c / k_s):
    channel-hillslope:  z - z_end = S_c * chi_RD,
                        chi_RD = sum of dx / [ r (A / A_0)^m + 1 / R(a / lam) ]
two shape parameters, lam and r.

What is done, for every head with a full path (crest to the first cell of
A >= the last of hillslope_channel_split.A_ENDS; heads snapped as
chi_diffusion.py; a = a_len / cell; steps take their upstream cell):
 1. the hillslope alone, crest to head (paths with at least MIN_CELLS cells
    there): one line z ~ chi_h (no shape parameter) against one line
    z ~ chi_R with lam searched over LAM_GRID (the last value, infinity, IS
    chi_h): RMS misfit, the best lam, S_c;
 2. the check nothing was fitted to (and then the reverse: lam set from the
    crest Laplacian, leaving chi_R no free shape parameter): the rule's curvature at the crest,
    U/D = S_c / (2 lam), over minus the crest Laplacian (of the DEM after a
    Gaussian of hillslope_channel_split.SIGMA, as chi_diffusion.py), beside
    the same for the linear fit (slope of z ~ sum of a dx);
 3. the whole path: one line z ~ chi_RD with lam and r searched over
    LAM_GRID (finite values) x R_GRID, against z ~ chi_D with l_c searched
    over chi_diffusion.LC_GRID. chi_RD has one shape parameter more.
The figure shows QUANTILES of head area as chi_three_integrals_few.py.

Choices (Claude's; proposals): LAM_GRID, R_GRID, MIN_CELLS 6.

    python3 dev/flowline_heads/chi_roering.py RASTERS DEM HEADS OUT [SNAP]
"""
import os
import sys

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from osgeo import gdal  # noqa: E402
from scipy.ndimage import gaussian_filter  # noqa: E402
from scipy.spatial import cKDTree  # noqa: E402

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
import chi_diffusion as cd  # noqa: E402
import head_profiles as hp  # noqa: E402
import hillslope_channel_split as hs  # noqa: E402
from rivernetworkx import dreich  # noqa: E402

gdal.UseExceptions()
LAM_GRID = np.r_[np.logspace(0, 4, 41), np.inf]   # m; infinity is linear diffusion
R_GRID = np.logspace(-1.5, 1.5, 25)               # S_c / k_s
MIN_CELLS = 6
QUANTILES = (0.1, 0.25, 0.5, 0.75, 0.9)


def R(x):
    x = np.maximum(x, 1e-9)
    return (np.sqrt(1.0 + x * x) - 1.0) / x


def up_sum(w):
    """Sum of the steps below each cell: w[..., i] is the step from i to i + 1."""
    w = w[..., :-1]
    return np.concatenate((np.cumsum(w[..., ::-1], axis=-1)[..., ::-1],
                           np.zeros(w.shape[:-1] + (1,))), axis=-1)


def line(chi, z):
    """Least-squares line z ~ chi along the last axis: slope and RMS misfit."""
    cm = chi - chi.mean(axis=-1, keepdims=True)
    zc = z - z.mean()
    k = (cm * zc).sum(axis=-1) / (cm * cm).sum(axis=-1)
    return k, np.sqrt(((zc - k[..., None] * cm)**2).mean(axis=-1))


def main(rasters, dem_path, heads_path, out, snap=hp.SNAP_DISTS[0], site='Mid Bailey Run'):
    gt = gdal.Open(dem_path).GetGeoTransform()
    dx = gt[1]
    r = np.load(os.path.join(rasters, 'rasters.npz'))
    filled = r['filled']
    fi = dreich.build_flowinfo(filled, cellsize=dx)
    dreich.contributing_area(fi)
    row_of, col_of = fi['row_of'], fi['col_of']
    area = fi['ncontrib'] * dx * dx
    z_n = filled[row_of, col_of].astype(float)
    a = np.maximum(r['a_len'][row_of, col_of].astype(float), dx * dx) / dx
    zs = gaussian_filter(filled.astype(float), hs.SIGMA / dx)
    g0, g1 = np.gradient(zs, dx)
    lap = (np.gradient(g0, dx, axis=0) + np.gradient(g1, dx, axis=1))[row_of, col_of]
    x = gt[0] + (col_of + 0.5) * dx
    y = gt[3] - (row_of + 0.5) * dx
    step = np.where(fi['flc'] == 2, np.sqrt(2.0) * dx, dx)
    field = np.loadtxt(heads_path, delimiter=',', skiprows=1)
    tree = cKDTree(np.column_stack((x, y)))
    a_stop = int(hp.A_STOP / dx**2)
    paths = []
    for k, (fx, fy) in enumerate(field):
        if snap == 0:
            h = int(tree.query((fx, fy))[1])
        else:
            near = np.array(tree.query_ball_point((fx, fy), snap))
            path, _ = hp.main_stem(fi, near[np.argmax(area[near])], a_stop)
            h = path[np.argmin(np.hypot(x[path] - fx, y[path] - fy))]
        path, k0 = hp.main_stem(fi, h, a_stop)
        if area[path].max() >= hs.A_ENDS[-1]:
            paths.append((k, path[:int(np.argmax(area[path] >= hs.A_ENDS[-1])) + 1], k0))
    print('RASTERS %s; A_0 = %g m^2; m = %g; heads %d, with a full path %d; SNAP %g m.'
          % (rasters, hs.A_0, hs.M_OVER_N, len(field), len(paths), snap))
    q = lambda v: tuple(np.percentile(v, [25, 50, 75]))   # noqa: E731

    rows, keep = [], {}
    for k, p, k0 in paths:
        z, d, ap = z_n[p], step[p], a[p]
        aterm = (area[p] / hs.A_0) ** hs.M_OVER_N
        # 3. the whole path
        sse, ks = cd.fit(z, d, area[p], ap)
        jD = int(np.argmin(sse))
        rmsD = np.sqrt(sse[jD] / len(p))
        Rf = R(ap[None, :] / LAM_GRID[:-1, None])
        chiRD = up_sum(d / (R_GRID[None, :, None] * aterm + 1.0 / Rf[:, None, :]))
        sc2, rms2 = line(chiRD, z)
        j2 = np.unravel_index(int(np.argmin(rms2)), rms2.shape)
        row = [k, area[p[k0]], k0 + 1, np.nan, np.nan, np.nan, np.nan, np.nan, np.nan,
               -lap[p[0]], rmsD, cd.LC_GRID[jD], rms2[j2], LAM_GRID[j2[0]], R_GRID[j2[1]],
               sc2[j2]]
        keep[k] = dict(z=z, k0=k0, chiD=up_sum(d / (aterm + cd.LC_GRID[jD] / ap)),
                       chiRD=chiRD[j2], A=area[p[k0]])
        # 1. the hillslope alone
        if k0 + 1 >= MIN_CELLS:
            hsl = slice(0, k0 + 1)
            Rh = np.where(np.isinf(LAM_GRID[:, None]), ap[None, hsl], R(ap[None, hsl] / LAM_GRID[:, None]))
            chiR = up_sum(d[None, hsl] * Rh)
            sc, rms = line(chiR, z[hsl])
            j = int(np.argmin(rms))
            ud_lin = sc[-1]                                  # slope of z ~ sum of a dx
            ud_roe = sc[j] / (2.0 * LAM_GRID[j]) if np.isfinite(LAM_GRID[j]) else sc[-1]
            # lam set by the crest: S_c(lam) / (2 lam) = minus the crest Laplacian
            if lap[p[0]] < 0:
                jc = int(np.argmin(np.abs(np.log(sc[:-1] / (2.0 * LAM_GRID[:-1]) / -lap[p[0]]))))
                crest = (rms[jc], LAM_GRID[jc], sc[jc])
            else:
                crest = (np.nan, np.nan, np.nan)
            keep[k].update(crest=crest)
            row[3:9] = [rms[-1], rms[j], LAM_GRID[j], sc[j] if np.isfinite(LAM_GRID[j]) else np.nan,
                        ud_lin, ud_roe]
            keep[k].update(chih=chiR[-1], chiR=chiR[j], lam=LAM_GRID[j])
            row += list(crest)
        else:
            row += [np.nan] * 3
        rows.append(row)
    t = np.array(rows)
    hsl = np.isfinite(t[:, 3])
    th = t[hsl]
    fin = np.isfinite(th[:, 5])
    print('\n1. The hillslope alone, crest to head: %d paths with at least %d cells there.'
          % (hsl.sum(), MIN_CELLS))
    print('   RMS misfit [m] of one line, 25th, median, 75th: chi_h (linear) %.2f %.2f %.2f; '
          'chi_R (best lam) %.2f %.2f %.2f; ratio chi_R / chi_h per path %.2f %.2f %.2f'
          % (q(th[:, 3]) + q(th[:, 4]) + q(th[:, 4] / th[:, 3])))
    print('   best lam: infinite (linear diffusion fits best) on %d paths; at the smallest '
          'grid value (%g m) on %d; finite: 25th %.3g, median %.3g, 75th %.3g m'
          % (((~fin).sum(), LAM_GRID[0], (th[:, 5] == LAM_GRID[0]).sum()) + q(th[fin, 5])))
    print('   S_c (slope of the line; paths with finite lam): 25th %.3f, median %.3f, 75th %.3f'
          % q(th[fin, 6]))
    g = th[:, 9] > 0
    print('2. Crest curvature the fit implies over minus the crest Laplacian (%d paths with '
          'a convex crest): linear, U/D = slope of z ~ sum of a dx: 25th %.2f, median %.2f, '
          '75th %.2f; Roering, U/D = S_c / (2 lam): %.2f, %.2f, %.2f'
          % ((g.sum(),) + q(th[g, 7] / th[g, 9]) + q(th[g, 8] / th[g, 9])))
    print('   With lam NOT searched but set by the crest (S_c / (2 lam) = minus the crest '
          'Laplacian, nearest grid value; no free shape parameter, as chi_h): RMS misfit '
          '[m] %.2f %.2f %.2f; ratio to chi_h per path %.2f %.2f %.2f; lam %.3g, %.3g, %.3g '
          'm; S_c %.3f, %.3f, %.3f; paths with lam at an end of the finite grid: %d'
          % (q(th[g, 16]) + q(th[g, 16] / th[g, 3]) + q(th[g, 17]) + q(th[g, 18])
             + (np.sum((th[g, 17] == LAM_GRID[0]) | (th[g, 17] == LAM_GRID[-2])),)))
    print('3. The whole path (%d paths): RMS misfit [m] of one line: chi_D (best l_c) %.2f '
          '%.2f %.2f; chi_RD (best lam and r) %.2f %.2f %.2f; ratio per path %.2f %.2f %.2f'
          % ((len(t),) + q(t[:, 10]) + q(t[:, 12]) + q(t[:, 12] / t[:, 10])))
    print('   chi_RD: lam 25th %.3g, median %.3g, 75th %.3g m; r = S_c / k_s %.3g, %.3g, '
          '%.3g; S_c %.3f, %.3f, %.3f; paths with lam or r at an end of its grid: %d'
          % (q(t[:, 13]) + q(t[:, 14]) + q(t[:, 15])
             + (np.sum((t[:, 13] == LAM_GRID[0]) | (t[:, 13] == LAM_GRID[-2])
                       | (t[:, 14] == R_GRID[0]) | (t[:, 14] == R_GRID[-1])),)))
    np.savetxt(out + '.csv', t, delimiter=',', comments='', fmt='%.6g', header=(
        'head,A_head_m2,hillslope_cells,rms_chi_h_m,rms_chi_R_m,lam_m,S_c,UD_linear_per_m,'
        'UD_roering_per_m,crest_minus_laplacian_per_m,rms_chi_D_m,l_c_m,rms_chi_RD_m,'
        'lam_RD_m,r_RD,S_c_RD,rms_chi_R_crest_m,lam_crest_m,S_c_crest'))

    ids = th[:, 0].astype(int)
    pick = [ids[int(np.argmin(np.abs(np.log(th[:, 1] / np.quantile(th[:, 1], qq)))))]
            for qq in QUANTILES]
    fig, axs = plt.subplots(len(pick), 4, figsize=(15, 3.2 * len(pick)), squeeze=False)
    for k, ax in zip(pick, axs):
        d_ = keep[k]
        k0, z = d_['k0'], d_['z']
        for axis, c, zz, col, lab in (
                (ax[0], d_['chih'], z[:k0 + 1], '#c2571a', r'$\sum a\,dx$ (linear), crest to head [m$^2$]'),
                (ax[1], d_['chiR'], z[:k0 + 1], '#7a3fa0',
                 r'$\chi_R$, $\lambda$ = %.3g m, crest to head [m]' % d_['lam']),
                (ax[2], d_['chiD'], z, '#222222', r'$\chi_D$ (best $l_c$), whole path [m]'),
                (ax[3], d_['chiRD'], z, '#7a3fa0', r'$\chi_{RD}$ (best $\lambda$, $r$), whole path [m]')):
            fit = np.polyfit(c, zz, 1)
            axis.plot(c, zz, 'o', ms=2.5, color=col)
            axis.plot(c, np.polyval(fit, c), color='0.5', lw=1)
            if zz.size == z.size:
                axis.plot(c[k0], zz[k0], 'o', mfc='w', mec='k', ms=6)
            axis.set(xlabel=lab, title='RMS %.2f m' % (zz - np.polyval(fit, c)).std())
            axis.title.set_fontsize(9)
        ax[0].set(ylabel='Elevation [m]\nhead %d, A = %.0f m$^2$' % (k, d_['A']))
    fig.suptitle('%s: linear against Roering-type hillslope chi; rasters %s'
                 % (site, os.path.basename(os.path.normpath(rasters))), fontsize=11)
    fig.tight_layout()
    fig.savefig(out + '.png', dpi=130)
    print('\nPer path: %s.csv; figure: %s.png' % (out, out))


if __name__ == '__main__':
    print(__doc__)
    main(*sys.argv[1:5], *[float(v) for v in sys.argv[5:6]])
