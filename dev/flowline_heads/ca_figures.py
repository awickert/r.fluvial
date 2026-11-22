"""Figures for ca_heads_profiles.py and ca_transition.py. Nothing is computed
here that those two did not write, but the hillshade and the scatter of
cells; every marker is read from their files.

Inputs: OUT (heads.csv, profiles.npz, transition.csv, slope_area_stack_*.csv,
arch_*.npy, astar_*.csv and, with field heads, field_heads_*.csv); SHADE, a
DEM on the same grid for the hillshade (light from the northwest at 45
degrees, as the other maps here); FIELD, the field heads, or `-`; CONTROL
(optional), the OUT of a second landscape whose stacked medians are drawn
on the slope-area figure for comparison.

Figures written to OUT:
  heads_map.png        every head over the hillshade, by class (tip8 = 0;
                       tip8 = 1 outside the proposed set; proposed), and the
                       field heads; the whole DEM and the window ZOOM (the
                       middle third of the DEM each way).
  profiles_examples.png  N_EX long profiles of the proposed set, crest to
                       last cell: with FIELD, the LONGEST profile of the
                       first N_EX field heads on a reach, in the order of the
                       field-head file (no choosing); without, N_EX drawn at
                       random (seed 0) from the proposed profiles that have a
                       two-line split. Marked: the 50/50 head (0 on the
                       distance axis), the field head, the two-line split in
                       chi_D, the first cell with A >= A*.
  slope_area_stack.png slope_w10 against D8 area over the reach cells (each
                       once): the cells, the binned median and quartiles of
                       both sets, theta = M_OVER_N for reference, the A* of
                       each set, the D8 areas at the snapped field heads;
                       below it the binned median k_sn.
  chi_elevation.png    elevation above the last cell against chi_D for N_CHI
                       proposed profiles (random, seed 0, among those with a
                       split), reach only, and the ARCH (median residual of
                       one line, by position) for both sets and both chi.

    python3 dev/flowline_heads/ca_figures.py OUT SHADE FIELD [CONTROL]
"""
import os
import re
import sys

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib.colors import LightSource  # noqa: E402
from osgeo import gdal  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.dirname(os.path.dirname(HERE)))
import hillslope_channel_split as hs  # noqa: E402

gdal.UseExceptions()
N_EX, N_CHI = 12, 60
C_FIELD, C_HEAD, C_SPLIT, C_STAR = '#1f6fd0', '#e6007e', '#e8590c', '#2b8a3e'


def astar_of(out, name):
    hdr = open(os.path.join(out, 'astar_%s.csv' % name)).readline()
    return float(re.search(r'Astar_(\d+)', hdr).group(1))


def main(out, shade_path, field_path, control=None):
    p = np.load(os.path.join(out, 'profiles.npz'))
    h = np.genfromtxt(os.path.join(out, 'heads.csv'), delimiter=',', names=True)
    t = np.genfromtxt(os.path.join(out, 'transition.csv'), delimiter=',', names=True)
    start, kh, gt = p['start'], p['k_head'], p['gt']
    nr, nc = p['shape']
    dx = float(p['dx'])
    field = None if field_path == '-' else np.loadtxt(field_path, delimiter=',', skiprows=1)
    prop = (h['tip8'] == 1) & (h['stays3'] == 1)
    ext = (gt[0], gt[0] + nc * dx, gt[3] - nr * dx, gt[3])

    # ---- map
    z = gdal.Open(shade_path).ReadAsArray().astype(float)
    shade = LightSource(315, 45).hillshade(z, vert_exag=2, dx=dx, dy=dx)
    zoom = (ext[0] + nc * dx / 3, ext[0] + 2 * nc * dx / 3,
            ext[2] + nr * dx / 3, ext[2] + 2 * nr * dx / 3)
    fig, axs = plt.subplots(1, 2, figsize=(20, 13))
    for ax, win, s in ((axs[0], ext, 1.5), (axs[1], zoom, 9)):
        ax.imshow(shade, cmap='gray', extent=ext, vmin=0.1, vmax=1.0)
        for m, c, lab in (((h['tip8'] == 0), '#f2c94c', 'head, tip8 = 0 (%d)'),
                          ((h['tip8'] == 1) & ~prop, C_SPLIT,
                           'head, tip8 = 1, not in the proposed set (%d)'),
                          (prop, C_HEAD, 'head, proposed set: tip8 = 1 and stays3 = 1 (%d)')):
            ax.scatter(h['x'][m], h['y'][m], s=s, c=c, linewidths=0, label=lab % m.sum())
        if field is not None:
            ax.scatter(field[:, 0], field[:, 1], s=s * 22, facecolors='none',
                       edgecolors=C_FIELD, linewidths=1.2,
                       label='field head (%d)' % len(field))
        ax.set_xlim(win[0], win[1])
        ax.set_ylim(win[2], win[3])
        ax.set_xlabel('easting [m]')
        ax.set_ylabel('northing [m]')
    x0, x1, y0, y1 = zoom
    axs[0].plot([x0, x1, x1, x0, x0], [y0, y0, y1, y1, y0], color='k', lw=1)
    axs[0].set_title('every head of the 50/50 line (%d)' % len(h))
    axs[1].set_title('the outlined window')
    hd, lab = axs[1].get_legend_handles_labels()
    fig.legend(hd, lab, loc='lower center', ncols=4, frameon=False, fontsize=11,
               markerscale=1.5)
    fig.tight_layout(rect=(0, 0.04, 1, 0.98))
    fig.savefig(os.path.join(out, 'heads_map.png'), dpi=110)
    plt.close(fig)

    # ---- example profiles
    a_star = {n: astar_of(out, n) for n in ('all', 'proposed')}
    rng = np.random.default_rng(0)
    with_split = np.flatnonzero(prop & np.isfinite(t['chiD_split_d']))
    if field is not None:
        fr = np.genfromtxt(os.path.join(out, 'field_heads_proposed.csv'), delimiter=',',
                           names=True)
        fr = fr[fr['how'] == 1][:N_EX]
        ex = [(int(r['profile_longest']), r['d_longest']) for r in fr]
        note = 'the LONGEST profile of the first %d field heads on a proposed reach' % len(ex)
    else:
        ex = [(int(i), None) for i in rng.choice(with_split, N_EX, replace=False)]
        note = '%d proposed profiles with a split, at random (seed 0)' % len(ex)
    fig, axs = plt.subplots(3, 4, figsize=(22, 13))
    for ax, (i, dfh) in zip(axs.ravel(), ex):
        s = slice(start[i], start[i + 1])
        d, zz, A = p['dist'][s], p['z'][s], p['area'][s]
        ax.plot(d, p['z_raw'][s], color='0.6', lw=0.8, label='RAW DEM')
        ax.plot(d, zz, color='k', lw=1.2, label='pit-filled DEM the heads were found on')
        ax.axvline(0, color=C_HEAD, lw=1.5, label='50/50 head')
        if dfh is not None:
            ax.axvline(dfh, color=C_FIELD, lw=1.5, label='field head')
        sd = t['chiD_split_d'][i]
        if np.isfinite(sd):
            ax.axvline(sd, color=C_SPLIT, lw=1.2, ls='--', label=r'two-line split in $\chi_D$')
        k = np.flatnonzero((d >= 0) & (A >= a_star['proposed']))
        if k.size:
            ax.axvline(d[k[0]], color=C_STAR, lw=1.2, ls=':',
                       label='first cell with A >= A* = %.0f m$^2$' % a_star['proposed'])
        ax.set_title('head %d: A at the head %.0f m$^2$' % (i, h['A_d8'][i]), fontsize=10)
        ax2 = ax.twinx()
        ax2.semilogy(d, A, color='#868e96', lw=0.6, ls='-.')
        ax2.set_ylabel('D8 area [m$^2$] (dash-dot)', fontsize=8)
    for ax in axs[-1]:
        ax.set_xlabel('distance along the path from the 50/50 head [m]')
    for ax in axs[:, 0]:
        ax.set_ylabel('elevation [m]')
    hd, lab = axs[0, 0].get_legend_handles_labels()
    fig.legend(hd, lab, loc='lower center', ncols=6, frameon=False, fontsize=11)
    fig.suptitle('Long profiles, crest to the first cell of A >= 5e4 m$^2$: ' + note)
    fig.tight_layout(rect=(0, 0.04, 1, 0.97))
    fig.savefig(os.path.join(out, 'profiles_examples.png'), dpi=100)
    plt.close(fig)

    # ---- stacked slope-area
    pid = np.repeat(np.arange(len(kh)), np.diff(start))
    pos = np.arange(pid.size)
    reach = pos >= (start[:-1] + kh)[pid]
    _, first = np.unique(p['node'][reach], return_index=True)
    cells = pos[reach][first]
    A, S = p['area'][cells], p['slope_w10'][cells]
    fig, (ax, axk) = plt.subplots(2, 1, figsize=(11, 12), sharex=True,
                                  gridspec_kw={'height_ratios': (3, 1.3)})
    ax.loglog(A, S, '.', color='0.75', ms=1.5, alpha=0.4, rasterized=True,
              label='reach cells of all heads, each once (%d)' % cells.size)
    for name, c in (('all', 'k'), ('proposed', C_HEAD)):
        r = np.loadtxt(os.path.join(out, 'slope_area_stack_%s.csv' % name), delimiter=',',
                       skiprows=1)
        ax.fill_between(r[:, 3], r[:, 4], r[:, 6], color=c, alpha=0.12)
        ax.plot(r[:, 3], r[:, 5], 'o-', color=c, ms=4,
                label='%s set: binned median, quartiles shaded' % name)
        ax.axvline(a_star[name], color=c, ls=':', lw=1.2,
                   label='%s set: A* of the stack break, %.0f m$^2$' % (name, a_star[name]))
        axk.plot(r[:, 3], r[:, 7], 'o-', color=c, ms=4, label='%s set' % name)
    if control:
        for name, c in (('all', C_STAR),):
            r = np.loadtxt(os.path.join(control, 'slope_area_stack_%s.csv' % name),
                           delimiter=',', skiprows=1)
            ax.plot(r[:, 3], r[:, 5], 's--', color=c, ms=4,
                    label='control landscape (stream power and diffusion only), all set: '
                          'binned median')
            axk.plot(r[:, 3], r[:, 7], 's--', color=c, ms=4, label='control, all set')
    aa = np.array([1e3, 5e4])
    ax.plot(aa, 0.6 * (aa / 1e3) ** -hs.M_OVER_N, color='#1c7ed6', lw=1,
            label=r'reference: $\theta$ = %g (any height)' % hs.M_OVER_N)
    if field is not None:
        fa = np.genfromtxt(os.path.join(out, 'field_heads_all.csv'), delimiter=',', names=True)
        fa = fa[fa['how'] == 1]
        ax.plot(fa['A_field'], np.full(len(fa), 1.5e-3), '|', color=C_FIELD, ms=14,
                label='D8 area at the field heads on a reach (%d)' % len(fa))
    ax.axvline(5e4, color='0.4', lw=0.8)
    ax.text(5.3e4, 0.6, 'A_STOP: beyond it, last cells only', fontsize=8, color='0.3')
    ax.set_ylim(1e-3, 1.5)
    ax.set_ylabel('slope over 10 m down the D8 path')
    ax.legend(fontsize=8, loc='lower left')
    axk.set_xscale('log')
    axk.set_xlabel('D8 drainage area [m$^2$]')
    axk.set_ylabel(r'median $k_{sn}$ = slope (A / A$_0$)$^m$')
    axk.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(os.path.join(out, 'slope_area_stack.png'), dpi=120)
    plt.close(fig)

    # ---- chi-elevation
    fig, axs = plt.subplots(1, 2, figsize=(18, 8))
    pick = rng.choice(with_split, min(N_CHI, with_split.size), replace=False)
    cm = plt.get_cmap('viridis')
    for n, i in enumerate(pick):
        s = slice(start[i] + kh[i], start[i + 1])
        c = cm(n / max(1, len(pick) - 1))
        axs[0].plot(p['chi_D'][s], p['z'][s] - p['z'][start[i + 1] - 1], color=c, lw=0.7)
        axs[0].plot(p['chi_D'][s][0], p['z'][s][0] - p['z'][start[i + 1] - 1], 'o', color=c, ms=3)
    axs[0].set_xlabel(r'$\chi_D$ from the last cell [m]')
    axs[0].set_ylabel('elevation above the last cell [m]')
    axs[0].set_title('%d proposed profiles with a split, at random (seed 0): reach only; dot: '
                     'the 50/50 head' % len(pick), fontsize=10)
    xi = (np.arange(10) + 0.5) / 10
    for name, ls in (('all', '-'), ('proposed', '--')):
        arch = np.load(os.path.join(out, 'arch_%s.npy' % name))
        for c, (lab, col) in enumerate(((r'$\chi$', 'k'), (r'$\chi_D$', C_HEAD))):
            ok = np.isfinite(arch[:, c, :]).any(axis=1)
            axs[1].plot(xi, np.nanmedian(arch[ok, c, :], axis=0), ls, color=col, marker='o',
                        ms=4, label='%s set, %s (%d profiles)' % (name, lab, ok.sum()))
    axs[1].axhline(0, color='0.5', lw=0.8)
    axs[1].set_xlabel('position in chi along the reach (0: last cell; 1: the 50/50 head)')
    axs[1].set_ylabel('median over profiles of (z - one line) / reach drop')
    axs[1].set_title('ARCH: a straight reach gives zeros', fontsize=10)
    axs[1].legend(fontsize=9)
    fig.tight_layout()
    fig.savefig(os.path.join(out, 'chi_elevation.png'), dpi=110)
    plt.close(fig)
    print('figures: %s/heads_map.png, profiles_examples.png, slope_area_stack.png, '
          'chi_elevation.png' % out)


if __name__ == '__main__':
    main(*sys.argv[1:5])
