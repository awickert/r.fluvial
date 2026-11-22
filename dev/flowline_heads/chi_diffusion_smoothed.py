"""chi with diffusion (chi_diffusion.py, unchanged) on a DEM smoothed at each
of several lengths. (Andy, 22 November 2026.)

Inputs: SMOOTHED, the output directory of zero_curvature_heads.py
(dem_sigma<SIGMA>m.tif); HEADS, the field heads; RASTERS0, the rasters
directory of the DEM itself (SIGMA 0).

For each SIGMA in zero_curvature_heads.SIGMAS: the rasters of the smoothed
DEM are SMOOTHED/sigma<SIGMA>m/rasters.npz. If flowline_convergence.py has
been run into that directory (filled, a_d8, a_len, a_line, a_lost .npy; a is from a_len) they are
packed from it and chi_diffusion.py runs with a from D8 and from the traced
lines; if not, the smoothed DEM is pit-filled here (rivernetworkx.dreich.fill,
as flowline_convergence.py) and it runs with a from D8 only. chi_diffusion.py's
whole output goes to SMOOTHED/sigma<SIGMA>m/chi_diffusion.txt; a table of
the lines read back from those files is printed here (nothing recomputed).

Then, per SIGMA, the map of the share of chi_D's integrand that is stream
power's, F = v / (v + l_c), v = a (A / A_0)^m, with the one l_c for the
landscape that chi_diffusion.py returned, for `a` = WHICH ('lines' where the
traced lines exist, else 'D8'). With a from D8, a = A / dx, so F >= 1/2 is
the same as A >= (l_c dx A_0^m)^(1/(1+m)): a drainage-area threshold, which
is printed. Figures: SMOOTHED/chi_diffusion_map.png (F, its 1/2 line, the
field heads) and SMOOTHED/chi_diffusion_contours.png (the 1/2 line alone and
the field heads, over the hillshade of RASTERS0's pit-filled DEM, light from
the northwest at 45 degrees).

    python3 dev/flowline_heads/chi_diffusion_smoothed.py SMOOTHED HEADS RASTERS0
"""
import contextlib
import io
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
import chi_diffusion as cd  # noqa: E402
import hillslope_channel_split as hs  # noqa: E402
from rivernetworkx import dreich  # noqa: E402
from zero_curvature_heads import PAD, SIGMAS  # noqa: E402

gdal.UseExceptions()


def main(smoothed, heads_path, rasters0):
    field = np.loadtxt(heads_path, delimiter=',', skiprows=1)
    shown = [s for s in SIGMAS]
    fig, axs = plt.subplots(3, 4, figsize=(30, 26))
    for ax in axs.ravel()[len(shown):]:
        ax.axis('off')
    rows = []
    fig2, axs2 = plt.subplots(3, 4, figsize=(30, 26))
    for ax in axs2.ravel()[len(shown):]:
        ax.axis('off')
    shade = LightSource(315, 45).hillshade(
        np.load(os.path.join(rasters0, 'rasters.npz'))['filled'].astype(float), vert_exag=2)
    for sigma, ax, ax2 in zip(shown, axs.ravel(), axs2.ravel()):
        d = rasters0 if sigma == 0 else os.path.join(smoothed, 'sigma%gm' % sigma)
        os.makedirs(d, exist_ok=True)
        dem = os.path.join(smoothed, 'dem_sigma%gm.tif' % (sigma or 1))  # georeference only at 0
        gt = gdal.Open(dem).GetGeoTransform()
        dx = gt[1]
        if sigma > 0:
            if os.path.exists(os.path.join(d, 'a_len.npy')):
                np.savez(os.path.join(d, 'rasters.npz'), **{k: np.load(os.path.join(d, k + '.npy'))
                                                            for k in ('a_len', 'a_line', 'a_lost', 'a_d8', 'filled')})
            else:
                z = gdal.Open(dem).ReadAsArray()
                np.savez(os.path.join(d, 'rasters.npz'),
                         filled=dreich.fill(z.astype('f4'), cellsize=dx).astype('f4'))
        buf = io.StringIO()
        with contextlib.redirect_stdout(buf):
            lcs = cd.main(d, dem, heads_path)
        txt = os.path.join(smoothed, 'sigma%gm' % sigma, 'chi_diffusion.txt')
        os.makedirs(os.path.dirname(txt), exist_ok=True)
        open(txt, 'w').write(buf.getvalue())
        which = 'lines' if 'lines' in lcs else 'D8'
        rows.append((sigma, txt))

        r = np.load(os.path.join(d, 'rasters.npz'))
        fi = dreich.build_flowinfo(r['filled'], cellsize=dx)
        dreich.contributing_area(fi)
        row_of, col_of = fi['row_of'], fi['col_of']
        area = fi['ncontrib'] * dx * dx
        a = (np.maximum(r['a_len'][row_of, col_of].astype(float), dx * dx) / dx
             if which == 'lines' else area / dx)
        v = a * (area / hs.A_0) ** hs.M_OVER_N
        lc = lcs[which]
        F = np.zeros(r['filled'].shape)
        F[row_of, col_of] = v / (v + lc) if lc > 0 else 1.0
        nr, nc = F.shape
        print('SIGMA %g m: one l_c for the landscape (a from %s) = %g m; cells with F >= 1/2: '
              '%.4f of the DEM%s' % (sigma, which, lc, (F >= 0.5).mean(),
                                     '; with a from D8 that is A >= %.0f m^2'
                                     % (lc * dx * hs.A_0**hs.M_OVER_N) ** (1 / (1 + hs.M_OVER_N))
                                     if which == 'D8' else ''))
        x = gt[0] + (np.arange(nc) + 0.5) * dx
        y = gt[3] - (np.arange(nr) + 0.5) * dx
        im = ax.imshow(F, cmap='BrBG', vmin=0, vmax=1, interpolation='nearest',
                       extent=(gt[0], gt[0] + nc * dx, gt[3] - nr * dx, gt[3]))
        ax.contour(x, y, F, levels=[0.5], colors='k', linewidths=0.4)
        ax.scatter(field[:, 0], field[:, 1], s=60, facecolors='none', edgecolors='#e6007e',
                   linewidths=1.5)
        ax.set_xlim(field[:, 0].min() - PAD, field[:, 0].max() + PAD)
        ax.set_ylim(field[:, 1].min() - PAD, field[:, 1].max() + PAD)
        ax.set_title('smoothing %g m; $\\ell_c$ = %g m (a from %s)' % (sigma, lc, which))
        ax2.imshow(shade, cmap='gray', vmin=0.1, vmax=1.0,
                   extent=(gt[0], gt[0] + nc * dx, gt[3] - nr * dx, gt[3]))
        ax2.contour(x, y, F, levels=[0.5], colors='#e6007e', linewidths=0.6)
        ax2.scatter(field[:, 0], field[:, 1], s=60, facecolors='none', edgecolors='#1f6fd0',
                    linewidths=1.5)
        ax2.set_xlim(field[:, 0].min() - PAD, field[:, 0].max() + PAD)
        ax2.set_ylim(field[:, 1].min() - PAD, field[:, 1].max() + PAD)
        ax2.set_title('smoothing %g m; $\\ell_c$ = %g m (a from %s); magenta: 50/50 line; '
                      'blue rings: field heads' % (sigma, lc, which), fontsize=10)
    fig.tight_layout(rect=(0, 0.04, 1, 1))
    cb = fig.colorbar(im, cax=fig.add_axes([0.3, 0.02, 0.4, 0.008]), orientation='horizontal')
    cb.set_label('share of chi_D\'s integrand that is stream power\'s (0 hillslope, 1 fluvial); '
                 'black line: 1/2; magenta rings: field heads')
    out = os.path.join(smoothed, 'chi_diffusion_map.png')
    fig.savefig(out, dpi=80)
    print('figure: %s' % out)
    fig2.tight_layout()
    out2 = os.path.join(smoothed, 'chi_diffusion_contours.png')
    fig2.savefig(out2, dpi=80)
    print('figure: %s' % out2)

    print('\nRead back from each chi_diffusion.txt. Per `a`: one l_c for the landscape [m] '
          '(from the same-area paths); for the field-head paths with that l_c, cross-over '
          'minus head [m] 25th, median, 75th and the share within 10, 20, 30 m; the same '
          'share for the same-area paths; per-path fits of the field heads: median l_c [m], '
          'median RMS misfit [m] against ordinary chi\'s, median U/D over crest Laplacian.')
    for sigma, txt in rows:
        t = open(txt).read()
        for which in ('D8', 'lines'):
            m1 = re.search(r'One l_c for the landscape, a from %s: .*? at l_c = (\S+) m.*?\n'
                           r'  Field heads \((\d+)\): cross-over minus head \[m\]: 25th (\S+), '
                           r'median (\S+), 75th (\S+); within 10, 20, 30 m: (\S+) (\S+) (\S+);.*?\n'
                           r'  Same-area cells \(\d+\): .*?within 10, 20, 30 m: (\S+) (\S+) (\S+);'
                           % which, t)
            m2 = re.search(r'Field heads, a from %s: .*?\n  l_c \[m\]: 25th \S+, median (\S+),.*?\n'
                           r'.*?\n  RMS misfit.*?median (\S+), 75th.*?with ordinary chi: \S+ (\S+),'
                           r'.*?\n.*?\n  U / D.*?median (\S+),' % which, t)
            if not m1:
                continue
            print('sigma %5g  a %-5s  l_c %7s | heads %s: %5s %5s %5s | within %s %s %s | '
                  'same-area %s %s %s | per path: l_c %s, RMS %s vs %s, U/D ratio %s'
                  % ((sigma, which, m1.group(1), m1.group(2)) + m1.groups()[2:] + m2.groups()))


if __name__ == '__main__':
    print(__doc__)
    main(*sys.argv[1:4])
