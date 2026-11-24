"""The three chi integrals of chi_three_integrals.py along several drainages,
side by side. (Andy, 24 November 2026: "Pick a representative drainage or a
few and show the same integrals as for the model: chi, hillslope chi, and
combined chi.")

The drainages are the field heads whose D8 area at the snapped cell is
nearest each of QUANTILES of that area over all field heads with a full path
(Claude's choice; a proposal). Each is run through chi_three_integrals.main
(its own table, csv and figures go to OUT_q<quantile>), and one figure,
OUT.png, has a row per drainage: the long profile; elevation against the
channel chi over the channel alone (head to lower end); against the hillslope
chi_h over the hillslope alone (crest to head); against the
channel-hillslope chi_D over the whole path. Each of the last three has its
one least-squares line, slope, and RMS misfit. l_c is the one value for the
landscape (argument LC), fitted to no path here.

    python3 dev/flowline_heads/chi_three_integrals_few.py RASTERS DEM HEADS LC OUT
"""
import os
import sys

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import chi_three_integrals as c3  # noqa: E402

QUANTILES = (0.1, 0.25, 0.5, 0.75, 0.9)
COL = {'chi': '#1f6fb4', 'chi_h': '#c2571a', 'chi_D': '#222222'}


def main(rasters, dem_path, heads_path, lc, out):
    runs = [c3.main(rasters, dem_path, heads_path, lc, '%s_q%g' % (out, 100 * q), quantile=q)
            for q in QUANTILES]
    plt.close('all')
    fig, axs = plt.subplots(len(runs), 4, figsize=(15, 3.3 * len(runs)), squeeze=False)
    print('\nSummary. Columns: quantile; head; A at the head [m^2]; path [m]; relief [m]; '
          'cross-over minus head [m, + downstream]; then slope and RMS [m] of one line for '
          'chi (channel alone), chi_h (hillslope alone), chi_D (whole path).')
    for q, r, ax in zip(QUANTILES, runs, axs):
        s, z, k0, cross, e = r['s'], r['z'], r['k0'], r['cross'], len(r['s'])
        ax[0].plot(s, z, 'k')
        ax[0].plot(s[[k0, cross]], z[[k0, cross]], 'o', mfc='w', mec='k', ms=6)
        ax[0].annotate('head', (s[k0], z[k0]), fontsize=8, xytext=(5, -10),
                       textcoords='offset points')
        ax[0].annotate('cross-over', (s[cross], z[cross]), fontsize=8, xytext=(5, 4),
                       textcoords='offset points')
        ax[0].set(xlabel='Distance upstream of the lower end [m]', ylabel='Elevation [m]',
                  title='Head %d: A = %.0f m$^2$ at the head (quantile %g)'
                  % (r['k'], r['A'][k0], q))
        row = []
        for axis, nm, lab, sl, base in (
                (ax[1], 'chi', r'channel $\chi$, head to lower end', slice(k0, e), e - 1),
                (ax[2], 'chi_h', r'hillslope $\chi_h$, crest to head', slice(0, k0 + 1), k0),
                (ax[3], 'chi_D', r'channel–hillslope $\chi_D$, whole path', slice(0, e), e - 1)):
            c, zz = r[nm][sl] - r[nm][base], z[sl]
            fit = np.polyfit(c, zz, 1)
            rms = (zz - np.polyval(fit, c)).std()
            row += [fit[0], rms]
            axis.plot(c, zz, 'o', ms=2.5, color=COL[nm])
            axis.plot(c, np.polyval(fit, c), color='0.5', lw=1)
            if nm == 'chi_D':
                axis.plot(c[[k0, cross]], zz[[k0, cross]], 'o', mfc='w', mec='k', ms=6)
            axis.set(xlabel=lab + ' [m]', title='slope %.3g, RMS %.2f m' % (fit[0], rms))
        print('%4g %3d %7.0f %5.0f %5.1f %+5.0f   %.4g %.2f   %.4g %.2f   %.4g %.2f'
              % ((q, r['k'], r['A'][k0], s[0], z[0] - z[-1], s[k0] - s[cross]) + tuple(row)))
        for axis in ax[1:]:
            axis.title.set_fontsize(9)
        ax[0].title.set_fontsize(9)
    fig.suptitle('%s: %d drainages; $l_c$ = %g m, rasters %s'
                 % (runs[0]['site'], len(runs), float(lc),
                    os.path.basename(os.path.normpath(rasters))), fontsize=11)
    fig.tight_layout()
    fig.savefig(out + '.png', dpi=130)
    print('\nFigure: %s.png' % out)


if __name__ == '__main__':
    print(__doc__)
    main(*sys.argv[1:6])
