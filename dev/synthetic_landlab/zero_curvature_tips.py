"""Valley heads as the turnarounds of the zero-curvature line, read from the
line's own plan-view curvature. (Andy, 22 November 2026.)

Inputs: RUN and LINES as chi_diffusion_known.py (LINES/rasters.npz for the
pit-filled DEM; RUN/params.json for the known answer only).

The line: the 0 contour of the five-point Laplacian of the DEM,
(sum of the four edge neighbors - 4 z) / dx^2, of the DEM as it is or, with
SIGMA > 0, after a Gaussian of standard deviation SIGMA [m] (edges: nearest
value); traced with matplotlib's contouring and resampled every DS along its length. Cells on
the DEM's edge have no Laplacian.

Its plan-view turning: at each point, the angle between the chord from W
behind to the point and the chord from the point to W ahead, signed so that
positive turns TOWARDS the concave side (the side is read from the Laplacian
EPS to the line's left). Along a channel the line runs nearly straight (turn
near 0); around the up-valley end of a concave band it comes back on itself
(turn near +180 degrees); at a junction it turns away (negative). A
TURNAROUND is a local maximum of the turn within W either way, of at least
TURN_MIN.

Compared with, both by D8 routing on the same DEM:
  routed tips   concave cells (Laplacian >= 0) that no concave cell drains into;
  model tops    cells with I = K A^m S / E >= I_TOP that no such cell drains
                into (I_TOP is a cut of mine on the known answer; E = U, or
                in a layered snapshot each cell's own K and E: known_share.py).
In a layered snapshot the distance from each turnaround to the nearest layer
contact is printed too, and the contacts are drawn in yellow.
Printed for each W in WS: the local maxima by size of turn, the turnarounds,
and the distances between the sets. Figure: for the shortest W in WS of at
least FIG_W_OVER_SIGMA * SIGMA; the routed tips are drawn only with SIGMA 0.

Choices (Claude's, none fitted): DS, WS, TURN_MIN (the line comes back more
than it goes on), EPS, I_TOP.

The routed tips use the same Laplacian as the line; the model tops are
always those of the DEM as it is.

    python3 dev/synthetic_landlab/zero_curvature_tips.py RUN LINES OUT.png [SIGMA]
"""
import os
import sys

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib.colors import LightSource  # noqa: E402
from scipy.ndimage import gaussian_filter, map_coordinates  # noqa: E402
from scipy.spatial import cKDTree  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(os.path.dirname(HERE)))
from rivernetworkx import dreich  # noqa: E402
import known_share  # noqa: E402
from osgeo import gdal  # noqa: E402

DS = 0.5                    # m
WS = (4.0, 8.0, 16.0, 32.0, 64.0, 128.0)   # m
TURN_MIN = 90.0             # degrees
EPS = 0.5                   # m
I_TOP = 0.9
FIG_W_OVER_SIGMA = 4.0      # the figure's chord, in units of SIGMA
ZOOM = (300.0, 700.0, 500.0, 900.0)   # m from the west and south edges: x0, x1, y0, y1


def turning(p, closed, k):
    """Signed angle [degrees, + to the left] between chords k points long, at
    each point of the polyline p (nan where the chords do not fit)."""
    n = len(p)
    i = np.arange(n)
    if closed:
        a, b = p[(i - k) % n], p[(i + k) % n]
    else:
        a, b = p[np.clip(i - k, 0, n - 1)], p[np.clip(i + k, 0, n - 1)]
    v1, v2 = p - a, b - p
    t = np.degrees(np.arctan2(v1[:, 0] * v2[:, 1] - v1[:, 1] * v2[:, 0], (v1 * v2).sum(axis=1)))
    if not closed:
        t[:k] = np.nan
        t[n - k:] = np.nan
    return t


def main(run, lines, out, sigma=0.0):
    sigma = float(sigma)
    p, fields, layered = known_share.load(run)
    U, K, m, dx = p['U_m_per_yr'], p['K'], p['m'], p['dx_m']
    filled = np.load(os.path.join(lines, 'rasters.npz'))['filled']
    zf = filled.astype(float)
    nr, nc = zf.shape
    zl = gaussian_filter(zf, sigma / dx, mode='nearest') if sigma > 0 else zf
    lap = np.full((nr, nc), np.nan)
    lap[1:-1, 1:-1] = (zl[:-2, 1:-1] + zl[2:, 1:-1] + zl[1:-1, :-2] + zl[1:-1, 2:]
                       - 4 * zl[1:-1, 1:-1]) / dx**2
    print('Laplacian of the DEM %s' % ('after a Gaussian of %g m' % sigma if sigma > 0
                                       else 'as it is (no smoothing)'))
    xs = (np.arange(nc) + 0.5) * dx                 # m from the west edge
    ys = (nr - np.arange(nr) - 0.5) * dx            # m from the south edge

    def lap_at(x, y):
        return map_coordinates(np.nan_to_num(lap), [(nr * dx - y) / dx - 0.5, x / dx - 0.5],
                               order=1)

    # the known answer and the routed tips
    fi = dreich.build_flowinfo(filled, cellsize=dx)
    dreich.contributing_area(fi)
    row_of, col_of, recv, N = fi['row_of'], fi['col_of'], fi['recv'], fi['N']
    area = fi['ncontrib'] * dx * dx
    z = zf[row_of, col_of]
    step = np.where(fi['flc'] == 2, np.sqrt(2.0) * dx, dx)
    inc = np.nan_to_num(known_share.share(p, fields, row_of, col_of, area,
                                          (z - z[recv]) / step))
    contact = None
    if layered:
        layer = gdal.Open(os.path.join(run, 'layer_2m.tif')).ReadAsArray().astype(float)
        edge = np.zeros(layer.shape, bool)
        edge[:, :-1] |= layer[:, :-1] != layer[:, 1:]
        edge[:-1, :] |= layer[:-1, :] != layer[1:, :]
        ii, jj = np.nonzero(edge)
        contact = cKDTree(np.column_stack((xs[jj], ys[ii])))
        rng = np.random.default_rng(0)
        rnd = np.column_stack((rng.uniform(0, nc * dx, 20000), rng.uniform(0, nr * dx, 20000)))
        print('layer contacts: %d cells with a different layer to the east or north; '
              'distance from 20000 random points (seed 0) to the nearest: quartiles '
              '%.1f %.1f %.1f m' % ((len(ii),) + tuple(np.percentile(
                  contact.query(rnd)[0], [25, 50, 75]))))
    conc = np.nan_to_num(lap, nan=-1.0)[row_of, col_of] >= 0
    has = recv != np.arange(N)
    cx, cy = xs[col_of], ys[row_of]

    def tops(mask):
        return mask & (np.bincount(recv[has & mask], minlength=N) == 0)

    sets = {'routed tips': tops(conc), 'model tops': tops((inc >= I_TOP) & np.isfinite(
        lap[row_of, col_of]))}
    print('DEM %d x %d cells of %g m. Concave cells (Laplacian >= 0): %d; cells with '
          'I >= %g: %d' % (nr, nc, dx, conc.sum(), I_TOP, (inc >= I_TOP).sum()))
    for name, s in sets.items():
        print('  %s: %d' % (name, s.sum()))
    ref = {name: np.column_stack((cx[s], cy[s])) for name, s in sets.items()}

    # the line
    fig0 = plt.figure()
    segs = [s for s in plt.contour(xs, ys, lap, levels=[0.0]).allsegs[0] if len(s) > 2]
    plt.close(fig0)
    polys = []
    for s in segs:
        d = np.r_[0.0, np.cumsum(np.hypot(*np.diff(s, axis=0).T))]
        closed = bool(np.allclose(s[0], s[-1]))
        si = np.arange(0.0, d[-1], DS)
        polys.append((np.column_stack((np.interp(si, d, s[:, 0]), np.interp(si, d, s[:, 1]))),
                      closed))
    print('zero-curvature line: %d pieces (%d closed), %.0f m in all, resampled every %g m'
          % (len(polys), sum(c for _, c in polys), sum(len(q) for q, _ in polys) * DS, DS))

    found = {}
    for w in WS:
        k = int(round(w / DS))
        peaks, turns = [], []
        for q, closed in polys:
            if len(q) < 2 * k + 1:
                continue
            t = turning(q, closed, k)
            # which side is concave: the Laplacian EPS to the left of the line
            tang = np.gradient(q, axis=0)
            tang /= np.maximum(np.hypot(tang[:, 0], tang[:, 1]), 1e-12)[:, None]
            left = np.sign(np.nanmedian(lap_at(q[:, 0] - EPS * tang[:, 1],
                                               q[:, 1] + EPS * tang[:, 0])))
            t = t * left
            n = len(q)
            tt = np.where(np.isfinite(t), t, -np.inf)
            for i in np.flatnonzero(tt > 0):
                j = (np.arange(i - k, i + k + 1) % n) if closed else np.arange(
                    max(i - k, 0), min(i + k + 1, n))
                if tt[i] >= tt[j].max() and i == j[np.argmax(tt[j])]:
                    peaks.append(q[i])
                    turns.append(tt[i])
        peaks, turns = np.array(peaks), np.array(turns)
        sel = turns >= TURN_MIN
        found[w] = peaks[sel]
        print('\nW = %g m: local maxima of the turn towards the concave side: %d' % (w, len(turns)))
        print('  by size [degrees]: ' + '; '.join(
            '%d-%d: %d' % (lo, lo + 15, ((turns >= lo) & (turns < lo + 15)).sum())
            for lo in range(0, 180, 15)))
        print('  turnarounds (turn >= %g): %d' % (TURN_MIN, sel.sum()))
        if layered and sel.any():
            d = contact.query(peaks[sel])[0]
            print('    turnaround to the nearest layer contact [m]: quartiles %.1f %.1f %.1f; '
                  'within 3, 5, 10 m: %.2f %.2f %.2f'
                  % (tuple(np.percentile(d, [25, 50, 75]))
                     + tuple(np.mean(d <= r_) for r_ in (3, 5, 10))))
        for name, r in ref.items():
            for a_name, a, b in (('turnaround to the nearest of the %s' % name, peaks[sel], r),
                                 ('%s to the nearest turnaround' % name[:-1], r, peaks[sel])):
                if not len(a) or not len(b):
                    continue
                d = cKDTree(b).query(a)[0]
                print('    %s [m]: median %.1f, 90th %.1f; within 3, 5, 10 m: %.2f %.2f %.2f'
                      % ((a_name,) + tuple(np.percentile(d, [50, 90]))
                         + tuple(np.mean(d <= r_) for r_ in (3, 5, 10))))

    shade = LightSource(315, 45).hillshade(zf, vert_exag=2, dx=dx, dy=dx)
    ext = (0, nc * dx, 0, nr * dx)
    fig, axs = plt.subplots(1, 2, figsize=(15, 8))
    wf = min([w for w in WS if w >= FIG_W_OVER_SIGMA * sigma] or [WS[-1]])
    t, r = found[wf], ref['routed tips']
    for ax, win, s in ((axs[0], ext, 6), (axs[1], ZOOM, 40)):
        ax.imshow(shade, cmap='gray', extent=ext, vmin=0.1, vmax=1.0)
        if layered:
            ax.contour(xs, ys, layer, levels=np.arange(layer.min() + 0.5, layer.max()),
                       colors='#ffd400', linewidths=0.4 if s < 10 else 0.9)
        ax.contour(xs, ys, lap, levels=[0.0], colors='#e6007e', linewidths=0.4 if s < 10 else 1.0)
        if sigma == 0:
            ax.scatter(r[:, 0], r[:, 1], s=s * 2.6, facecolors='none', edgecolors='#1f6fd0',
                       linewidths=0.6 if s < 10 else 1.3,
                       label='routed tip: concave cell with no concave cell draining in (%d)'
                       % len(r))
        ax.scatter(t[:, 0], t[:, 1], s=s, c='#e8590c', linewidths=0,
                   label='turnaround of the line: turn >= %g deg. over %g m chords (%d)'
                   % (TURN_MIN, wf, len(t)))
        ax.set_xlim(win[0], win[1])
        ax.set_ylim(win[2], win[3])
        ax.set_xlabel('distance east [m]')
        ax.set_ylabel('distance north [m]')
    x0, x1, y0, y1 = ZOOM
    axs[0].plot([x0, x1, x1, x0, x0], [y0, y0, y1, y1, y0], color='k', lw=1)
    axs[0].set_title('zero-curvature line (magenta)%s and its turnarounds'
                     % (', DEM smoothed at %g m,' % sigma if sigma > 0 else '')
                     + ('; layer contacts (yellow)' if layered else ''))
    axs[1].set_title('the outlined window')
    h, lab = axs[1].get_legend_handles_labels()
    fig.legend(h, lab, loc='lower center', ncols=2, frameon=False, fontsize=11)
    fig.tight_layout(rect=(0, 0.06, 1, 1))
    fig.savefig(out, dpi=130)
    print('\nfigure: %s' % out)


if __name__ == '__main__':
    main(*sys.argv[1:5])
