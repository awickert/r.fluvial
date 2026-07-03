"""Trempealeau Hills -- the hard, un-preprocessed site (uplands + Mississippi
floodplain + roads/rail). Run OUR pipeline and test whether a process-domain /
local-relief acceptance criterion cleans up the floodplain "rivers starting low"
that a zero-prep extraction produces.

Method:
  1. derive() -> fill/route/curvature on the full 1.5 m DEM (floodplain included).
  2. valley heads = drainage-area sources at scale T (Location-1 scale).
  3. ACCEPT a head only if it sits in dissected terrain: local relief over a
     ~100 m window >= R_MIN (the floodplain has ~0 relief), and not on the DEM edge.
     -> floodplain / low "heads" are rejected by construction, no hand-drawn mask.

Writes a hillshade map: lime = accepted upland heads, red = rejected (floodplain/edge).
Run: PYTHONPATH=<repo>:<repo>/dev/divide_heads /usr/bin/python3 tremp_run.py [T] [R_MIN]
"""
import sys
import numpy as np
from scipy import ndimage
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import rasterio
import domain_engine as DE
from rivernetworkx import dreich as D
from site_experiment import read_flt

DEM = '/tmp/tremp_dem.tif'
HS = '/tmp/tremp_hs.tif'
T = float(sys.argv[1]) if len(sys.argv) > 1 else 3000.0      # valley-head scale (m^2)
R_MIN = float(sys.argv[2]) if len(sys.argv) > 2 else 10.0     # min local relief (m) to accept
RELIEF_WIN = 100.0                                            # relief window (m)
EDGE_BUF = 20                                                 # reject heads within this many cells of edge


def main():
    z, west, north, res, nd = read_flt(DEM)
    dem = np.where(np.isfinite(z), z, nd).astype(np.float32)
    H, W = dem.shape
    print('DEM %dx%d @ %.2f m  (%.2f x %.2f km); elev %.0f-%.0f m'
          % (H, W, res, W * res / 1e3, H * res / 1e3, np.nanmin(z[z != nd]), z.max()))

    print('deriving (fill/route/curvature)...', flush=True)
    E = DE.derive(dem, nd, res)
    pxa = E['pxa']; ro, co = E['ro'], E['co']
    Tc = max(2, int(round(T / pxa)))
    src = np.asarray(D.get_sources(E['fi'], Tc))
    sr, sc = ro[src], co[src]
    print('  %d valley-head sources at T=%.0f m2 (%d cells)' % (len(src), T, Tc))

    # local relief (max-min over a window); nodata filled with median so filters behave
    zc = np.where(dem == nd, np.nan, dem).astype(float)
    zf = np.where(np.isfinite(zc), zc, np.nanmedian(zc))
    w = int(round(RELIEF_WIN / res))
    relief = ndimage.maximum_filter(zf, w) - ndimage.minimum_filter(zf, w)
    rel_h = relief[sr, sc]
    slope_h = E['slope'][src]

    edge = (sr < EDGE_BUF) | (sr >= H - EDGE_BUF) | (sc < EDGE_BUF) | (sc >= W - EDGE_BUF)
    accept = (rel_h >= R_MIN) & (~edge)
    print('  accepted %d | rejected %d  (floodplain/low relief %d, edge %d)'
          % (accept.sum(), (~accept).sum(), (rel_h < R_MIN).sum(), edge.sum()))
    print('  relief at heads: median %.1f m; accepted-head relief median %.1f m'
          % (np.median(rel_h), np.median(rel_h[accept]) if accept.any() else np.nan))

    # regime check: is Trempealeau colluvial-dominated (fluvial onset >> valley-head scale)?
    from pooled_slope_area import pooled
    # UPLAND-ONLY pooled S-A: exclude floodplain nodes (the un-preprocessed data issue that
    # blows up theta as S->0 on the flat). Pool only nodes with local relief >= R_MIN.
    node_relief = relief[ro, co]
    up = node_relief >= R_MIN
    ac, ms, cnt, th = pooled((E['ncon'] * pxa)[up], E['slope'][up])
    # onset = uppermost bin with a bounded fluvial theta (0.35..0.7); skip small-area fill
    valid = (ac >= 1000) & (cnt >= 1000)
    fluv_on = np.nan
    for i in np.where(valid)[0]:
        if 0.35 <= th[i] <= 0.7 and np.all((th[i:min(len(ac), i + 2)] >= 0.30)
                                           & (th[i:min(len(ac), i + 2)] <= 0.9)):
            fluv_on = ac[i]; break
    print('  pooled S-A theta(area)   [* = reliable middle used for onset search]:')
    for i in range(len(ac)):
        tag = '  <== FLUVIAL onset' if (np.isfinite(fluv_on) and ac[i] == fluv_on) else ''
        print('    %8.0f m2  S=%.3f  theta=%+.2f  n=%d %s%s'
              % (ac[i], ms[i], th[i], cnt[i], '*' if valid[i] else ' ', tag))
    if np.isfinite(fluv_on):
        print('  => fluvial onset ~%.0f m2 = %.1fx the T=%.0f valley-head scale' % (fluv_on, fluv_on / T, T))
    else:
        thmid = th[valid]
        print('  => NO clean fluvial signature (theta stays %.2f-%.2f, max %.2f < 0.35) across the reliable'
              % (np.nanmin(thmid), np.nanmedian(thmid), np.nanmax(thmid)))
        print('     range => Trempealeau uplands are COLLUVIAL / valley-fill dominated (channels that seldom flow).')

    # figure: clean computed hillshade + channel network + heads
    ext = [west, west + W * res, north - H * res, north]
    ls = matplotlib.colors.LightSource(azdeg=315, altdeg=45)
    hs = ls.hillshade(zf, vert_exag=2.0, dx=res, dy=res)     # flat floodplain -> uniform mid-grey
    chan = np.full((H, W), np.nan)
    cm = E['ncon'] * pxa >= T
    chan[ro[cm], co[cm]] = 1.0
    xh = west + (sc + 0.5) * res; yh = north - (sr + 0.5) * res

    fig, ax = plt.subplots(figsize=(17, 8))
    ax.imshow(hs, cmap='gray', extent=ext, origin='upper', zorder=0, vmin=0.15, vmax=1.0)
    ax.imshow(chan, extent=ext, origin='upper', cmap=matplotlib.colors.ListedColormap(['#1f77b4']),
              alpha=0.55, zorder=1, interpolation='nearest')
    ax.scatter(xh[~accept], yh[~accept], s=13, c='red', edgecolors='k', lw=0.25,
               zorder=3, label='rejected floodplain/edge (%d)' % (~accept).sum())
    ax.scatter(xh[accept], yh[accept], s=13, c='lime', edgecolors='k', lw=0.25,
               zorder=4, label='accepted upland valley head (%d)' % accept.sum())
    ax.set_title('Trempealeau Hills -- our pipeline: valley heads T=%.0f m2, accept if local relief >= %.0f m / %.0f m window'
                 % (T, R_MIN, RELIEF_WIN), fontsize=11)
    ax.legend(loc='lower left', fontsize=10, framealpha=0.92, markerscale=1.6)
    ax.set_xticks([]); ax.set_yticks([])
    out = 'dev/divide_heads/figures/tremp_ourmethod.png'
    plt.tight_layout(); plt.savefig(out, dpi=135); plt.close()
    print('  wrote %s' % out)


if __name__ == '__main__':
    main()
