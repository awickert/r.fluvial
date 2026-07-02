"""Three-domain, three-method engine (consolidation).

Maps the process-domain structure -- hillslope | colluvial | fluvial -- from a
bare-earth DEM, using three complementary lenses on divide-delineated first-order
valleys:
  * x-z    (long profile / curvature) -- valley-head convergence, colluvial linearity
  * chi-z  (DrEICH)                    -- fluvial linearity
  * S-A    (slope-area; Stock & Dietrich) -- domain scaling (the workhorse)
plus drainage delineation via divides (first-order valleys + tributary area-steps).

FOUNDATION (this file, phase 1): derive terrain -> first-order valleys -> per-valley
profile with all three lenses. Segmentation into domains + the domain raster come
next. Reuses rivernetworkx.dreich for routing/chi and the patterns proven in
catchment_decompose / plot_slopearea_domains / hillslope_continuum.

Sampling rule (learned the hard way): index per-node rasters by (row_of, col_of),
never by raster ravel -- build_flowinfo compacts nodes when a clip has nodata.

Demo: PYTHONPATH=<repo>:<repo>/dev/divide_heads /usr/bin/python3 domain_engine.py <site>
"""
import sys
import numpy as np
from scipy.ndimage import gaussian_filter
from rivernetworkx import dreich as D
from rivernetworkx.dreich import _find_farthest_upslope, _build_channel_chi


def derive(dem, nodata, cellsize, sigma=1.5):
    """Fill, route, and derive per-node terrain quantities. Returns an engine dict E."""
    filled = D.fill(dem, nodata, cellsize=cellsize)
    fi = D.build_flowinfo(filled, nodata, cellsize)
    D.contributing_area(fi); D.build_svector(fi); D.distance_from_outlet(fi)
    ro, co = fi['row_of'], fi['col_of']
    zc = np.where(dem == nodata, np.nan, dem).astype(float)
    m = np.isfinite(zc); zs = zc.copy(); zs[~m] = np.nanmean(zc)
    zs = gaussian_filter(zs, sigma)
    gy, gx = np.gradient(zs, cellsize)
    slope2d = np.sqrt(gx ** 2 + gy ** 2)                                  # tan(theta)
    lap2d = (np.gradient(np.gradient(zs, cellsize, axis=0), cellsize, axis=0)
             + np.gradient(np.gradient(zs, cellsize, axis=1), cellsize, axis=1))
    return dict(fi=fi, filled=filled, nodata=nodata, res=float(cellsize), pxa=cellsize * cellsize,
                slope=slope2d[ro, co], curv=lap2d[ro, co],                # per-node (nodata-robust)
                ncon=fi['ncontrib'], recv=fi['recv'], fd=fi['fd'], ro=ro, co=co,
                delta=fi['delta'], ds=fi['donorstack'])


def first_order_valleys(E, T, trib_frac=0.2):
    """Divide-delineated first-order valleys. Each T-source is walked down its trunk
    to the FIRST significant tributary junction (area-step >= trib_frac of trunk);
    the valley = the upstream subtree of the trunk node just above that junction.
    Returns list of dicts: source, mouth, junction(or None), area_m2, ncells."""
    ncon, recv, pxa = E['ncon'], E['recv'], E['pxa']
    SV, SVI = E['fi']['SVector'], E['fi']['SVectorIndex']
    Tc = max(2, int(round(T / pxa)))
    out = []
    for s in D.get_sources(E['fi'], Tc).tolist():
        cur = int(s)
        mouth, jn = cur, None
        while True:
            nx = int(recv[cur])
            if nx == cur:
                mouth = cur; break
            if ncon[nx] - ncon[cur] - 1 >= trib_frac * ncon[cur]:         # first tributary area-step
                mouth, jn = cur, nx; break
            cur = nx
        block = SV[SVI[mouth]:SVI[mouth] + ncon[mouth]]
        out.append(dict(source=int(s), mouth=int(mouth), junction=jn,
                        area_m2=float(ncon[mouth] * pxa), ncells=int(ncon[mouth]), cells=block))
    return out


def profile_through(E, node, down_to=3e5, win=15.0):
    """Crest -> downstream profile passing through `node`, to `down_to` m^2 area.
    Returns arrays: node, dist_from_crest(m), elev, area(m2), slope, curv, chi.
    Slope here is a robust along-profile regression (dz/ddist over +/- win/2)."""
    ncon, recv, fd, pxa = E['ncon'], E['recv'], E['fd'], E['pxa']
    hilltop = _find_farthest_upslope(E['fi'], int(node))
    end = int(node)
    while ncon[end] * pxa < down_to:
        nx = int(recv[end])
        if nx == end:
            break
        end = nx
    nsq, chi, elev = _build_channel_chi(E['fi'], E['filled'], hilltop, end, 1000.0, 0.525)
    nsq = np.asarray(nsq); chi = np.asarray(chi); elev = np.asarray(elev)
    area = ncon[nsq] * pxa
    dist = fd[hilltop] - fd[nsq]                                          # 0 at crest, grows downstream
    # robust along-profile slope (regression of elev on dist in a moving window)
    slope = np.full(len(nsq), np.nan)
    for i in range(len(nsq)):
        sel = np.abs(dist - dist[i]) <= win / 2
        if sel.sum() >= 3:
            A = np.vstack([dist[sel], np.ones(sel.sum())]).T
            slope[i] = abs(np.linalg.lstsq(A, elev[sel], rcond=None)[0][0])
    curv = E['curv'][nsq]
    return dict(node=nsq, dist=dist, elev=elev, area=area, slope=slope, curv=curv, chi=chi)


# --------------------------------------------------------------------------- demo
if __name__ == '__main__':
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from scipy.spatial import cKDTree
    from site_experiment import read_flt, load_field_heads, SITES

    key = sys.argv[1] if len(sys.argv) > 1 else 'mbr'
    cfg = SITES[key]
    z, west, north, res, nd = read_flt(cfg['flt']); z = np.where(z == nd, np.nan, z)
    field = load_field_heads(cfg['key'], cfg.get('nfilter'))
    nr, nc = z.shape
    cr = ((north - field[:, 1]) / res).astype(int); cc = ((field[:, 0] - west) / res).astype(int)
    ins = (cr >= 0) & (cr < nr) & (cc >= 0) & (cc < nc)
    R0, R1 = max(0, cr[ins].min() - 300), min(nr, cr[ins].max() + 300)
    C0, C1 = max(0, cc[ins].min() - 300), min(nc, cc[ins].max() + 300)
    zc = z[R0:R1, C0:C1]; X0, Y0 = west + C0 * res, north - R0 * res
    dem = np.where(np.isfinite(zc), zc, nd).astype(np.float32); field = field[ins]
    print('deriving %s...' % cfg['name'], flush=True)
    E = derive(dem, nd, res)
    vals = first_order_valleys(E, T=5000)
    print('  %d first-order valleys; areas %.0f..%.0f m2 (median %.0f)'
          % (len(vals), min(v['area_m2'] for v in vals), max(v['area_m2'] for v in vals),
             np.median([v['area_m2'] for v in vals])))
    # snap a few field heads to channels, plot the 3 lenses for their valleys
    chan = E['ncon'] * E['pxa'] >= 2000; cn = np.where(chan)[0]
    cx = X0 + (E['co'][chan] + .5) * res; cy = Y0 - (E['ro'][chan] + .5) * res
    dsnap, cidx = cKDTree(np.column_stack([cx, cy])).query(field)
    good = [k for k in range(len(field)) if dsnap[k] < 20][:4]
    fig, axes = plt.subplots(3, len(good), figsize=(4.2 * len(good), 10))
    for j, w in enumerate(good):
        p = profile_through(E, int(cn[cidx[w]]))
        fa = E['ncon'][int(cn[cidx[w]])] * E['pxa']
        ax_xz, ax_cz, ax_sa = axes[0, j], axes[1, j], axes[2, j]
        ax_xz.plot(p['dist'], p['elev'], 'k-'); ax_xz.set_title('valley @ head %.0f m$^2$' % fa, fontsize=8)
        ax_xz.set_ylabel('x-z: elev (m)' if j == 0 else '')
        ax_cz.plot(p['chi'], p['elev'], 'b-'); ax_cz.set_ylabel('chi-z: elev' if j == 0 else '')
        ok = np.isfinite(p['slope']) & (p['slope'] > 0)
        ax_sa.loglog(p['area'][ok], p['slope'][ok], 'm.', ms=3); ax_sa.set_ylabel('S-A: slope' if j == 0 else '')
        ax_sa.set_xlabel('area (m$^2$)')
        for ax, xv in [(ax_xz, p['dist'][np.argmin(np.abs(p['area'] - fa))]),
                       (ax_cz, p['chi'][np.argmin(np.abs(p['area'] - fa))])]:
            ax.axvline(xv, color='g', lw=1.5)
        ax_sa.axvline(fa, color='g', lw=1.5)
    plt.suptitle('%s -- three lenses per first-order valley (green = field head)' % cfg['name'])
    plt.tight_layout(); plt.savefig('dev/divide_heads/figures/domain_engine_%s.png' % key, dpi=110)
    print('  wrote dev/divide_heads/figures/domain_engine_%s.png' % key)
