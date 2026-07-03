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
from rivernetworkx.dreich import _find_farthest_upslope, _build_channel_chi, _calculate_channel_head, _reg32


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
    fxx = np.gradient(gx, cellsize, axis=1); fyy = np.gradient(gy, cellsize, axis=0)
    fxy = np.gradient(gx, cellsize, axis=0)
    lap2d = fxx + fyy
    p = gx ** 2 + gy ** 2                                                  # |grad|^2
    tcurv2d = (fxx * gy ** 2 - 2 * fxy * gx * gy + fyy * gx ** 2) / (p * np.sqrt(1 + p) + 1e-12)
    return dict(fi=fi, filled=filled, nodata=nodata, res=float(cellsize), pxa=cellsize * cellsize,
                slope=slope2d[ro, co], curv=lap2d[ro, co], tcurv=tcurv2d[ro, co],  # per-node (nodata-robust)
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
    curv = E['curv'][nsq]; tcurv = E['tcurv'][nsq]
    return dict(node=nsq, dist=dist, elev=elev, area=area, slope=slope, curv=curv, tcurv=tcurv, chi=chi)


def _uppermost_convergence(curv, hi, k=8, frac=0.6):
    """Uppermost sustained convex(-)->concave(+) onset above index `hi` = valley head
    (x-z/curvature lens). Returns a profile index."""
    n = len(curv); hi = min(hi, n)
    cs = np.convolve(curv, np.ones(7) / 7, mode='same')
    for i in range(2, max(3, hi)):
        j = min(hi, i + k)
        if cs[i] > 0 and np.mean(cs[i:j] > 0) >= frac:
            return i
    return max(1, hi // 3)


def _sa_rollover(area, slope, hi):
    """S-A rollover (peak of smoothed slope) above index `hi`; the hillslope->colluvial
    onset in the S-A lens. Returns (index, peakedness 0..1). Ill-defined (flat) at high
    E* -> low peakedness."""
    hi = min(hi, len(area))
    s = np.array([np.nanmean(slope[max(0, i - 3):i + 4]) for i in range(hi)])
    if hi < 6 or not np.any(np.isfinite(s)):
        return max(1, hi // 3), 0.0
    i = int(np.nanargmax(s))
    lo, pk = np.nanmin(s), s[i]
    return i, float((pk - lo) / (pk + 1e-9))               # relative prominence of the peak


def segment(E, profile, min_segment_length=10):
    """Segment one valley profile into hillslope | colluvial | fluvial.
      channel head (colluvial->fluvial) = DrEICH chi-z break (validated fluvial onset)
      valley head  (hillslope->colluvial) = uppermost curvature convergence, x-check S-A
    Always emits both, with a confidence (fluvial-segment linearity + lens agreement)."""
    nsq = np.asarray(profile['node']); chi = np.asarray(profile['chi'])
    elev = np.asarray(profile['elev']); area = np.asarray(profile['area'])
    curv = np.asarray(profile['curv']); slope = np.asarray(profile['slope'])
    n = len(nsq)
    ch_node = int(_calculate_channel_head(list(nsq), chi, elev, min_segment_length))
    ch_i = int(np.where(nsq == ch_node)[0][0])
    fluv_r2 = float(_reg32(chi[ch_i:], elev[ch_i:])[0]) if n - ch_i >= 3 else float('nan')  # chi-z linearity (tautological)
    # MEANINGFUL channel-head confidence: is the EXTENDED trunk below the head actually
    # fluvial in S-A (theta~0.45), or still flat debris-flow to large area (theta~0)?
    # Measured on the real downstream reach (head -> ~3e5 m2), not the bounded segment.
    # Separates topographic (Ohio) from hydrologic (steep CA, debris-flow) heads.
    pxa = E['pxa']; recv = E['recv']; nconE = E['ncon']; slopeE = E['slope']
    cur = ch_node; ea, es = [], []
    while nconE[cur] * pxa < 3e5:
        ea.append(nconE[cur] * pxa); es.append(slopeE[cur])
        nx = int(recv[cur])
        if nx == cur:
            break
        cur = nx
    ea, es = np.array(ea, float), np.array(es, float)
    mE = np.isfinite(es) & (es > 0) & (ea > 0)
    fluv_theta = (float(-np.polyfit(np.log10(ea[mE]), np.log10(es[mE]), 1)[0])
                  if mE.sum() >= 8 else float('nan'))
    ch_conf = float(np.clip(fluv_theta / 0.45, 0, 1)) if np.isfinite(fluv_theta) else float('nan')
    vh_i = _uppermost_convergence(curv, ch_i)
    sa_i, sa_peak = _sa_rollover(area, slope, ch_i)
    # valley-head confidence = agreement (log-area) between curvature & S-A rollover
    la_v, la_s = np.log10(max(area[vh_i], 1)), np.log10(max(area[sa_i], 1))
    vh_agree = float(np.exp(-abs(la_v - la_s)))            # 1 = same decade, ->0 as they diverge
    dom = np.where(np.arange(n) < vh_i, 0, np.where(np.arange(n) < ch_i, 1, 2))  # 0 hill 1 coll 2 fluv
    return dict(valley_head_i=vh_i, valley_head_area=float(area[vh_i]),
                channel_head_i=ch_i, channel_head_area=float(area[ch_i]), channel_head_node=ch_node,
                sa_rollover_area=float(area[sa_i]),
                fluvial_r2=fluv_r2, fluvial_theta=fluv_theta, channel_head_conf=ch_conf,
                valley_head_agree=vh_agree, sa_peakedness=sa_peak,
                colluvial_ratio=float(area[ch_i] / max(area[vh_i], 1e-9)), domain=dom)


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
