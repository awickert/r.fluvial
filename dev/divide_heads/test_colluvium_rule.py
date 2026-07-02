"""KEYSTONE test of the colluvium rule (Stock & Dietrich 2003): the colluvial/
debris-flow domain plots ABOVE the fluvial power law S=k_f A^-theta_f, rejoining it
at the CHANNEL HEAD. So: fit the fluvial law on each site's clean large-A reach,
extrapolate up, and find where the valley-axis profile DEPARTS above it. Does that
rejoin area reproduce Clubb's channel-head area at BOTH regimes (~2400 Ohio,
~16000 Feather)? -- a robust two-segment (integral) construction, unlike the fragile
pointwise valley head.

Method (per site): pool slope-area along all field-head flow paths (crest->large A);
log-bin median slope; fit fluvial power law on bins with A>A_FIT_MIN; residual
r=log10(S_obs)-log10(S_fluv); channel head A_pred = largest-A bin (scanning down from
A_FIT_MIN) where r exceeds THRESH and stays above for the next bins (sustained
departure). Compare A_pred to Clubb median A_C.
Run: PYTHONPATH=<repo>:<repo>/dev/divide_heads /usr/bin/python3 test_colluvium_rule.py
"""
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy.ndimage import gaussian_filter
from scipy.spatial import cKDTree
from rivernetworkx import dreich as D
from site_experiment import read_flt, load_field_heads, SITES

SIGMA = 1.5; DOWN_TO = 3e6; A_FIT_MIN = 1e5; THRESH = 0.15; MARGIN = 900
SITES_ORDER = ['mbr', 'indian', 'feather_s', 'feather_n']


def analyse(key):
    cfg = SITES[key]
    z, west, north, res, nd = read_flt(cfg['flt']); z = np.where(z == nd, np.nan, z)
    field = load_field_heads(cfg['key'], cfg.get('nfilter'))
    nr, nc = z.shape
    cr = ((north - field[:, 1]) / res).astype(int); cc = ((field[:, 0] - west) / res).astype(int)
    ins = (cr >= 0) & (cr < nr) & (cc >= 0) & (cc < nc)
    R0, R1 = max(0, cr[ins].min() - MARGIN), min(nr, cr[ins].max() + MARGIN)
    C0, C1 = max(0, cc[ins].min() - MARGIN), min(nc, cc[ins].max() + MARGIN)
    zc = z[R0:R1, C0:C1]; X0, Y0 = west + C0 * res, north - R0 * res
    dem = np.where(np.isfinite(zc), zc, nd).astype(np.float32); field = field[ins]
    filled = D.fill(dem, nd, cellsize=res); fi = D.build_flowinfo(filled, nd, res)
    D.contributing_area(fi); D.distance_from_outlet(fi)
    ncon, recv = fi['ncontrib'], fi['recv']; pxa = res * res
    ro, co = fi['row_of'], fi['col_of']
    zs = zc.copy(); m = ~np.isfinite(zs); zs[m] = np.nanmean(zc); zs = gaussian_filter(zs, SIGMA)
    gy, gx = np.gradient(zs, res); slope2d = np.sqrt(gx ** 2 + gy ** 2)
    slope = slope2d[ro, co]                                # slope per NODE (nodata-robust; N != H*W when clip has nodata)
    chan = ncon * pxa >= 2000; cn = np.where(chan)[0]
    cx = X0 + (fi['col_of'][chan] + .5) * res; cy = Y0 - (fi['row_of'][chan] + .5) * res
    dsnap, cidx = cKDTree(np.column_stack([cx, cy])).query(field)
    Ac = []; allA = []; allS = []
    for w in [k for k in range(len(field)) if dsnap[k] < 20]:
        fhc = int(cn[cidx[w]]); Ac.append(ncon[fhc] * pxa)
        cur = fhc
        # walk up to crest then this whole path down to DOWN_TO
        up = [fhc]
        while True:                                        # crest via largest donor
            delta, ds = fi['delta'], fi['donorstack']
            donors = [int(ds[k]) for k in range(delta[cur], delta[cur + 1]) if int(ds[k]) != cur]
            if not donors:
                break
            cur = max(donors, key=lambda d: ncon[d]); up.append(cur)
        cur = fhc; down = []
        while ncon[cur] * pxa < DOWN_TO:
            nx = int(recv[cur])
            if nx == cur:
                break
            down.append(nx); cur = nx
        path = np.array(up[::-1] + down)
        allA.append(ncon[path] * pxa); allS.append(slope[path])
    A = np.concatenate(allA); S = np.concatenate(allS); Ac = np.array(Ac)
    ok = (A > 0) & (S > 0) & np.isfinite(S)
    A, S = A[ok], S[ok]
    edges = np.logspace(0, np.log10(A.max()), 40); ctr = np.sqrt(edges[:-1] * edges[1:])
    binm = np.array([np.median(S[(A >= edges[i]) & (A < edges[i + 1])]) if np.any((A >= edges[i]) & (A < edges[i + 1])) else np.nan
                     for i in range(len(ctr))])
    # Regime-ADAPTIVE fluvial anchor: identify the fluvial reach by its CONCAVITY
    # (local -dlogS/dlogA ~ 0.45), NOT a fixed area window -- the debris-flow domain
    # extends to different areas per regime, so a global A_FIT_MIN cannot work.
    lA = np.log10(ctr); lS = np.log10(binm)
    fin = np.where(np.isfinite(lS))[0]
    theta_loc = np.full(len(ctr), np.nan)
    for k in range(1, len(fin) - 1):
        i = fin[k]; a, b = fin[k - 1], fin[k + 1]
        theta_loc[i] = -(lS[b] - lS[a]) / (lA[b] - lA[a])
    tl = np.array([np.nanmean(theta_loc[max(0, i - 1):i + 2]) if np.any(np.isfinite(theta_loc[max(0, i - 1):i + 2]))
                   else np.nan for i in range(len(theta_loc))])
    # channel head = colluvial(flat, theta~0) -> fluvial(concave, theta>=THETA_FLUV)
    # transition: uppermost (smallest-A) bin that STARTS a sustained fluvial run.
    THETA_FLUV = 0.25; n = len(ctr)
    A_pred = np.nan
    for i in range(n):
        if not np.isfinite(tl[i]) or tl[i] < THETA_FLUV:
            continue
        up = [tl[j] for j in range(i, n) if np.isfinite(tl[j])][:6]
        if len(up) >= 3 and np.mean(np.array(up) >= THETA_FLUV) >= 0.6:
            A_pred = ctr[i]; break
    th = -0.45
    fluvb = np.isfinite(tl) & (tl >= THETA_FLUV); nfit = int(fluvb.sum())
    lk = np.nanmedian(lS[fluvb] - th * lA[fluvb]) if fluvb.any() else np.nan
    fluv = 10 ** (lk + th * lA)
    return cfg['name'], ctr, binm, fluv, A_pred, np.median(Ac), th, nfit


print('%-24s  theta_f  n_fluvfit  A_pred(rejoin)  Clubb A_C(med)   ratio' % 'site')
res_all = []
for key in SITES_ORDER:
    r = analyse(key); res_all.append(r)
    name, ctr, binm, fluv, A_pred, AcMed, th, nfit = r
    ratio = A_pred / AcMed if np.isfinite(A_pred) else np.nan
    print('%-24s   %.2f    %7d    %9.0f       %9.0f      %.2f'
          % (name.split(',')[0], -th, nfit, A_pred, AcMed, ratio))

fig, axes = plt.subplots(2, 2, figsize=(14, 11))
for ax, (name, ctr, binm, fluv, A_pred, AcMed, th, nfit) in zip(axes.ravel(), res_all):
    ax.loglog(ctr, binm, 'ko-', ms=4, label='binned median S(A)')
    ax.loglog(ctr, fluv, 'b--', lw=1.5, label='fluvial fit  S=k A$^{-%.2f}$' % (-th))
    if np.isfinite(A_pred):
        ax.axvline(A_pred, color='r', lw=2, label='predicted head %.0f m$^2$' % A_pred)
    ax.axvline(AcMed, color='g', lw=2, ls=':', label='Clubb head %.0f m$^2$' % AcMed)
    ax.axvspan(A_FIT_MIN, ctr.max(), color='blue', alpha=0.06)
    ax.set_xlabel('drainage area (m$^2$)'); ax.set_ylabel('slope'); ax.set_title(name, fontsize=10)
    ax.legend(fontsize=7)
plt.suptitle('Colluvium rule (Stock & Dietrich): channel head = where valley profile departs ABOVE the fluvial power law')
plt.tight_layout(); plt.savefig('dev/divide_heads/figures/colluvium_rule.png', dpi=125)
print('\nwrote dev/divide_heads/figures/colluvium_rule.png')
