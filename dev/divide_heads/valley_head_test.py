"""Test the process-domain idea set against the Clubb field channel heads.

Idea set: the VALLEY head V (hillslope->colluvial) is a curvature convergence,
found channel-free & upstream of Clubb's CHANNEL head C (colluvial->fluvial). The
colluvial package V->C should be THIN in gentle (low E*) terrain and THICK in steep
(high E*) terrain. Falsifiable predictions tested here, across all 4 Clubb sites:
  P1  V is upstream of C (A_V < A_C) at every site.
  P2  the offset (A_C/A_V and distance V->C) SCALES with regime E* = |C_HT| L_H/S_c.

Per field head: snap to a channel cell C; walk the flow line up to the crest; V =
the dominant convex->concave change-point of total curvature (Laplacian, smoothed)
-- argmax_i [mean(curv below i) - mean(curv above i)], threshold-free. Then
C_HT = crest curvature, L_H = crest->V distance, E* with assumed S_c=0.8.
Run: PYTHONPATH=<repo>:<repo>/dev/divide_heads /usr/bin/python3 valley_head_test.py
"""
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy.ndimage import gaussian_filter
from scipy.spatial import cKDTree
from rivernetworkx import dreich as D
from site_experiment import read_flt, load_field_heads, SITES

SIGMA = 2.0; SC = 0.8; SITES_ORDER = ['mbr', 'indian', 'feather_s', 'feather_n']


def path_up(fi, ncon, delta, ds, node):
    path = [node]; cur = node
    while True:
        donors = [int(ds[k]) for k in range(delta[cur], delta[cur + 1]) if int(ds[k]) != cur]
        if not donors:
            break
        cur = max(donors, key=lambda d: ncon[d]); path.append(cur)
    return np.array(path[::-1])                          # crest ... node


def valley_head_idx(cv, K=8, frac=0.6):
    """UPPERMOST sustained convex(-)->concave(+) onset (the valley head), per spec:
    first i (from crest, skipping the very tip) where curvature is concave (>0) and
    stays majority-concave over the next K cells. Not the max-contrast split, which
    drifts down into the deepening valley."""
    n = len(cv)
    if n < 8:
        return max(1, n // 2)
    for i in range(2, n - 2):
        j = min(n, i + K)
        if cv[i] > 0 and np.mean(cv[i:j] > 0) >= frac:
            return i
    return n // 2


def analyse(key):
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
    filled = D.fill(dem, nd, cellsize=res); fi = D.build_flowinfo(filled, nd, res)
    D.contributing_area(fi); D.distance_from_outlet(fi)
    ncon, fd, delta, ds = fi['ncontrib'], fi['fd'], fi['delta'], fi['donorstack']; pxa = res * res
    zs = zc.copy(); m = ~np.isfinite(zs); zs[m] = np.nanmean(zc); zs = gaussian_filter(zs, SIGMA)
    lap = (np.gradient(np.gradient(zs, res, axis=0), res, axis=0)
           + np.gradient(np.gradient(zs, res, axis=1), res, axis=1)).ravel()
    chan = ncon * pxa >= 2000; cn = np.where(chan)[0]
    cx = X0 + (fi['col_of'][chan] + .5) * res; cy = Y0 - (fi['row_of'][chan] + .5) * res
    dsnap, cidx = cKDTree(np.column_stack([cx, cy])).query(field)
    rows = []
    for w in [k for k in range(len(field)) if dsnap[k] < 20]:
        fhc = int(cn[cidx[w]]); A_C = ncon[fhc] * pxa
        path = path_up(fi, ncon, delta, ds, fhc)
        if len(path) < 8:
            continue
        cvs = np.convolve(lap[path], np.ones(7) / 7, mode='same')
        vi = valley_head_idx(cvs); V = int(path[vi])
        A_V = ncon[V] * pxa; C_HT = abs(cvs[0]); L_H = fd[path[0]] - fd[V]
        Estar = C_HT * L_H / SC
        rows.append((A_V, A_C, fd[V] - fd[fhc], C_HT, L_H, Estar))
    a = np.array(rows)
    return cfg['name'], a


print('%-24s  n   A_V(med)  A_C(med)  A_C/A_V  dist_VC   C_HT    L_H   E*' % 'site')
res_all = []
for key in SITES_ORDER:
    name, a = analyse(key)
    res_all.append((name, a))
    med = np.median(a, axis=0)
    ratio = np.median(a[:, 1] / a[:, 0])
    print('%-24s %3d  %7.0f  %7.0f   %6.1f   %6.0f  %.3f  %5.0f  %.2f'
          % (name.split(',')[0], len(a), med[0], med[1], ratio, med[2], med[3], med[4], med[5]))

fig, ax = plt.subplots(1, 3, figsize=(18, 6))
cols = plt.cm.viridis(np.linspace(0, 0.9, len(res_all)))
for (name, a), c in zip(res_all, cols):
    ax[0].scatter(a[:, 0], a[:, 1], color=c, alpha=0.6, label=name.split(',')[0])
    ax[1].scatter(a[:, 5], a[:, 1] / a[:, 0], color=c, alpha=0.6, label=name.split(',')[0])
    ax[2].scatter(a[:, 3], a[:, 1] / a[:, 0], color=c, alpha=0.6, label=name.split(',')[0])
lim = [10, 1e5]
ax[0].plot(lim, lim, 'k--', lw=1, label='A_V = A_C (no colluvial reach)')
ax[0].set_xscale('log'); ax[0].set_yscale('log'); ax[0].set_xlim(lim); ax[0].set_ylim(lim)
ax[0].set_xlabel('valley head area A_V (m$^2$)'); ax[0].set_ylabel('field channel head area A_C (m$^2$)')
ax[0].set_title('P1: is V upstream of C? (above 1:1)'); ax[0].legend(fontsize=8)
ax[1].set_xlabel('E* = |C_HT| L_H / S_c'); ax[1].set_ylabel('colluvial package  A_C / A_V')
ax[1].set_yscale('log'); ax[1].set_title('P2a: offset vs E*'); ax[1].legend(fontsize=8)
ax[2].set_xlabel('hilltop curvature |C_HT| (1/m)'); ax[2].set_ylabel('colluvial package  A_C / A_V')
ax[2].set_yscale('log'); ax[2].set_title('P2b: offset vs |C_HT| (channel-free, no length)'); ax[2].legend(fontsize=8)
plt.tight_layout(); plt.savefig('dev/divide_heads/figures/valley_head_test.png', dpi=125)
print('\nwrote dev/divide_heads/figures/valley_head_test.png')
