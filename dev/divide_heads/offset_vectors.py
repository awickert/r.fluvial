"""Is the Clubb-head vs topography mismatch a SYSTEMATIC offset (fixable
registration/datum) or SCATTER (benchmark noise)? For each field head, snap to the
nearest DEM valley thalweg (channel cell, area>=T_CH) and record the offset VECTOR
(dE,dN) in metres. Coherent mean vector => systematic; random => scatter.
Reports per site: n, mean offset (dE,dN), |mean|, RMS scatter about the mean,
median snap distance, and the fraction of the scatter explained by the mean
(|mean|^2 / mean(|v|^2)). Quiver figure for MBR + Feather South on the hillshade.
Run: PYTHONPATH=<repo>:<repo>/dev/divide_heads /usr/bin/python3 offset_vectors.py
"""
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LightSource
from scipy.spatial import cKDTree
from rivernetworkx import dreich as D
from site_experiment import read_flt, load_field_heads, SITES

T_CH = 1500.0; MARGIN = 400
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
    zc = z[R0:R1, C0:C1]; X0 = west + C0 * res; Ytop = north - R0 * res
    dem = np.where(np.isfinite(zc), zc, nd).astype(np.float32); field = field[ins]
    filled = D.fill(dem, nd, cellsize=res); fi = D.build_flowinfo(filled, nd, res)
    D.contributing_area(fi)
    ncon, ro, co = fi['ncontrib'], fi['row_of'], fi['col_of']; pxa = res * res
    chan = ncon * pxa >= T_CH
    cx = X0 + (co[chan] + .5) * res; cy = Ytop - (ro[chan] + .5) * res
    dist, idx = cKDTree(np.column_stack([cx, cy])).query(field)
    off = np.column_stack([field[:, 0] - cx[idx], field[:, 1] - cy[idx]])   # head - nearest thalweg (m)
    return cfg['name'], zc, X0, Ytop, res, field, off, dist


print('%-24s  n   mean_dE  mean_dN  |mean|  RMS   med_d  systematic_frac' % 'site')
res_all = []
for key in SITES_ORDER:
    r = analyse(key); res_all.append((key,) + r)
    name, zc, X0, Ytop, res, field, off, dist = r
    mean = off.mean(0); rms = np.sqrt((off ** 2).sum(1).mean())
    frac = (mean ** 2).sum() / (off ** 2).sum(1).mean()      # 1 => pure systematic, ~0 => pure scatter
    print('%-24s %3d  %+7.1f  %+7.1f  %6.1f  %5.1f  %5.1f     %.2f'
          % (name.split(',')[0], len(off), mean[0], mean[1], np.hypot(*mean), rms, np.median(dist), frac))

fig, axes = plt.subplots(1, 2, figsize=(16, 8))
for ax, key in zip(axes, ['mbr', 'feather_s']):
    _, name, zc, X0, Ytop, res, field, off, dist = [x for x in res_all if x[0] == key][0]
    H, W = zc.shape
    ls = LightSource(azdeg=315, altdeg=45)
    hs = ls.hillshade(np.where(np.isfinite(zc), zc, np.nanmin(zc)), vert_exag=2, dx=res, dy=res)
    ax.imshow(hs, cmap='gray', extent=[X0, X0 + W * res, Ytop - H * res, Ytop], origin='upper')
    # arrow from head back to its thalweg (so arrow points along the offset)
    ax.quiver(field[:, 0], field[:, 1], -off[:, 0], -off[:, 1], angles='xy', scale_units='xy', scale=1,
              color='r', width=0.004)
    ax.plot(field[:, 0], field[:, 1], 'o', mfc='none', mec='yellow', ms=7)
    m = off.mean(0)
    ax.set_title('%s  mean offset (%.1f, %.1f) m, |%.1f|; RMS %.1f m'
                 % (name.split(',')[0], m[0], m[1], np.hypot(*m), np.sqrt((off ** 2).sum(1).mean())), fontsize=10)
    ax.set_xlabel('E (m)'); ax.set_ylabel('N (m)')
plt.suptitle('Head -> nearest thalweg offset vectors (systematic offset vs scatter?)')
plt.tight_layout(); plt.savefig('dev/divide_heads/figures/offset_vectors.png', dpi=125)
print('\nwrote dev/divide_heads/figures/offset_vectors.png')
