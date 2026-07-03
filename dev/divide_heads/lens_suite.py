"""Four-lens channel-head suite -- study them together. On each field-head valley
(bounded at valley scale, as method=divides) place a channel head with each lens,
reusing our prior work, and compare to Clubb's field head across all sites:

  chi-z      : DrEICH chi-z linearity break            (rivernetworkx _calculate_channel_head)
  curvature  : uppermost sustained tangential-curvature > THR (Pelletier/DrEICH)
  S-A        : uppermost sustained FLUVIAL concavity onset (theta_loc>=0.25)   (colluvium-rule lens)
  x-z        : uppermost sustained long-profile concavity onset (d2z/ds2>0)    (profile lens)

Reports median |lens_head - field| (m) per lens per site, and the median lens head
area. THR etc. are first-cut / calibrated -- flagged as the tuned knobs to refine.
Run: PYTHONPATH=<repo>:<repo>/dev/divide_heads /usr/bin/python3 lens_suite.py
"""
import numpy as np
from scipy.spatial import cKDTree
import domain_engine as DE
from rivernetworkx.dreich import _calculate_channel_head
from site_experiment import read_flt, load_field_heads, SITES

SITES_ORDER = ['mbr', 'indian', 'feather_s_3dep', 'feather_n_3dep']
TCURV_THR = 0.10        # tangential-curvature channelization threshold (Pelletier ~0.1 m^-1)
THETA_FLUV = 0.25       # S-A fluvial concavity threshold
SMOOTH = 7


def _smooth(a, k=SMOOTH):
    return np.convolve(np.where(np.isfinite(a), a, 0.0), np.ones(k) / k, mode='same')


def _uppermost(mask, k=6, frac=0.6):
    """uppermost index starting a sustained run of True (mask), else argmax fallback -1."""
    n = len(mask)
    for i in range(1, n):
        j = min(n, i + k)
        if mask[i] and np.mean(mask[i:j]) >= frac:
            return i
    return -1


def heads_all_lenses(p):
    nsq = np.asarray(p['node']); n = len(nsq)
    out = {}
    # chi-z (DrEICH)
    ch = int(_calculate_channel_head(list(nsq), np.asarray(p['chi']), np.asarray(p['elev']), 10))
    out['chi-z'] = int(np.where(nsq == ch)[0][0])
    # curvature (tangential): uppermost sustained tcurv > THR
    tc = _smooth(p['tcurv'])
    i = _uppermost(tc > TCURV_THR)
    out['curvature'] = i if i >= 0 else int(np.nanargmax(tc))
    # S-A: local concavity theta_loc = -dlogS/dlogA; uppermost sustained fluvial
    A = np.asarray(p['area']); S = np.asarray(p['slope'])
    fin = np.isfinite(S) & (S > 0) & (A > 0)
    lA = np.log10(np.where(fin, A, np.nan)); lS = np.log10(np.where(fin, S, np.nan))
    th = np.full(n, np.nan)
    idx = np.where(fin)[0]
    for t in range(1, len(idx) - 1):
        a, b, c = idx[t - 1], idx[t], idx[t + 1]
        if lA[c] != lA[a]:
            th[b] = -(lS[c] - lS[a]) / (lA[c] - lA[a])
    ths = _smooth(np.where(np.isfinite(th), th, 0.0))
    i = _uppermost(ths >= THETA_FLUV)
    out['S-A'] = i if i >= 0 else n // 2
    # x-z: long-profile concavity d2z/ds2 > 0 (concave up = fluvial), uppermost sustained
    d = np.asarray(p['dist']); zz = np.asarray(p['elev'])
    dz = np.gradient(zz, d); d2z = _smooth(np.gradient(dz, d))
    i = _uppermost(d2z > 0)
    out['x-z'] = i if i >= 0 else n // 2
    return out


print('median |lens head - field| (m), and [median lens-head area m2], per site')
print('%-16s   n |   chi-z       curvature       S-A            x-z' % 'site')
LENS = ['chi-z', 'curvature', 'S-A', 'x-z']
for key in SITES_ORDER:
    cfg = SITES[key]
    z, west, north, res, nd = read_flt(cfg['flt']); z = np.where(z == nd, np.nan, z)
    field = load_field_heads(cfg['key'], cfg.get('nfilter')); nr, nc = z.shape
    cr = ((north - field[:, 1]) / res).astype(int); cc = ((field[:, 0] - west) / res).astype(int)
    ins = (cr >= 0) & (cr < nr) & (cc >= 0) & (cc < nc)
    R0, R1 = max(0, cr[ins].min() - 300), min(nr, cr[ins].max() + 300)
    C0, C1 = max(0, cc[ins].min() - 300), min(nc, cc[ins].max() + 300)
    zc = z[R0:R1, C0:C1]; X0, Y0 = west + C0 * res, north - R0 * res
    dem = np.where(np.isfinite(zc), zc, nd).astype(np.float32); field = field[ins]
    E = DE.derive(dem, nd, res)
    chan = E['ncon'] * E['pxa'] >= 2000; cn = np.where(chan)[0]
    cx = X0 + (E['co'][chan] + .5) * res; cy = Y0 - (E['ro'][chan] + .5) * res
    dsnap, cidx = cKDTree(np.column_stack([cx, cy])).query(field)
    good = [k for k in range(len(field)) if dsnap[k] < 20]
    dists = {L: [] for L in LENS}; areas = {L: [] for L in LENS}
    for w in good:
        fhc = int(cn[cidx[w]])
        p = DE.profile_through(E, fhc, down_to=5000.0)
        h = heads_all_lenses(p)
        for L in LENS:
            node = int(p['node'][h[L]])
            dists[L].append(np.hypot(E['ro'][node] - E['ro'][fhc], E['co'][node] - E['co'][fhc]) * res)
            areas[L].append(E['ncon'][node] * E['pxa'])
    cell = '  '.join('%5.0f [%6.0f]' % (np.median(dists[L]), np.median(areas[L])) for L in LENS)
    print('%-16s %3d | %s' % (key.replace('_3dep', ''), len(good), cell))
print('\n(field-head areas: MBR ~2400, Indian ~2850, Feather S ~13900, Feather N ~5600)')
