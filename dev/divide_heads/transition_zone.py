"""TRANSITION-ZONE descriptor -- the deliverable reframed.

The #3 result says the four lenses do NOT agree on one point; they mark DIFFERENT
transitions. So stop forcing a single "valley head" and instead map the ordered
sequence of process-domain boundaries along each first-order valley:

  crest --[hollow]--> upper colluvial --[S-A rollover]--> ... --[convergence]-->
        valley --[channel head]--> fluvial

  FIVE distinct signals (we do NOT assume their order -- we measure it):
    xz      x-z long-profile concavity onset (d2z/ds2 > 0, uppermost)
    lapc    Laplacian curvature sign-change (convex->concave, uppermost)
    sa      S-A rollover (peak of smoothed slope; threshold-hillslope limit)
    tcurv   tangential-curvature channelization (Pelletier, >0.10, uppermost)
    chan    chi-z DrEICH fluvial-incision break

The load-bearing question: is there a CONSISTENT ordered sequence of these markers
along the valley (a real, repeatable transition zone), or do they cross randomly?
We report each marker's median drainage area (which reveals the empirical order),
the per-valley ORDER-CONSISTENCY (fraction of marker pairs whose per-valley order
matches the population-median order), and the zone width (decades of area spanned).

Run: PYTHONPATH=<repo>:<repo>/dev/divide_heads /usr/bin/python3 transition_zone.py [site ...]
"""
import sys
import numpy as np
import domain_engine as DE
from rivernetworkx.dreich import _calculate_channel_head
from internal_validation import vh_xz, vh_curv, _smooth, _uppermost
from catchment_containment import load_clip
from site_experiment import SITES

SITES_ORDER = ['mbr', 'indian', 'feather_s_3dep', 'feather_n_3dep']
T_VALLEY = 5000.0
MIN_N = 10
TCURV_THR = 0.10
MARKERS = ['xz', 'lapc', 'sa', 'tcurv', 'chan']


def markers_of(E, p):
    """Return {name: profile_index or -1} for the five transition signals."""
    n = len(p['node'])
    out = {}
    i = vh_xz(p);    out['xz'] = i if 0 <= i < n else -1               # x-z concavity onset
    i = vh_curv(p);  out['lapc'] = i if 0 <= i < n else -1            # Laplacian concavity onset
    i = DE._sa_rollover(np.asarray(p['area']), np.asarray(p['slope']), n)[0]
    out['sa'] = i if 0 <= i < n else -1                               # S-A slope-peak rollover
    i = _uppermost(_smooth(np.asarray(p['tcurv'])) > TCURV_THR)       # tangential channelization
    out['tcurv'] = i if 0 <= i < n else -1
    ch = int(_calculate_channel_head(list(np.asarray(p['node'])),
                                     np.asarray(p['chi']), np.asarray(p['elev']), 10))
    w = np.where(np.asarray(p['node']) == ch)[0]
    out['chan'] = int(w[0]) if len(w) else -1                         # chi-z channel head
    return out


def analyze(key, make_fig=True):
    dem, nd, res, X0, Y0, field = load_clip(key)
    E = DE.derive(dem, nd, res)
    vals = DE.first_order_valleys(E, T=T_VALLEY)
    rows = []       # per valley: [a_hollow, a_sa, a_conv, a_chan]
    for v in vals:
        p = DE.profile_through(E, v['source'], down_to=v['area_m2'] * 1.05)
        if len(p['node']) < MIN_N:
            continue
        m = markers_of(E, p)
        if any(m[k] < 0 for k in MARKERS):
            continue
        area = np.asarray(p['area'])
        rows.append([area[m[k]] for k in MARKERS])
    A = np.array(rows)                              # (nVal, 5) drainage areas
    if not len(A):
        print('%-14s (no valleys)' % key.replace('_3dep', '')); return None
    med = np.median(A, axis=0)
    order = np.argsort(med)                          # empirical sequence (by median area)
    # per-valley order-consistency: fraction of the C(5,2)=10 marker pairs whose
    # per-valley area order matches the population-median order
    pairs = [(a, b) for a in range(5) for b in range(a + 1, 5)]
    def consist(r):
        return np.mean([(r[i] < r[j]) == (med[i] < med[j]) for i, j in pairs])
    cons = np.mean([consist(r) for r in A])
    width_dec = np.log10(A.max(1) + 1) - np.log10(A.min(1) + 1)     # per-valley zone span
    seq = ' < '.join('%s(%.0f)' % (MARKERS[k], med[k]) for k in order)
    print('%-14s %4d val | empirical order:  %s' % (key.replace('_3dep', ''), len(A), seq))
    print('%18s | order-consistency %.2f | zone width %.2f decades of area'
          % ('', cons, np.median(width_dec)))
    if make_fig:
        _figure(key, E, vals, X0, Y0, field, res)
    return dict(key=key, n=len(A), med=med, order=[MARKERS[k] for k in order],
                consistency=float(cons), width_dec=float(np.median(width_dec)))


def _figure(key, E, vals, X0, Y0, field, res):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from scipy.spatial import cKDTree
    pxa = E['pxa']
    chan = E['ncon'] * pxa >= 2000; cn = np.where(chan)[0]
    cx = X0 + (E['co'][chan] + .5) * res; cy = Y0 - (E['ro'][chan] + .5) * res
    dsnap, cidx = cKDTree(np.column_stack([cx, cy])).query(field)
    good = [k for k in range(len(field)) if dsnap[k] < 20][:4]
    if not good:
        return
    col = dict(xz='#2ca02c', lapc='#8c564b', sa='#ff7f0e', tcurv='#9467bd', chan='#1f77b4')
    fig, axes = plt.subplots(2, len(good), figsize=(4.3 * len(good), 7.2), squeeze=False)
    for j, w in enumerate(good):
        p = DE.profile_through(E, int(cn[cidx[w]]), down_to=max(6000.0, E['ncon'][int(cn[cidx[w]])] * pxa * 1.05))
        m = markers_of(E, p)
        d = np.asarray(p['dist']); z = np.asarray(p['elev'])
        a = np.asarray(p['area']); s = np.asarray(p['slope'])
        ax0, ax1 = axes[0, j], axes[1, j]
        ax0.plot(d, z, 'k-', lw=1)
        ax0.set_title('valley near field head %d' % w, fontsize=8)
        ax0.set_ylabel('elevation (m)' if j == 0 else ''); ax0.set_xlabel('distance from crest (m)')
        ok = np.isfinite(s) & (s > 0) & (a > 0)
        ax1.loglog(a[ok], s[ok], '.', color='0.6', ms=3)
        ax1.set_ylabel('slope' if j == 0 else ''); ax1.set_xlabel('drainage area (m$^2$)')
        for name in MARKERS:
            i = m[name]
            if i < 0:
                continue
            ax0.axvline(d[i], color=col[name], lw=1.6, label=name)
            ax1.axvline(a[i], color=col[name], lw=1.6)
        if j == 0:
            ax0.legend(fontsize=7, loc='upper right')
    plt.suptitle('%s -- transition markers (green=xz, brown=lapc, orange=S-A, purple=tcurv, blue=channel)'
                 % SITES[key]['name'], fontsize=9)
    plt.tight_layout()
    out = 'dev/divide_heads/figures/transition_zone_%s.png' % key
    plt.savefig(out, dpi=110); plt.close()
    print('%18s | wrote %s' % ('', out))


if __name__ == '__main__':
    sites = [a for a in sys.argv[1:] if a in SITES] or SITES_ORDER
    print('TRANSITION-ZONE descriptor  (T=%.0f m2; markers by increasing area)\n' % T_VALLEY)
    for key in sites:
        analyze(key)
        print()
    print('Read: the empirical order is the sequence the five metrics mark (by median')
    print('      area). order-consistency ~1 => that sequence is repeated valley-to-valley')
    print('      (a real, ordered transition zone); ~0.5 => the metrics cross randomly.')
    print('      zone width = decades of drainage area the whole transition spans.')
