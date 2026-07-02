"""Phase 2 test: run domain_engine.segment() on the field-head valleys and check the
transitions. Prints valley-head / channel-head areas + confidence, and compares the
channel head (chi-z break) to Clubb's field head. Annotated 3-lens figure:
orange = valley head (hillslope|colluvial), red = channel head (colluvial|fluvial),
green = Clubb field head.
Run: PYTHONPATH=<repo>:<repo>/dev/divide_heads /usr/bin/python3 test_domain_segment.py <site>
"""
import sys
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy.spatial import cKDTree
import domain_engine as DE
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
E = DE.derive(dem, nd, res)
chan = E['ncon'] * E['pxa'] >= 2000; cn = np.where(chan)[0]
cx = X0 + (E['co'][chan] + .5) * res; cy = Y0 - (E['ro'][chan] + .5) * res
dsnap, cidx = cKDTree(np.column_stack([cx, cy])).query(field)
good = [k for k in range(len(field)) if dsnap[k] < 20]

print('  field_m2  valley_head  channel_head  coll_ratio  fluv_theta  CH_conf  |CH-field|_m')
rows = []
for w in good:
    fhc = int(cn[cidx[w]]); fa = E['ncon'][fhc] * E['pxa']
    p = DE.profile_through(E, fhc, down_to=5000.0)         # bound at valley scale T (as method=divides)
    s = DE.segment(E, p)
    chn = s['channel_head_node']
    d_ch_field = np.hypot(E['ro'][chn] - E['ro'][fhc], E['co'][chn] - E['co'][fhc]) * res
    rows.append((fa, s, p, d_ch_field))
    print('  %8.0f  %10.0f  %11.0f  %9.1f  %9.2f  %7.2f  %9.1f'
          % (fa, s['valley_head_area'], s['channel_head_area'], s['colluvial_ratio'],
             s['fluvial_theta'], s['channel_head_conf'], d_ch_field))
A = np.array([[r[0], r[1]['valley_head_area'], r[1]['channel_head_area'], r[1]['fluvial_theta'],
               r[1]['channel_head_conf'], r[3]] for r in rows])
print('  MEDIAN: field %.0f  valley_head %.0f  channel_head %.0f  fluv_theta %.2f  CH_conf %.2f  |CH-field| %.1f m'
      % (np.median(A[:, 0]), np.median(A[:, 1]), np.median(A[:, 2]), np.median(A[:, 3]),
         np.median(A[:, 4]), np.median(A[:, 5])))

sel = good[:4]
fig, axes = plt.subplots(3, len(sel), figsize=(4.2 * len(sel), 10))
for j, w in enumerate(sel):
    fa, s, p, _ = rows[good.index(w)]
    vh, ch = s['valley_head_i'], s['channel_head_i']
    a1, a2, a3 = axes[0, j], axes[1, j], axes[2, j]
    a1.plot(p['dist'], p['elev'], 'k-'); a1.set_title('head %.0f m$^2$' % fa, fontsize=8)
    a1.set_ylabel('x-z elev (m)' if j == 0 else '')
    a2.plot(p['chi'], p['elev'], 'b-'); a2.set_ylabel('chi-z elev' if j == 0 else '')
    ok = np.isfinite(p['slope']) & (p['slope'] > 0)
    a3.loglog(p['area'][ok], p['slope'][ok], 'm.', ms=3); a3.set_ylabel('S-A slope' if j == 0 else '')
    a3.set_xlabel('area (m$^2$)')
    for ax, xd, xc in [(a1, p['dist'], None), (a2, p['chi'], None)]:
        ax.axvline(xd[vh], color='orange', lw=1.5); ax.axvline(xd[ch], color='r', lw=1.5)
        ax.axvline(xd[np.argmin(np.abs(p['area'] - fa))], color='g', lw=1.2, ls=':')
    a3.axvline(p['area'][vh], color='orange', lw=1.5); a3.axvline(p['area'][ch], color='r', lw=1.5)
    a3.axvline(fa, color='g', lw=1.2, ls=':')
plt.suptitle('%s -- domain segmentation (orange=valley head, red=channel head, green=field head)' % cfg['name'])
plt.tight_layout(); plt.savefig('dev/divide_heads/figures/domain_segment_%s.png' % key, dpi=110)
print('  wrote dev/divide_heads/figures/domain_segment_%s.png' % key)
