"""Where does the colluvial->fluvial transition sit, in drainage area -- and is it
above the first-order basin scale? (Are Feather first-order basins fully colluvial?)

Pooled, network-wide slope-area (Stock & Dietrich 2003 style): over ALL valley nodes
(area >= A_MIN) we bin by log-area, take the median slope per bin, and read the local
scaling exponent theta = -dlog(medS)/dlog(A). The colluvial/debris-flow reach is flat
(theta ~ 0-0.2); the fluvial reach is concave (theta ~ 0.4-0.5). The FLUVIAL-ONSET
area = the smallest area at which theta rises to and stays >= FLUV_THETA.

We then compare that onset area to the first-order basin mouth scale (median mouth
area of our divide-delineated first-order valleys) and estimate the Strahler order it
corresponds to via a Horton area ratio (order n mouth ~ first-order x R_A^(n-1)).

Run: PYTHONPATH=<repo>:<repo>/dev/divide_heads /usr/bin/python3 pooled_slope_area.py [site ...]
"""
import sys
import numpy as np
import domain_engine as DE
from catchment_containment import load_clip
from site_experiment import SITES

SITES_ORDER = ['mbr', 'indian', 'feather_s_3dep', 'feather_n_3dep']
A_MIN = 100.0          # focus on valley/channel nodes (m^2)
NBIN = 22
FLUV_THETA = 0.35
R_A = 4.3              # Horton area ratio for the order estimate (typical 3-5)


def pooled(area, slope, a_min=A_MIN, nbin=NBIN):
    ok = np.isfinite(area) & np.isfinite(slope) & (slope > 0) & (area >= a_min)
    a, s = area[ok], slope[ok]
    edges = np.logspace(np.log10(a_min), np.log10(a.max()), nbin + 1)
    ac, ms, cnt = [], [], []
    for i in range(nbin):
        m = (a >= edges[i]) & (a < edges[i + 1])
        if m.sum() >= 20:
            ac.append(np.sqrt(edges[i] * edges[i + 1])); ms.append(np.median(s[m])); cnt.append(int(m.sum()))
    ac, ms = np.array(ac), np.array(ms)
    # local theta = -dlog(medS)/dlog(A), windowed regression over +/-2 bins
    la, ls = np.log10(ac), np.log10(ms)
    th = np.full(len(ac), np.nan)
    for i in range(len(ac)):
        lo, hi = max(0, i - 2), min(len(ac), i + 3)
        if hi - lo >= 3:
            th[i] = -np.polyfit(la[lo:hi], ls[lo:hi], 1)[0]
    return ac, ms, np.array(cnt), th


def analyze(key):
    dem, nd, res, X0, Y0, field = load_clip(key)
    E = DE.derive(dem, nd, res)
    area = E['ncon'] * E['pxa']; slope = E['slope']
    ac, ms, cnt, th = pooled(area, slope)
    # first-order mouth scale
    vals = DE.first_order_valleys(E, T=5000.0)
    fo_mouth = np.median([v['area_m2'] for v in vals]) if vals else np.nan
    amax = area[np.isfinite(area)].max()
    # fluvial onset: smallest binned area with sustained theta >= FLUV_THETA
    fluv_on = np.nan
    for i in range(len(ac)):
        if th[i] >= FLUV_THETA and np.all(th[i:min(len(ac), i + 2)] >= FLUV_THETA - 0.05):
            fluv_on = ac[i]; break

    print('=== %s ===' % SITES[key]['name'])
    print('  clip max area %.2e m2 | first-order mouth (median) %.0f m2' % (amax, fo_mouth))
    print('  area(m2)   medS     theta   n')
    for i in range(len(ac)):
        mark = '  <- rollover' if (i > 0 and ms[i] == ms.max()) else ''
        mark += '  <== FLUVIAL onset' if (np.isfinite(fluv_on) and ac[i] == fluv_on) else ''
        print('  %8.0f  %6.3f  %+5.2f  %5d%s' % (ac[i], ms[i], th[i], cnt[i], mark))
    if np.isfinite(fluv_on) and np.isfinite(fo_mouth):
        order = 1 + np.log(fluv_on / fo_mouth) / np.log(R_A)
        print('  => fluvial onset at %.0f m2 = %.1fx the first-order mouth => ~Strahler order %.1f (R_A=%.1f)'
              % (fluv_on, fluv_on / fo_mouth, order, R_A))
    elif not np.isfinite(fluv_on):
        print('  => theta never reaches %.2f within the clip (max area %.2e m2): NO fluvial signature captured'
              % (FLUV_THETA, amax))
    print()
    return dict(key=key, fluv_on=fluv_on, fo_mouth=fo_mouth, amax=amax)


if __name__ == '__main__':
    sites = [a for a in sys.argv[1:] if a in SITES] or SITES_ORDER
    print('POOLED SLOPE-AREA: colluvial->fluvial transition vs first-order scale\n')
    for key in sites:
        analyze(key)
    print('Read: theta rising from ~0 (colluvial/debris-flow) to ~0.4-0.5 (fluvial) marks')
    print('      the transition. If the FLUVIAL onset area >> first-order mouth area, the')
    print('      first-order basins are fully colluvial and fluvial begins at higher order.')
