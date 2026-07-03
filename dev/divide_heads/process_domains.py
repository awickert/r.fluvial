"""Do the clean curvature markers stand in for the PHYSICALLY-DEFINED transport-law
boundaries -- and do we actually see valley heads, colluvial zones, channel heads?

Process domains are defined by the transport MECHANISM, read from the slope-area
scaling exponent theta_loc = -dlogS/dlogA along each valley profile:
  hillslope  diffusive        S RISES with A   => theta < 0        (rising limb)
  colluvial  debris-flow      S ~ independent  => theta ~ 0..0.2    (Stock&Dietrich)
  fluvial    stream-power     S ~ A^-theta     => theta ~ 0.4..0.5  (concave; chi-z linear)

Physically-defined boundaries (NOT curvature):
  B1  hillslope->colluvial = the S-A slope-peak / rollover (S stops rising) -- the
      process "valley head" (Montgomery & Dietrich).
  B2  colluvial->fluvial   = the chi-z channel head (stream-power signature) -- the
      process "channel head" (DrEICH).

Two questions:
  (1) DO WE SEE THE DOMAINS?  median theta in each reach (expect <0, ~0-0.2, ~0.4-0.5);
      fraction of valleys with theta_hill < theta_coll < theta_fluv, a flat colluvial
      reach (theta_coll < 0.25) and a steep fluvial reach (theta_fluv > 0.35); and the
      colluvial-zone width (does a colluvial domain exist, or hillslope -> fluvial directly?).
  (2) DO CURVATURE MARKERS STAND IN?  for the curvature signals (xz, lapc, tcurv),
      the median log-area offset from B1 and B2 and the cross-valley rank correlation
      (does the marker TRACK the boundary, so it can proxy it with a calibration?).

Run: PYTHONPATH=<repo>:<repo>/dev/divide_heads /usr/bin/python3 process_domains.py [site ...]
"""
import sys
import numpy as np
from scipy.stats import spearmanr
import domain_engine as DE
from transition_zone import markers_of
from catchment_containment import load_clip
from site_experiment import SITES

SITES_ORDER = ['mbr', 'indian', 'feather_s_3dep', 'feather_n_3dep']
T_VALLEY = 5000.0
DOWN_EXT = 3e4         # extend the profile past the mouth to capture the fluvial reach
MIN_N = 12
FLUV_THETA = 0.35     # theta at/above which a reach is "fluvial"
COLL_THETA = 0.25     # theta below which a reach is "flat/colluvial"


def theta_loc(area, slope, half=6):
    """Local S-A scaling exponent theta = -dlogS/dlogA (windowed log-log regression)."""
    la = np.log10(np.clip(np.asarray(area, float), 1, None))
    S = np.where((np.asarray(slope) > 0) & np.isfinite(slope), slope, np.nan)
    ls = np.log10(S)
    th = np.full(len(la), np.nan)
    for i in range(len(la)):
        lo, hi = max(0, i - half), min(len(la), i + half + 1)
        x, y = la[lo:hi], ls[lo:hi]
        ok = np.isfinite(x) & np.isfinite(y)
        if ok.sum() >= 4 and np.ptp(x[ok]) > 0:
            th[i] = -np.polyfit(x[ok], y[ok], 1)[0]
    return th


def analyze(key):
    dem, nd, res, X0, Y0, field = load_clip(key)
    E = DE.derive(dem, nd, res)
    vals = DE.first_order_valleys(E, T=T_VALLEY)
    rec = []
    for v in vals:
        pb = DE.profile_through(E, v['source'], down_to=v['area_m2'] * 1.05)   # bounded: markers
        if len(pb['node']) < MIN_N:
            continue
        m = markers_of(E, pb)
        if any(m[k] < 0 for k in ('sa', 'tcurv', 'lapc', 'xz', 'chan')):
            continue
        ab = np.asarray(pb['area'])
        aB1 = ab[m['sa']]                              # hillslope->colluvial (slope peak)
        aB2 = ab[m['chan']]                            # colluvial->fluvial (chi-z)
        a_xz, a_lapc, a_tcurv = ab[m['xz']], ab[m['lapc']], ab[m['tcurv']]
        # extended profile for regime theta
        pe = DE.profile_through(E, v['source'], down_to=DOWN_EXT)
        ae = np.asarray(pe['area']); se = np.asarray(pe['slope'])
        th = theta_loc(ae, se)
        hill = ae < aB1; coll = (ae >= aB1) & (ae < aB2); fluv = ae >= aB2
        if hill.sum() < 3 or coll.sum() < 2 or fluv.sum() < 3:
            continue
        th_h, th_c, th_f = (np.nanmedian(th[hill]), np.nanmedian(th[coll]), np.nanmedian(th[fluv]))
        # independent fluvial onset from theta (cross-check of the chi-z channel head)
        thm = np.convolve(np.where(np.isfinite(th), th, 0), np.ones(5) / 5, 'same')
        fi = np.where((thm >= FLUV_THETA) & (ae > aB1))[0]
        aB2t = ae[fi[0]] if len(fi) else np.nan
        rec.append((aB1, aB2, a_xz, a_lapc, a_tcurv, th_h, th_c, th_f, aB2t))
    if not rec:
        print('%-14s (no valleys)' % key.replace('_3dep', '')); return None
    R = np.array(rec, float)
    aB1, aB2, a_xz, a_lapc, a_tcurv, th_h, th_c, th_f, aB2t = R.T
    n = len(R)

    # (1) do we see the domains?
    seen = np.mean((th_h < th_c) & (th_c < th_f) & (th_c < COLL_THETA) & (th_f > FLUV_THETA))
    coll_width = np.log10(aB2) - np.log10(aB1)
    has_coll = np.mean(coll_width > 0.3)
    print('%-14s %4d val' % (key.replace('_3dep', ''), n))
    print('  (1) DOMAINS  theta_hill %+.2f  theta_coll %+.2f  theta_fluv %+.2f  (expect <0, 0-0.2, 0.4-0.5)'
          % (np.nanmedian(th_h), np.nanmedian(th_c), np.nanmedian(th_f)))
    print('      regime ordering+signature seen in %.0f%% of valleys | colluvial zone (>0.3 dec) in %.0f%% | med width %.2f dec'
          % (100 * seen, 100 * has_coll, np.nanmedian(coll_width)))
    print('      chi-z channel head vs theta-fluvial onset: median |offset| %.2f decades'
          % np.nanmedian(np.abs(np.log10(aB2) - np.log10(aB2t))))

    # (2) do curvature markers stand in for B1 (valley head) and B2 (channel head)?
    def coincide(marker, boundary):
        off = np.log10(marker) - np.log10(boundary)
        rho = spearmanr(np.log10(marker), np.log10(boundary), nan_policy='omit')[0]
        return np.nanmedian(off), np.nanmedian(np.abs(off)), rho
    print('  (2) COINCIDENCE (median signed off / median |off| decades / rank-corr rho):')
    for nm, mk in (('xz', a_xz), ('lapc', a_lapc), ('tcurv', a_tcurv)):
        s1, a1, r1 = coincide(mk, aB1); s2, a2, r2 = coincide(mk, aB2)
        print('      %-6s vs B1(valley head) %+.2f/%.2f/rho=%+.2f | vs B2(channel head) %+.2f/%.2f/rho=%+.2f'
              % (nm, s1, a1, r1, s2, a2, r2))
    print()
    return dict(key=key, n=n, theta=(np.nanmedian(th_h), np.nanmedian(th_c), np.nanmedian(th_f)),
                seen=float(seen), coll_width=float(np.nanmedian(coll_width)))


if __name__ == '__main__':
    sites = [a for a in sys.argv[1:] if a in SITES] or SITES_ORDER
    print('PROCESS DOMAINS vs curvature markers  (theta from S-A; B1=slope-peak, B2=chi-z)\n')
    for key in sites:
        analyze(key)
    print('Read (1): if theta_hill<0, theta_coll~0-0.2, theta_fluv~0.4-0.5 => the three')
    print('          transport regimes are really present; colluvial% => does that domain exist.')
    print('Read (2): small median |offset| AND high rho => the curvature marker reliably')
    print('          locates that physical boundary (proxy works). High rho w/ constant offset')
    print('          => proxy works after a calibration shift. Low rho => it does NOT stand in.')
