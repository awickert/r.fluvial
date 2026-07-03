"""#3 INTERNAL VALIDATION -- are our structural transitions REAL, by their own
properties, from the DEM alone? No field heads used here (that is #4).

For every divide-delineated first-order valley we ask three questions of the
VALLEY HEAD (the hillslope->valley convergence -- the structural origin):

  A. SHARP        -- does it sit on a genuine edge of the curvature signal, or
                     an arbitrary spot? Score = percentile rank of the local
                     curvature edge-strength at the head among ALL positions on
                     the profile. ~1.0 => the head is at the sharpest point;
                     a null (random position) averages ~0.5 by construction.
  B. REPRODUCIBLE -- does the head move if we perturb the DEM? We re-run the
                     WHOLE pipeline under (i) added vertical noise and (ii) a
                     different smoothing scale, match valleys by source location,
                     and measure how far the head moves (m, and as a fraction of
                     valley length).
  C. CONCORDANT   -- do three independent lenses (curvature convergence, S-A
                     rollover, x-z concavity onset) put the valley head in the
                     same place? Score = median pairwise spread (m) and in
                     log10-area, and spread / valley-length.

A transition that is sharp, reproducible, and cross-lens-concordant is a real
feature of the topography -- which is the claim we need, without any benchmark.

Run: PYTHONPATH=<repo>:<repo>/dev/divide_heads /usr/bin/python3 internal_validation.py [site ...] [--nnoise N] [--noise SD]
"""
import sys
import numpy as np
from scipy.spatial import cKDTree
import domain_engine as DE
from site_experiment import read_flt, load_field_heads, SITES

SITES_ORDER = ['mbr', 'indian', 'feather_s_3dep', 'feather_n_3dep']
T_VALLEY = 5000.0          # valley scale (m^2); the density-matched scale across sites
NOISE_SD = 0.15            # added vertical noise (m) ~ LiDAR bare-earth error
SIGMAS = (1.0, 2.0, 2.5)   # alternative smoothing scales vs the 1.5 default
MIN_N = 8                  # skip valleys with too few profile nodes


def _smooth(a, k=7):
    return np.convolve(np.where(np.isfinite(a), a, 0.0), np.ones(k) / k, mode='same')


def _uppermost(mask, k=6, frac=0.6):
    n = len(mask)
    for i in range(1, n):
        j = min(n, i + k)
        if mask[i] and np.mean(mask[i:j]) >= frac:
            return i
    return -1


# ---- the three valley-head lenses (all target the hillslope->valley convergence)
def vh_curv(p):
    """Uppermost sustained convex(-)->concave(+) curvature onset (structural head)."""
    return DE._uppermost_convergence(np.asarray(p['curv']), len(p['node']))


def vh_sa(p):
    """S-A rollover: peak of smoothed slope (hillslope->colluvial steepening limit)."""
    return DE._sa_rollover(np.asarray(p['area']), np.asarray(p['slope']), len(p['node']))[0]


def vh_xz(p):
    """x-z long-profile concavity onset (d2z/ds2 > 0), uppermost sustained."""
    d = np.asarray(p['dist']); z = np.asarray(p['elev'])
    dz = np.gradient(z, d); d2z = _smooth(np.gradient(dz, d))
    i = _uppermost(d2z > 0)
    return i if i >= 0 else len(z) // 3


def valley_profiles(E, T=T_VALLEY):
    """One profile per first-order valley (crest -> mouth). Returns list of dicts."""
    vals = DE.first_order_valleys(E, T=T)
    res = E['res']; out = []
    for v in vals:
        p = DE.profile_through(E, v['source'], down_to=v['area_m2'] * 1.01)
        if len(p['node']) < MIN_N:
            continue
        src = int(v['source'])
        out.append(dict(p=p, src_xy=(E['co'][src] * res, -E['ro'][src] * res),
                        length=float(np.nanmax(p['dist']))))
    return out


def head_xy(E, p, i):
    node = int(p['node'][i]); res = E['res']
    return np.array([E['co'][node] * res, -E['ro'][node] * res])


# ------------------------------------------------------------------ A. sharpness
def sharpness_rank(p, i):
    """Percentile rank of curvature edge-strength at index i among all positions."""
    c = _smooth(np.asarray(p['curv']))
    edge = np.abs(np.gradient(c))               # |d curv / d index| = edge strength
    edge = edge[np.isfinite(edge)]
    if len(edge) < 4 or i >= len(edge):
        return np.nan
    return float(np.mean(edge <= edge[i]))      # 1.0 => sharpest point on the profile


# ------------------------------------------------------------- C. cross-lens concordance
def concordance(E, p):
    """Spread of the three valley-head lenses: (meters, log10-area decades, frac of length)."""
    idx = [vh_curv(p), vh_sa(p), vh_xz(p)]
    xy = np.array([head_xy(E, p, i) for i in idx])
    area = np.asarray(p['area'])
    la = np.log10(np.clip([area[i] for i in idx], 1, None))
    d = [np.hypot(*(xy[a] - xy[b])) for a in range(3) for b in range(a + 1, 3)]
    ln = float(np.nanmax(p['dist'])) or 1.0
    return float(np.median(d)), float(la.max() - la.min()), float(np.median(d) / ln)


# ----------------------------------------------------------- B. reproducibility
def perturbed_heads(dem, nd, res, sigma=1.5, noise_sd=0.0, seed=0):
    """Re-run the pipeline (optionally + noise, + sigma) and return per-valley
    (source_xy, head_xy) for the curvature valley head."""
    d = dem.copy()
    if noise_sd > 0:
        rng = np.random.default_rng(seed)
        m = (d != nd)
        d = d.astype(np.float32)
        d[m] = d[m] + rng.normal(0, noise_sd, size=m.sum()).astype(np.float32)
    E = DE.derive(d, nd, res, sigma=sigma)
    out = []
    for vp in valley_profiles(E):
        out.append((np.array(vp['src_xy']), head_xy(E, vp['p'], vh_curv(vp['p']))))
    return out


def reproducibility(res, ref, ref_head, perts):
    """Match each reference valley to a perturbed one by SOURCE location (identity-
    preserving), then measure how far its valley head moved. `perts` is a list of
    perturbed-head lists. Returns (median_disp_m, p90_disp_m, median_frac, unmatched)."""
    ref_src = np.array([vp['src_xy'] for vp in ref])
    ref_head = np.asarray(ref_head)
    ref_len = np.array([vp['length'] for vp in ref])
    disp, frac, unmatched = [], [], 0
    for pert in perts:
        if not pert:
            continue
        psrc = np.array([s for s, _ in pert]); phead = np.array([h for _, h in pert])
        tree = cKDTree(psrc)
        dsrc, j = tree.query(ref_src)
        for k in range(len(ref)):
            if dsrc[k] > 8.0:                    # source must persist within ~a few cells
                unmatched += 1; continue
            dd = float(np.hypot(*(ref_head[k] - phead[j[k]])))
            disp.append(dd); frac.append(dd / max(ref_len[k], 1.0))
    tot = len(disp) + unmatched
    return (float(np.median(disp)) if disp else np.nan,
            float(np.percentile(disp, 90)) if disp else np.nan,
            float(np.median(frac)) if frac else np.nan,
            unmatched / tot if tot else np.nan)


def load_clip(key):
    cfg = SITES[key]
    z, west, north, res, nd = read_flt(cfg['flt']); z = np.where(z == nd, np.nan, z)
    field = load_field_heads(cfg['key'], cfg.get('nfilter')); nr, nc = z.shape
    cr = ((north - field[:, 1]) / res).astype(int); cc = ((field[:, 0] - west) / res).astype(int)
    ins = (cr >= 0) & (cr < nr) & (cc >= 0) & (cc < nc)
    R0, R1 = max(0, cr[ins].min() - 300), min(nr, cr[ins].max() + 300)
    C0, C1 = max(0, cc[ins].min() - 300), min(nc, cc[ins].max() + 300)
    zc = z[R0:R1, C0:C1]
    return np.where(np.isfinite(zc), zc, nd).astype(np.float32), nd, res


if __name__ == '__main__':
    argv = sys.argv[1:]
    nnoise = 8; noise_sd = NOISE_SD
    if '--nnoise' in argv:
        nnoise = int(argv[argv.index('--nnoise') + 1])
    if '--noise' in argv:
        noise_sd = float(argv[argv.index('--noise') + 1])
    sites = [a for a in argv if a in SITES] or SITES_ORDER

    print('#3 INTERNAL VALIDATION  (T=%.0f m2, noise=%.2f m x%d reps, sigmas=%s vs 1.5)'
          % (T_VALLEY, noise_sd, nnoise, SIGMAS))
    print('%-14s  nVal | SHARP rank(head/rand) | REPRO med/p90 m  frac.len  unmatched | CONCORD med_m  decades  /len'
          % 'site')
    for key in sites:
        dem, nd, res = load_clip(key)
        E = DE.derive(dem, nd, res)
        ref = valley_profiles(E)
        if not ref:
            print('%-14s  (no valleys)' % key.replace('_3dep', '')); continue
        # A. sharpness at head vs at a random profile position (null)
        rng = np.random.default_rng(0)
        s_head = [sharpness_rank(vp['p'], vh_curv(vp['p'])) for vp in ref]
        s_rand = [sharpness_rank(vp['p'], rng.integers(1, len(vp['p']['node']) - 1)) for vp in ref]
        # cache reference head xy for reproducibility matching
        head_xy_cached = [head_xy(E, vp['p'], vh_curv(vp['p'])) for vp in ref]
        # C. concordance
        con = [concordance(E, vp['p']) for vp in ref]
        con = np.array(con)
        # B. reproducibility -- noise ensemble + sigma ensemble
        perts = [perturbed_heads(dem, nd, res, noise_sd=noise_sd, seed=s) for s in range(nnoise)]
        perts += [perturbed_heads(dem, nd, res, sigma=sg) for sg in SIGMAS]
        med, p90, fr, un = reproducibility(res, ref, head_xy_cached, perts)
        print('%-14s  %4d | %.2f / %.2f          | %6.1f /%5.1f   %.3f     %.2f      | %6.1f      %.2f     %.3f'
              % (key.replace('_3dep', ''), len(ref),
                 np.nanmedian(s_head), np.nanmedian(s_rand),
                 med, p90, fr, un,
                 np.nanmedian(con[:, 0]), np.nanmedian(con[:, 1]), np.nanmedian(con[:, 2])), flush=True)
    print('\nRead: SHARP head-rank >> rand-rank (=0.5) => heads sit on real curvature edges.')
    print('      REPRO small med/p90 and frac.len => valley-head map is stable under DEM perturbation.')
    print('      CONCORD small med_m / few decades => the three lenses agree on the valley head.')
