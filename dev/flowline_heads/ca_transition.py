"""Is there a colluvial-to-alluvial transition on the long profiles, downstream
of the 50/50 heads? (Andy, 22 November 2026.) Exploratory: every method below
returns a number on every profile, so a number alone is not a transition; the
same script is run on a synthetic landscape of stream power and diffusion
only (no colluvial process) and the two outputs are read side by side.

Inputs (none is written to): OUT, the output directory of
ca_heads_profiles.py (heads.csv, profiles.npz); FIELD (optional), the
field-mapped channel heads (easting,northing; one header line).

SETS of heads, each run through everything:
  all       every head of heads.csv.
  proposed  tip8 = 1 and stays3 = 1 (heads.csv: an upper end of the 50/50
            line as drawn, whose D8 path stays on the fluvial side, by the
            3 x 3 largest a_line, down to A_STOP). A PROPOSAL, not a filter
            applied silently.
The REACH of a profile is its cells from the head (included) down to its
last cell. Elevation is `z` (the pit-filled DEM the heads were found on).

(a) Slope against drainage area.
    STACK: the reach cells of a set, each cell once however many profiles
    pass through it; slope is slope_w<W> (the drop over W m down the D8
    path). In bins of log10 A, BINS per decade: cells, the median and
    quartiles of slope, and theta = -d log10(median slope) / d log10(A)
    between the bin and the next. A straight power law has one theta. Also
    the median of k_sn = slope (A / A_0)^m, the local dz/dchi: constant
    where z is straight against ordinary chi.
    STACK BREAK: over the stack's cells with A from A_LO to A_STOP = 5e4 m^2
    (beyond it the stack holds only the profiles' last cells), log10 slope
    against log10 A is fitted by least squares with one line and with two
    lines joined at a break A*; A* is searched on a grid of BREAK_STEP in
    log10 A, no nearer than BREAK_MARGIN (in log10 A) to either end.
    Printed: A*, theta on each side, and the RMS misfit in log10 slope of
    one line and of two. As with (b), two lines always fit at least as well:
    the control says what a landscape without a colluvial reach returns.
    (A first version took A_LO from the data, as the bin of largest median
    slope; the Mid Bailey Run stack has two humps, one of them the side
    cells of threads at A < 100 m^2, and the rule picked that one. Dropped.)
    WHERE A* IS: per profile, the first reach cell with A >= A* (A* of the
    set's default stack break): its distance below the head, and A there
    over A at the cell above it (a large ratio: A* is passed at a
    confluence). With FIELD, the same distance measured from the field head
    on the LONGEST profile of (d).
    PER PROFILE: log10 slope_w against log10 A over the reach, one line, and
    two lines that are not made to join (split with at least MIN_SEG of path
    in cells either side, least total squared misfit): theta above and below
    the split. Drainage area steps at confluences, so few profiles have many
    distinct areas; this is weak and is given for completeness.
(b) Elevation against chi over the reach, with ordinary chi and with chi_D
    (chi with diffusion: in a landscape of stream power and diffusion alone,
    z against chi_D is one line through the head, so a bend in chi_D is
    something those two do not explain).
    TWO LINES: as in (a), not made to join; the split is the candidate
    transition. Printed: where it is (path distance below the head, D8 area),
    RATIO = slope of the upper line / slope of the lower (> 1: the upper
    reach is steeper than the lower one's law), and GAIN = 1 - SSE(two lines)
    / SSE(one line). Two lines always fit at least as well as one, so GAIN
    > 0 and a split exist on every profile, transition or none.
    EXCESS: one line fitted to the lowest LOW_FRAC of the reach's cells and
    extended up to the head; excess = (z at the head) - (the line there),
    over the reach's drop. > 0: the head stands above the lower reach's law.
    ARCH: the residuals of ONE line over the reach, over the reach's drop,
    against the position in chi (0 at the last cell, 1 at the head), in 10
    bins: the median over profiles of each profile's mean residual in the
    bin. A straight profile gives zeros; a steeper upper reach gives negative
    values in the middle and positive ones at both ends.
(c) A descriptor only: the reach cell below which slope_w<W> stays under S_C
    all the way down ("last crossing"), for S_C in S_CS; its distance below
    the head and its D8 area. S_CS are round gradients bracketing where
    debris flows are said to stop running and to deposit (about 0.03-0.10;
    Stock and Dietrich, 2003, FROM MEMORY, UNVERIFIED), not measurements
    from this site.
(d) The field heads (if FIELD is given). A field head is put on the set's
    profiles only if a reach cell of the set lies within SNAP of it: the
    nearest such cell. Failing that, if a cell above a head (crest to head)
    lies within SNAP, the nearest of those (the field head is then above the
    50/50 head). Otherwise it is not used. For every profile through the
    snapped cell: the field head's distance below the 50/50 head, and the
    two-line chi_D split's distance below the field head. Per field head the
    profile used is LONGEST (the profile on which the field head is farthest
    below the 50/50 head: the main stem by length) and, separately,
    SHORTEST. Beside the share of splits within 10, 20, 30 m of the field
    head is the same share for a split placed at random among the cells the
    method could have chosen (uniformly; computed exactly), the comparison
    that says whether the split knows where the field head is.

Choices, each a PROPOSAL; the tables are repeated with each halved and
doubled, the others held:
  MIN_SEG  = 20 m   least path either side of a split (in cells: MIN_SEG / dx)
  W        = 10 m   the slope window (stored by ca_heads_profiles.py)
  BINS     = 4      bins per decade of drainage area in the stack
  LOW_FRAC = 0.5    the "lowest part" of the reach for EXCESS (0.25, 0.5, 1)
  SNAP     = 10 m   (the task's)
  A_LO     = 1000 m^2  the stack break's smallest area (= A_0; it has to
             lie past the roll-over of the stack)
  BREAK_STEP = 0.05, BREAK_MARGIN = 0.25 (log10 A; the stack break's grid;
             not varied)
A profile enters a two-line fit only if its reach has at least 2 MIN_SEG / dx
cells (and, for log slope, that many cells with a finite positive slope_w);
how many do is printed every time.

Written to OUT: transition.csv (per head, at the default choices; columns
defined in the output) and, with FIELD, field_heads.csv.

    python3 dev/flowline_heads/ca_transition.py OUT [FIELD]
"""
import os
import sys

import numpy as np
from scipy.spatial import cKDTree

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.dirname(os.path.dirname(HERE)))
import hillslope_channel_split as hs  # noqa: E402

MIN_SEG = 20.0      # m
W = 10.0            # m
BINS = 4            # per decade
LOW_FRAC = 0.5
SNAP = 10.0         # m
BREAK_STEP, BREAK_MARGIN = 0.05, 0.25   # log10 A
A_STOP = 5e4        # m^2, ca_heads_profiles.py's
A_LO = 1000.0       # m^2
S_CS = (0.20, 0.10, 0.05, 0.03)
Q = (10, 25, 50, 75, 90)


def pct(v, q=Q):
    v = np.asarray(v, float)
    v = v[np.isfinite(v)]
    if v.size == 0:
        return ' '.join(['nan'] * len(q))
    return ' '.join('%.3g' % t for t in np.percentile(v, q))


def two_lines(x, y, min_cells):
    """One line and the best two unjoined lines of y on x (x, y in profile
    order, upper end first). Returns (k, sse1, sse2, slope_up, slope_dn,
    slope_one); cells [0, k) are the upper line. k = -1 if too short."""
    n = x.size
    if n < 2 * min_cells:
        return -1, np.nan, np.nan, np.nan, np.nan, np.nan
    xc, yc = x - x.mean(), y - y.mean()
    up, b_up = hs._sse_prefix(xc, yc)
    dn, b_dn = hs._sse_prefix(xc[::-1], yc[::-1])
    i = np.arange(min_cells, n - min_cells + 1)
    tot = up[i] + dn[n - i]
    k = int(i[np.argmin(tot)])
    return k, up[n], up[k] + dn[n - k], b_up[k], b_dn[n - k], b_up[n]


def load(out):
    p = np.load(os.path.join(out, 'profiles.npz'))
    h = np.genfromtxt(os.path.join(out, 'heads.csv'), delimiter=',', names=True)
    return {k: p[k] for k in p.files}, h


def stack(p, sel, w, bins, label):
    """(a) the stacked slope-area table over the unique reach cells of the
    profiles in ``sel``. Returns the table rows."""
    start, kh = p['start'], p['k_head']
    cells = np.concatenate([np.arange(start[i] + kh[i], start[i + 1]) for i in sel])
    _, first = np.unique(p['node'][cells], return_index=True)
    cells = cells[first]
    A, S = p['area'][cells].astype(float), p['slope_w%g' % w][cells].astype(float)
    ok = np.isfinite(S)
    print('  %s: reach cells, each once: %d; with a slope_w%g (the path goes on %g m): %d; '
          'of those with slope <= 0: %d' % (label, cells.size, w, w, ok.sum(), (S[ok] <= 0).sum()))
    A, S = A[ok], S[ok]
    lo = np.floor(np.log10(A.min()) * bins) / bins
    edges = 10 ** np.arange(lo, np.log10(A.max()) + 1.0 / bins, 1.0 / bins)
    rows = []
    for e0, e1 in zip(edges[:-1], edges[1:]):
        m = (A >= e0) & (A < e1)
        if m.sum() == 0:
            continue
        rows.append((e0, e1, m.sum(), np.median(A[m])) + tuple(np.percentile(S[m], [25, 50, 75]))
                    + (np.median(S[m] * (A[m] / hs.A_0) ** hs.M_OVER_N),))
    rows = np.array(rows)
    with np.errstate(invalid='ignore', divide='ignore'):
        theta = -np.diff(np.log10(rows[:, 5])) / np.diff(np.log10(rows[:, 3]))
    print('    columns: bin of D8 area [m^2]; cells; median area [m^2]; slope 25th, median, '
          '75th; theta to the next bin; median k_sn')
    for r, t in zip(rows, np.r_[theta, np.nan]):
        print('    %8.0f-%-8.0f %7d %9.0f  %.4f %.4f %.4f  %6.2f  %.4f'
              % (r[0], r[1], r[2], r[3], r[4], r[5], r[6], t, r[7]))
    a_star = None
    for a_lo in (A_LO, A_LO / 2, A_LO * 2):
        b = stack_break(A, S, a_lo)
        a_star = b if a_star is None else a_star
    return rows, a_star


def stack_break(A, S, a_peak):
    m = (A >= a_peak) & (A <= A_STOP) & (S > 0)
    la, ls = np.log10(A[m]), np.log10(S[m])
    one = np.polyfit(la, ls, 1)
    rms1 = np.sqrt(np.mean((ls - np.polyval(one, la)) ** 2))
    best = None
    for b in np.arange(la.min() + BREAK_MARGIN, la.max() - BREAK_MARGIN + 1e-9, BREAK_STEP):
        G = np.column_stack((np.ones(la.size), np.minimum(la - b, 0), np.maximum(la - b, 0)))
        c, *_ = np.linalg.lstsq(G, ls, rcond=None)
        rms = np.sqrt(np.mean((ls - G @ c) ** 2))
        if best is None or rms < best[0]:
            best = (rms, b, -c[1], -c[2])
    if best is None:
        print('    STACK BREAK: the range from A_LO = %.0f m^2 to A_STOP is too short' % a_peak)
        return np.nan
    print('    STACK BREAK: A_LO = %.0f m^2; cells from there to A_STOP: %d; one line: theta '
          '%.2f, RMS %.3f (log10 slope); two joined lines: A* = %.0f m^2, theta %.2f for '
          'A < A*, %.2f for A > A*, RMS %.3f'
          % (a_peak, m.sum(), -one[0], rms1, 10 ** best[1], best[2], best[3], best[0]))
    return 10 ** best[1]


def where_astar(p, sel, a_star, label, frows=None):
    start, kh = p['start'], p['k_head']
    d, jump, at_head = np.full(len(sel), np.nan), np.full(len(sel), np.nan), 0
    for j, i in enumerate(sel):
        s = slice(start[i] + kh[i], start[i + 1])
        A = p['area'][s]
        k = np.flatnonzero(A >= a_star)
        if k.size:
            d[j] = p['dist'][s][k[0]]
            at_head += k[0] == 0
            if k[0] > 0:
                jump[j] = A[k[0]] / A[k[0] - 1]
    g = np.isfinite(d)
    print('  %s, WHERE A* = %.0f m^2 IS: profiles whose reach has a cell with A >= A*: %d of '
          '%d; whose head already has: %d; distance below the head [m]: %s; A there over A '
          'one cell above: %s; share of those ratios above 2: %.2f'
          % (label, a_star, g.sum(), len(sel), at_head, pct(d), pct(jump),
             np.nanmean(jump[np.isfinite(jump)] > 2)))
    if frows is not None:
        on = frows[:, 3] == 1
        row_of_sel = np.full(len(kh), -1)
        row_of_sel[sel] = np.arange(len(sel))
        dd = d[row_of_sel[frows[on, 8].astype(int)]] - frows[on, 9]
        print('    field heads on a reach (%d), LONGEST profile: A* cell below the field head '
              '[m] (negative: the field head is below it): %s; share with the field head '
              'above the A* cell: %.2f; A at the field head over A*: %s'
              % (on.sum(), pct(dd), np.nanmean(dd > 0), pct(frows[on, 5] / a_star)))
    return d


def per_profile(p, sel, min_seg, w, low_frac):
    """(a) per profile, (b) and (c) for the profiles in ``sel``. One row per
    profile; columns named in COLS."""
    start, kh, dx = p['start'], p['k_head'], float(p['dx'])
    mc = max(2, int(round(min_seg / dx)))
    rows = np.full((len(sel), len(COLS)), np.nan)
    arch = np.full((len(sel), 2, 10), np.nan)
    for j, i in enumerate(sel):
        s = slice(start[i] + kh[i], start[i + 1])
        z = p['z'][s].astype(float)
        d = p['dist'][s].astype(float)
        A = p['area'][s].astype(float)
        n = z.size
        drop = z[0] - z[-1]
        row = rows[j]
        row[0], row[1], row[2] = n, d[-1], drop
        for c, name in enumerate(('chi', 'chi_D')):
            x = p[name][s].astype(float)
            k, s1, s2, bu, bd, b1 = two_lines(x, z, mc)
            o = 3 + 9 * c
            if k >= 0 and drop > 0:
                # the split: cell k is the first of the lower line
                row[o:o + 7] = (d[k], A[k], bu / bd if bd > 0 else np.nan,
                                1 - s2 / s1 if s1 > 0 else np.nan,
                                np.sqrt(s1 / n), np.sqrt(s2 / n), b1)
            if n >= 2 * mc and drop > 0:
                m = max(2, int(round(low_frac * n)))
                xl, zl = x[n - m:], z[n - m:]
                vx = ((xl - xl.mean()) ** 2).sum()
                if vx > 0:
                    b = ((xl - xl.mean()) * (zl - zl.mean())).sum() / vx
                    row[o + 7] = (z[0] - (zl.mean() + b * (x[0] - xl.mean()))) / drop
                    row[o + 8] = b
                # arch: residual of one line over the reach
                xc = x - x.mean()
                if (xc * xc).sum() > 0 and x[0] > x[-1]:
                    res = (z - z.mean() - b1 * xc) / drop
                    xi = np.minimum(((x - x[-1]) / (x[0] - x[-1]) * 10).astype(int), 9)
                    cnt = np.bincount(xi, minlength=10)
                    with np.errstate(invalid='ignore'):
                        arch[j, c] = np.bincount(xi, weights=res, minlength=10) / cnt
        # (a) per profile
        S = p['slope_w%g' % w][s].astype(float)
        ok = np.isfinite(S) & (S > 0)
        if ok.sum() >= 2 * mc and np.unique(A[ok]).size >= 4:
            la, ls = np.log10(A[ok]), np.log10(S[ok])
            k, s1, s2, bu, bd, b1 = two_lines(la, ls, mc)
            row[21:26] = (-b1, -bu, -bd, d[ok][k], A[ok][k])
        # (c) last crossing of each S_C
        fin = np.isfinite(S)
        for c, sc in enumerate(S_CS):
            above = np.flatnonzero(fin & (S >= sc))
            if fin.sum() == 0:
                continue
            kk = above[-1] + 1 if above.size else 0
            if kk < n and fin[kk]:
                row[26 + 2 * c], row[27 + 2 * c] = d[kk], A[kk]
    return rows, arch


COLS = (['n_reach', 'L_reach', 'drop']
        + ['%s_%s' % (c, v) for c in ('chi', 'chiD')
           for v in ('split_d', 'split_A', 'ratio', 'gain', 'rms1', 'rms2', 'k_one',
                     'excess', 'k_low')]
        + ['theta_one', 'theta_up', 'theta_dn', 'sa_split_d', 'sa_split_A']
        + ['%s_%g' % (v, sc) for sc in S_CS for v in ('cross_d', 'cross_A')])
COLDEF = {
    'n_reach': 'cells of the reach (head to last cell)',
    'L_reach': 'path length of the reach [m]',
    'drop': 'z at the head minus z at the last cell [m]',
    'split_d': 'two-line split: path distance below the head of the first cell of the '
               'lower line [m]',
    'split_A': 'D8 area at that cell [m^2]',
    'ratio': 'slope of the upper line / slope of the lower line (dz/dchi)',
    'gain': '1 - SSE(two lines) / SSE(one line)',
    'rms1': 'RMS misfit of one line over the reach [m]',
    'rms2': 'RMS misfit of the two lines [m]',
    'k_one': 'slope dz/dchi of the one line',
    'excess': '(z at the head - the lower line extended to the head) / drop; the lower '
              'line is fitted to the lowest LOW_FRAC of the reach cells',
    'k_low': 'slope dz/dchi of that lower line',
    'theta_one': 'minus the slope of log10 slope_w on log10 A over the reach, one line',
    'theta_up': 'the same above the two-line split in log slope-log area',
    'theta_dn': 'the same below it',
    'sa_split_d': 'that split: path distance below the head [m]',
    'sa_split_A': 'D8 area there [m^2]',
    'cross_d': 'last crossing: path distance below the head of the first reach cell from '
               'which slope_w stays below S_C to the end [m] (0: already below at the head; '
               'nan: never below, or no slope_w at the head)',
    'cross_A': 'D8 area there [m^2]',
}


def summarize(t, label, brief=False):
    c = {name: t[:, k] for k, name in enumerate(COLS)}
    n = len(t)
    for name in ('chi', 'chiD'):
        g = np.isfinite(c[name + '_split_d'])
        print('  %s, z against %s: %d of %d profiles have a reach long enough for two lines'
              % (label, 'chi' if name == 'chi' else 'chi_D', g.sum(), n))
        if g.sum() == 0:
            continue
        r_, gn = c[name + '_ratio'][g], c[name + '_gain'][g]
        print('    split below the head [m] (10th 25th median 75th 90th): %s; as a share of '
              'the reach: %s' % (pct(c[name + '_split_d'][g]),
                                 pct(c[name + '_split_d'][g] / c['L_reach'][g])))
        print('    D8 area at the split [m^2]: %s' % pct(c[name + '_split_A'][g]))
        print('    RATIO upper / lower slope: %s; share of profiles with RATIO > 1: %.2f; '
              '> 1.5: %.2f; > 2: %.2f; < 1/1.5: %.2f; < 1/2: %.2f'
              % (pct(r_), np.nanmean(r_ > 1), np.nanmean(r_ > 1.5), np.nanmean(r_ > 2),
                 np.nanmean(r_ < 1 / 1.5), np.nanmean(r_ < 0.5)))
        print('    GAIN: %s' % pct(gn))
        print('    RMS misfit [m], one line: %s; two lines: %s; one line over the drop: %s'
              % (pct(c[name + '_rms1'][g]), pct(c[name + '_rms2'][g]),
                 pct(c[name + '_rms1'][g] / c['drop'][g])))
        e = c[name + '_excess']
        print('    EXCESS at the head over the drop (%d profiles): %s; share > 0: %.2f; '
              '> 0.1: %.2f; < -0.1: %.2f'
              % (np.isfinite(e).sum(), pct(e), np.nanmean(e[np.isfinite(e)] > 0),
                 np.nanmean(e[np.isfinite(e)] > 0.1), np.nanmean(e[np.isfinite(e)] < -0.1)))
    if brief:
        return
    g = np.isfinite(c['theta_one'])
    print('  %s, log slope_w against log A per profile: %d of %d profiles (reach long enough, '
          'and at least 4 distinct areas)' % (label, g.sum(), n))
    if g.sum():
        print('    theta, one line: %s; above the split: %s; below: %s; split below the head '
              '[m]: %s; D8 area there [m^2]: %s'
              % (pct(c['theta_one']), pct(c['theta_up']), pct(c['theta_dn']),
                 pct(c['sa_split_d']), pct(c['sa_split_A'])))
    for sc in S_CS:
        d, a = c['cross_d_%g' % sc], c['cross_A_%g' % sc]
        g = np.isfinite(d)
        print('  %s, slope_w stays below %.2f: %d of %d profiles have such a cell; at the head '
              'already: %d; distance below the head [m]: %s; D8 area there [m^2]: %s'
              % (label, sc, g.sum(), n, (d[g] == 0).sum(), pct(d[g]), pct(a[g])))


def print_arch(arch, label):
    for c, name in enumerate(('chi', 'chi_D')):
        ok = np.isfinite(arch[:, c, :]).any(axis=1)
        med = np.nanmedian(arch[ok, c, :], axis=0) if ok.any() else np.full(10, np.nan)
        print('  %s, ARCH in %s (%d profiles), bins from the last cell (left) to the head '
              '(right): %s' % (label, name, ok.sum(), ' '.join('%+.3f' % v_ for v_ in med)))


def field_heads(p, h, sel, t, field, label, out=None):
    start, kh = p['start'], p['k_head']
    pid = np.repeat(np.arange(len(kh)), np.diff(start))
    pos = np.arange(pid.size)
    insel = np.zeros(len(kh), bool)
    insel[sel] = True
    below = (pos >= (start[:-1] + kh)[pid]) & insel[pid]
    above = ~(pos >= (start[:-1] + kh)[pid]) & insel[pid]
    xy = np.column_stack((p['x'], p['y']))
    row_of_sel = np.full(len(kh), -1)
    row_of_sel[sel] = np.arange(len(sel))
    c = {name: t[:, k] for k, name in enumerate(COLS)}
    mc = max(2, int(round(MIN_SEG / float(p['dx']))))
    rows = []
    n_below = n_above = 0
    for f, (fx, fy) in enumerate(field):
        how = 0
        for mask, code in ((below, 1), (above, -1)):
            idx = pos[mask]
            dd, ii = cKDTree(xy[idx]).query((fx, fy))
            if dd <= SNAP:
                how = code
                cell = idx[ii]
                break
        if how == 0:
            rows.append([f, fx, fy, 0] + [np.nan] * 13)
            continue
        n_below += how == 1
        n_above += how == -1
        through = pos[(p['node'] == p['node'][cell]) & insel[pid]]
        pr = pid[through]
        dfh = p['dist'][through].astype(float)           # field head below the 50/50 head
        res = []
        for which in (np.argmax(dfh), np.argmin(dfh)):
            i, r = pr[which], row_of_sel[pr[which]]
            sd = c['chiD_split_d'][r]
            # share of the allowed splits within 10, 20, 30 m of the field head
            s = slice(start[i] + kh[i], start[i + 1])
            dreach = p['dist'][s].astype(float)
            allowed = dreach[mc:dreach.size - mc + 1] if dreach.size >= 2 * mc else np.zeros(0)
            rnd = [np.mean(np.abs(allowed - dfh[which]) <= w_) if allowed.size else np.nan
                   for w_ in (10, 20, 30)]
            res.append([i, dfh[which], sd - dfh[which], c['chiD_ratio'][r]] + rnd[1:2])
        rows.append([f, fx, fy, how, dd, p['area'][cell], h['A_d8'][pr[np.argmax(dfh)]],
                     len(through)] + res[0] + res[1][:4])
        rows[-1] = rows[-1][:17]
    rows = np.array([r_ + [np.nan] * (17 - len(r_)) for r_ in rows], float)
    names = ['field_head', 'x', 'y', 'how', 'snap_m', 'A_field', 'A_5050_longest', 'n_profiles',
             'profile_longest', 'd_longest', 'split_minus_field_longest', 'ratio_longest',
             'random_within20_longest', 'profile_shortest', 'd_shortest',
             'split_minus_field_shortest', 'ratio_shortest']
    if out:
        np.savetxt(out, rows, delimiter=',', fmt='%.2f', comments='', header=','.join(names))
    print('  %s: field heads %d; put on a reach (a reach cell within %g m): %d; above every '
          '50/50 head near them (only a crest-to-head cell within %g m): %d; not used: %d'
          % (label, len(field), SNAP, n_below, SNAP, n_above, len(field) - n_below - n_above))
    on = rows[:, 3] == 1
    if on.sum() == 0:
        return rows
    print('    for the %d on a reach: distance moved [m]: %s; profiles through the snapped '
          'cell: %s' % (on.sum(), pct(rows[on, 4]), pct(rows[on, 7])))
    print('    D8 area at the field head [m^2]: %s; at the 50/50 head of the LONGEST profile: '
          '%s; ratio of the two: %s' % (pct(rows[on, 5]), pct(rows[on, 6]),
                                        pct(rows[on, 5] / rows[on, 6])))
    for nm, kd in (('LONGEST', 9), ('SHORTEST', 14)):
        d = rows[on, kd]
        sm = rows[on, kd + 1]
        g = np.isfinite(sm)
        print('    %s profile: field head below the 50/50 head [m]: %s; within 10, 20, 30 m '
              'of it: %.2f %.2f %.2f' % ((nm, pct(d)) + tuple(np.mean(d <= w_)
                                                              for w_ in (10, 20, 30))))
        print('      chi_D split minus field head along the path [m] (%d with a split; + is '
              'downstream of the field head): %s; |.| within 10, 20, 30 m: %.2f %.2f %.2f'
              % ((g.sum(), pct(sm[g])) + tuple(np.mean(np.abs(sm[g]) <= w_)
                                               for w_ in (10, 20, 30))))
    g = np.isfinite(rows[:, 10]) & on
    print('      LONGEST: a split placed at random among the allowed cells would be within '
          '20 m of the field head with mean probability %.2f (over the same %d)'
          % (np.nanmean(rows[g, 12]), g.sum()))
    return rows


def main(out, field_path=None):
    p, h = load(out)
    dx = float(p['dx'])
    field = np.loadtxt(field_path, delimiter=',', skiprows=1) if field_path else None
    print('INPUTS')
    print('  %s/profiles.npz: the profiles (arrays as ca_heads_profiles.py defines them); '
          'l_c = %g m, cells of %g m' % (out, float(p['lc']), dx))
    print('  %s/heads.csv: tip8, stays3 (the sets)' % out)
    print('  FIELD %s: the field heads, used in (d) only' % field_path)
    print('PARAMETERS (all this script\'s proposals, but SNAP, the task\'s)')
    print('  MIN_SEG = %g m (%d cells); W = %g m; BINS = %d per decade; LOW_FRAC = %g; '
          'SNAP = %g m; S_CS = %s' % (MIN_SEG, round(MIN_SEG / dx), W, BINS, LOW_FRAC, SNAP,
                                      S_CS))
    sets = {'all': np.arange(len(h)),
            'proposed': np.flatnonzero((h['tip8'] == 1) & (h['stays3'] == 1))}
    print('SETS')
    for k, v in sets.items():
        print('  %-8s %d heads' % (k, v.size))
    print('COLUMNS of transition.csv (chi_ and chiD_ prefixes: with ordinary chi, with chi_D)')
    print('  head, proposed: index in heads.csv; 1 if in the proposed set')
    for k, v in COLDEF.items():
        print('  %-10s %s' % (k, v))

    print('\n=== DEFAULT CHOICES ===')
    tabs = {}
    for name, sel in sets.items():
        print('\n--- set %s (%d profiles) ---' % (name, sel.size))
        print('  reach length [m]: %s; reach drop [m]: %s'
              % (pct(h['L_down'][sel]), pct([p['z'][p['start'][i] + p['k_head'][i]]
                                             - p['z'][p['start'][i + 1] - 1] for i in sel])))
        print(' (a) stacked slope against area')
        rows, a_star = stack(p, sel, W, BINS, name)
        np.savetxt(os.path.join(out, 'slope_area_stack_%s.csv' % name), rows, delimiter=',',
                   fmt='%.6g', comments='',
                   header='A_bin_lo,A_bin_hi,cells,A_median,S_25,S_median,S_75,ksn_median')
        t, arch = per_profile(p, sel, MIN_SEG, W, LOW_FRAC)
        tabs[name] = t
        print(' (a) per profile, (b), (c)')
        summarize(t, name)
        print_arch(arch, name)
        np.save(os.path.join(out, 'arch_%s.npy' % name), arch)
        frows = None
        if field is not None:
            print(' (d) field heads')
            frows = field_heads(p, h, sel, t, field, name,
                                os.path.join(out, 'field_heads_%s.csv' % name))
        d_star = where_astar(p, sel, a_star, name, frows)
        np.savetxt(os.path.join(out, 'astar_%s.csv' % name), np.column_stack((sel, d_star)),
                   delimiter=',', fmt='%.5g', comments='',
                   header='head,dist_below_head_of_first_cell_with_A_ge_Astar_%.0f' % a_star)
    full = tabs['all']
    prop = np.zeros(len(h))
    prop[sets['proposed']] = 1
    np.savetxt(os.path.join(out, 'transition.csv'),
               np.column_stack((np.arange(len(h)), prop, full)), delimiter=',', fmt='%.5g',
               comments='', header='head,proposed,' + ','.join(COLS))

    print('\n=== EACH CHOICE HALVED AND DOUBLED (the others at their defaults) ===')
    for name, sel in sets.items():
        for ms in (MIN_SEG / 2, MIN_SEG * 2):
            print('\n--- set %s, MIN_SEG = %g m ---' % (name, ms))
            t, arch = per_profile(p, sel, ms, W, LOW_FRAC)
            summarize(t, name, brief=True)
            if field is not None:
                global_min = globals()['MIN_SEG']
                globals()['MIN_SEG'] = ms
                field_heads(p, h, sel, t, field, name)
                globals()['MIN_SEG'] = global_min
        for lf in (0.25, 1.0):
            t, _ = per_profile(p, sel, MIN_SEG, W, lf)
            c = {nm: t[:, k] for k, nm in enumerate(COLS)}
            print('\n--- set %s, LOW_FRAC = %g --- EXCESS over the drop, chi: %s; chi_D: %s; '
                  'share > 0 in chi_D: %.2f'
                  % (name, lf, pct(c['chi_excess']), pct(c['chiD_excess']),
                     np.nanmean(c['chiD_excess'][np.isfinite(c['chiD_excess'])] > 0)))
        for w in (W / 2, W * 2):
            print('\n--- set %s, W = %g m ---' % (name, w))
            stack(p, sel, w, BINS, name)
            t, _ = per_profile(p, sel, MIN_SEG, w, LOW_FRAC)
            c = {nm: t[:, k] for k, nm in enumerate(COLS)}
            print('  per profile theta, one line: %s; above the split: %s; below: %s'
                  % (pct(c['theta_one']), pct(c['theta_up']), pct(c['theta_dn'])))
            for sc in S_CS:
                d = c['cross_d_%g' % sc]
                g = np.isfinite(d)
                print('  slope_w stays below %.2f: %d profiles; at the head already: %d; '
                      'distance below the head [m]: %s; D8 area [m^2]: %s'
                      % (sc, g.sum(), (d[g] == 0).sum(), pct(d[g]),
                         pct(c['cross_A_%g' % sc][g])))
        for b in (BINS // 2, BINS * 2):
            print('\n--- set %s, BINS = %d per decade ---' % (name, b))
            stack(p, sel, W, b, name)


if __name__ == '__main__':
    print(__doc__)
    main(*sys.argv[1:3])
