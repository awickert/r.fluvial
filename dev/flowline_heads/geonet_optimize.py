"""Which GeoNet parameter set best reproduces the field-mapped channel heads?

Inputs (none is written to):
  RUNS   a directory of GeoNet runs made WITHOUT its skeleton-component size
         cut: either <run>/heads_detail.csv or <run>.csv, one row per head
         (easting, northing at cell centers, component_size, geodesic_nan).
         The run's name carries its settings, separated by underscores
         (f<thinning area, cells>_<curvature>_z<q-q variate>_b<search box>_
         n<filter iterations>).
  HEADS  easting,northing of the field heads, one header line.

For each run and each component-size cut in CUTS (heads in skeleton
components smaller than the cut are dropped, which is what GeoNet's own cut
does), heads with NaN geodesic distance are left out, and the rest are scored
inside the field survey (the convex hull of the field heads grown by BUFFER):

  matched     pairs in a one-to-one matching of GeoNet heads to field heads
              that maximizes the number of pairs no farther apart than r
              (so a crowd of heads round one field head counts once)
  precision   matched / GeoNet heads in the survey
  recall      matched / field heads
  F1          their harmonic mean

THE OBJECTIVE is F1 at r = R_OBJ. That is a choice: it asks for the heads to
be found and for nothing else to be reported, at the tolerance the earlier
work in dev/divide_heads used. F1 at the other radii of RADII is printed
beside it, and the best set under each is named.

Printed: the best sets; for each parameter, the best F1 reachable at each of
its values (how much the choice of that parameter matters); and a two-fold
check, since the best of many sets on 53 heads is partly luck: the field
heads are split at their median northing, the best set is chosen on each half
(scored in that half's own survey) and scored on the other.

    python3 dev/flowline_heads/geonet_optimize.py RUNS HEADS [RUNS2 ...]
"""
import csv
import glob
import os
import sys

import numpy as np
from matplotlib.path import Path
from scipy.optimize import linear_sum_assignment
from scipy.spatial import ConvexHull
from scipy.spatial.distance import cdist

BUFFER = 50.0
RADII = (10.0, 30.0, 50.0)
R_OBJ = 30.0
CUTS = (0, 3, 10, 30, 100, 300, 1000, 3000)     # cells


def _dist_to_polygon(p, v):
    a, b = v, np.roll(v, -1, axis=0)
    e = b - a
    t = np.clip(((p[:, None, :] - a) * e).sum(2) / (e * e).sum(1), 0, 1)
    return np.hypot(*np.moveaxis(a + t[..., None] * e - p[:, None, :], 2, 0)).min(1)


def in_survey(g, field):
    v = field[ConvexHull(field).vertices]
    if not len(g):
        return np.zeros(0, dtype=bool)
    return Path(v).contains_points(g) | (_dist_to_polygon(g, v) <= BUFFER)


def score(g, field, radii=RADII):
    """(n in survey, then per radius: matched, precision, recall, F1)."""
    g = g[in_survey(g, field)]
    out = [len(g)]
    d = cdist(g, field) if len(g) else np.zeros((0, len(field)))
    for r in radii:
        if len(g):
            i, j = linear_sum_assignment(-(d <= r).astype(float))
            m = int((d[i, j] <= r).sum())
        else:
            m = 0
        p, rec = (m / len(g) if len(g) else 0.0), m / len(field)
        out += [m, p, rec, 2 * p * rec / (p + rec) if m else 0.0]
    return out


def load(dirs):
    runs = {}
    for d in dirs:
        for path in sorted(glob.glob(os.path.join(d, '*', 'heads_detail.csv'))
                           + glob.glob(os.path.join(d, '*.csv'))):
            name = os.path.basename(os.path.dirname(path)) if path.endswith(
                'heads_detail.csv') else os.path.basename(path)[:-4]
            with open(path) as f:
                rows = list(csv.DictReader(f))
            if not rows or 'component_size' not in rows[0]:
                continue
            keep = [r for r in rows if r['geodesic_nan'].strip().lower() not in ('1', 'true')]
            runs[name] = (np.array([(float(r['easting']), float(r['northing']))
                                    for r in keep]).reshape(-1, 2),
                          np.array([float(r['component_size']) for r in keep]))
    return runs


def table(runs, field):
    """rows: (name, cut, n_survey, then 4 numbers per radius)."""
    rows = []
    for name, (xy, size) in runs.items():
        for cut in CUTS:
            rows.append([name, cut] + score(xy[size >= cut], field))
    return rows


def main(heads_path, dirs):
    field = np.loadtxt(heads_path, delimiter=',', skiprows=1)
    runs = load(dirs)
    k = 3 + 4 * RADII.index(R_OBJ) + 3              # column of F1 at R_OBJ
    rows = table(runs, field)
    print('field heads: %d; runs: %d; component cuts tried per run: %s cells; sets '
          'scored: %d' % (len(field), len(runs), ', '.join(map(str, CUTS)), len(rows)))
    head = ('Columns: run; component cut [cells]; GeoNet heads in the survey; then '
            'for r = %s m: matched, precision, recall, F1.'
            % ', '.join('%g' % r for r in RADII))

    def show(r):
        print('  %-30s %5d %5d | ' % tuple(r[:3]) + ' | '.join(
            '%3d %.2f %.2f %.2f' % tuple(r[3 + 4 * q:7 + 4 * q]) for q in range(len(RADII))))
    for q, r in enumerate(RADII):
        col = 3 + 4 * q + 3
        print('\nThe 10 best sets by F1 at %g m%s. %s'
              % (r, ' (THE OBJECTIVE)' if r == R_OBJ else '', head))
        for row in sorted(rows, key=lambda v: -v[col])[:10]:
            show(row)

    print('\nBest F1 at %g m reachable at each value of each parameter (all others '
          'free), and the number of sets with that value:' % R_OBJ)
    ntok = max(len(n.split('_')) for n in runs)
    for t in list(range(ntok)) + ['cut']:
        best = {}
        for row in rows:
            tok = row[0].split('_')
            v = row[1] if t == 'cut' else (tok[t] if t < len(tok) else '-')
            best.setdefault(v, []).append(row[k])
        def key(v):
            s = ''.join(c for c in str(v) if c.isdigit() or c == '.')
            return (float(s) if s else 0.0, str(v))
        print('  ' + ('component cut' if t == 'cut' else 'name part %d' % (t + 1)) + ': '
              + '; '.join('%s: %.2f (%d)' % (v, max(best[v]), len(best[v]))
                          for v in sorted(best, key=key)))

    print('\nTwo-fold check, split at the field heads\' median northing. The set '
          'chosen on one half (best F1 at %g m there), scored on both:' % R_OBJ)
    north = field[:, 1] >= np.median(field[:, 1])
    halves = {'north': field[north], 'south': field[~north]}
    tabs = {h: {(r[0], r[1]): r for r in table(runs, f)} for h, f in halves.items()}
    for a, b in (('north', 'south'), ('south', 'north')):
        pick = max(tabs[a], key=lambda s: tabs[a][s][k])
        own = max(tabs[b], key=lambda s: tabs[b][s][k])
        print('  chosen on the %s half (%d heads): %s, cut %d: F1 there %.2f; on the %s '
              'half (%d heads) %.2f, where the best set (%s, cut %d) has %.2f'
              % (a, len(halves[a]), pick[0], pick[1], tabs[a][pick][k], b, len(halves[b]),
                 tabs[b][pick][k], own[0], own[1], tabs[b][own][k]))
    best = max(rows, key=lambda v: v[k])
    print('  the overall best set (%s, cut %d; F1 %.2f on all heads) has F1 %.2f on the '
          'north half and %.2f on the south' % (best[0], best[1], best[k],
                                               tabs['north'][(best[0], best[1])][k],
                                               tabs['south'][(best[0], best[1])][k]))


if __name__ == '__main__':
    print(__doc__)
    main(sys.argv[2], [sys.argv[1]] + sys.argv[3:])
