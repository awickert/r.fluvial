"""Do the chi-z heads on a GIVEN stem stay put as the valley scale T is lowered,
or do they migrate upstream with T? (Follow-up to low_t_sweep.py, 21 Nov 2026.)

low_t_sweep.py showed the head COUNT rising about as T^-1 with the median head
area tracking T. That is a population statistic dominated by new tributaries.
This script follows individual stems across T instead.

INPUTS (all given on the command line; roles)
  argv[1] dem.tif     the DEM (role: the only topography). Used whole, no crop.
                      For the run recorded in results/: Mid Bailey Run, Ohio,
                      USGS 3DEP 1 m, clip of 1799 x 2458 cells, EPSG:26917.
  argv[2] heads.csv   Clubb et al. (2014) field-mapped channel heads,
                      "easting,northing" with one header line (roles: (a) they
                      define the survey hull used for the anchor count and the
                      "hull" subset; (b) the target in Part 5). NOT used to fit
                      or select anything else.
  argv[3] out.csv     per-profile rows, one per source per T, appended one whole
                      T at a time; a T already present is skipped on restart.
  argv[4] out.txt     the printed summary; first line IN PROGRESS / COMPLETE.
  argv[5] optional    comma-separated T list (m^2).
  Read-only reference: results/low_t_sweep_mbr.csv (role: anchor; its
  n_src_hull and n_heads_hull are compared with this harness's counts).

METHOD (rivernetworkx/dreich.py, unmodified; the internal steps of
extract_channel_heads(valleys='divides') are called one by one so that each
head's profile is kept). fill and build_flowinfo run once; per T:
get_sources -> junction_network -> first_order_valleys ->
channel_heads_from_valleys. The profiles are rebuilt here with the same
private helpers (_find_farthest_upslope, _build_channel_chi,
_calculate_channel_head) and the per-source heads are asserted to be
element-wise identical to those channel_heads_from_valleys returns.
What the code does (read from dreich.py, not assumed): each source's profile
runs from the farthest-upslope node of the SOURCE (the "hilltop") down the D8
path to the SOURCE NODE ITSELF (the source carries its own junction index), and
is extended below the source only if it has fewer than min_profile_nodes nodes.

PARAMETERS AND THEIR SOURCES
  T list            10000,5000,3000,2000,1000,500,300,200,100 m^2 (task; the
                    same values as the rows of low_t_sweep_mbr.csv)
  threshold         int(T / res^2) cells, as low_t_sweep.py
  valleys           'divides' (as low_t_sweep.py)
  min_segment_length 10 nodes (dreich default; low_t_sweep.py does not set it)
  min_profile_nodes 0 -> 2*min_segment_length+1 = 21 nodes (dreich default for
                    valleys='divides'; low_t_sweep.py does not set it)
  A_0, m_over_n     1000, 0.525 (dreich defaults; low_t_sweep.py does not set them)
  head_rule         'global', extend_to_junction False (dreich defaults, ditto)
  min_slope (fill)  0.0001 (dreich default, ditto)
  HULL_BUF          50 m survey-hull buffer, hull construction copied from
                    low_t_sweep.py
CHOICES MADE HERE (Claude's; none was specified, each can be changed)
  C1 stem identity  A stem is identified by its HILLTOP NODE. The stem of a
                    reference source is the D8 path from its hilltop down. At
                    another T the "same stem" profile is the one whose hilltop
                    is the identical node. No overlap tolerance. At most one
                    source per T can have a given hilltop (two sources cannot
                    lie on one flow path). A stem is LOST at a T when no
                    source there has that hilltop: the first cell on the path
                    with area >= T already has a channel donor from a side
                    branch, so it is not a source.
  C2 which head     The per-source chi-z head (heads_temp), i.e. BEFORE the
                    furthest-upstream dedup of channel_heads_from_valleys;
                    is_final says whether it survived the dedup.
  C3 degenerate     _calculate_channel_head returns node 0 when no split scores
                    above zero. Such a "head" is not on its profile; it is
                    flagged degenerate and excluded from every summary.
  C4 subsets        "hull" = stems whose reference-T head lies inside the survey
                    hull + 50 m; "all" = every stem in the DEM clip (includes
                    stems that may be cut by the DEM edge).
  C5 move thresholds 10 m and 30 m (task).
  C6 null fraction  f0 = median of head_frac pooled over every followed
                    (stem, T) pair of the reference set and subset; f_T = the
                    same median per T. Null head position = f * profile length.
  C7 Part 5 radius  30 m between the reference head and a field head (task).
  C8 along-stem distance  sum of D8 step lengths (res or res*sqrt(2)) from the
                    hilltop, the same steps _build_channel_chi integrates over.

COLUMNS OF out.csv (one row per source per T)
  T_m2          valley-scale threshold [m^2]
  hilltop_node  flowinfo node index of the profile's top (stem identity, C1)
  hilltop_x, hilltop_y  its cell-center coordinates [m, CRS of the DEM]
  source_node   node index of the source (first cell with area >= T, no channel donor)
  source_dist_m along-stem distance hilltop -> source [m]
  end_node      node index of the profile's downstream end (= source unless extended)
  extended      1 if the profile was run below the source to reach min_profile_nodes
  n_nodes       number of nodes in the profile
  profile_len_m along-stem distance hilltop -> end_node [m] (the distance of the
                profile's downstream end from the hilltop)
  head_node     node index of the chi-z head of this profile (C2)
  head_idx      index of head_node in the profile (0 = hilltop); -1 if degenerate
  head_x, head_y  head cell-center coordinates [m]
  head_dist_m   along-stem distance hilltop -> head [m]; nan if degenerate
  head_area_m2  D8 contributing area at the head (ncontrib * res^2) [m^2]
  head_frac     head_dist_m / profile_len_m
  is_final      1 if the head survived the furthest-upstream dedup
  degenerate    1 if head_node is not on the profile (C3)
  in_hull       1 if the head lies inside the survey hull + HULL_BUF
  d_field_m     distance from the head to the nearest field head [m]
  i_field       index (0-based row of heads.csv) of that nearest field head

Run: PYTHONPATH=<repo>:<repo>/dev:<repo>/dev/divide_heads /usr/bin/python3 \
     chiz_stem_tracking.py <dem.tif> <heads.csv> <out.csv> <out.txt> [T,T,...]
"""
import csv
import os
import sys
import time
import numpy as np
import rasterio
from scipy.spatial import cKDTree, ConvexHull, Delaunay
from rivernetworkx import dreich as D

dem_path, field_path, out_csv, out_txt = sys.argv[1:5]
T_LIST = [int(t) for t in sys.argv[5].split(',')] if len(sys.argv) > 5 else \
    [10000, 5000, 3000, 2000, 1000, 500, 300, 200, 100]
REF_LIST = [10000, 5000, 2000]
HULL_BUF = 50.0
MIN_SEG = 10
MIN_PROF = 2 * MIN_SEG + 1
A_0, M_OVER_N = 1000.0, 0.525
MOVE_M = (10.0, 30.0)
FIELD_R = 30.0
HERE = os.path.dirname(os.path.abspath(__file__))
ANCHOR_CSV = os.path.join(HERE, 'results', 'low_t_sweep_mbr.csv')
COLS = ['T_m2', 'hilltop_node', 'hilltop_x', 'hilltop_y', 'source_node', 'source_dist_m',
        'end_node', 'extended', 'n_nodes', 'profile_len_m', 'head_node', 'head_idx',
        'head_x', 'head_y', 'head_dist_m', 'head_area_m2', 'head_frac', 'is_final',
        'degenerate', 'in_hull', 'd_field_m', 'i_field']

_lines = []


def say(s='', done=False):
    print(s, flush=True)
    _lines.append(s)
    with open(out_txt, 'w') as f:
        f.write(('COMPLETE' if done else 'IN PROGRESS') + '\n' + '\n'.join(_lines) + '\n')


# ----------------------------------------------------------------- inputs
field = np.loadtxt(field_path, delimiter=',', skiprows=1)
with rasterio.open(dem_path) as src:
    west, north, res = src.bounds.left, src.bounds.top, src.res[0]
    z = src.read(1).astype(np.float64)
    nd = src.nodata
nodata = -9999.0
bad = ~np.isfinite(z) | (z < -1e4)
if nd is not None:
    bad |= (z == nd)
z = np.where(bad, nodata, z)

say('chiz_stem_tracking.py  (' + time.strftime('%Y-%m-%d %H:%M') + ')')
say('INPUTS')
say(f'  DEM (topography): {dem_path}')
say(f'    shape {z.shape}, res {res} m, west {west}, north {north}, nodata cells {int(bad.sum())}')
say(f'  field heads (hull + Part 5 target): {field_path}  ({len(field)} heads)')
say(f'  anchor (read only): {ANCHOR_CSV}')
say(f'  per-profile rows: {out_csv}')
say('PARAMETERS')
say(f'  T list {T_LIST} m^2 (task); threshold = int(T/res^2) cells')
say(f"  valleys='divides', min_segment_length={MIN_SEG}, min_profile_nodes={MIN_PROF}, "
    f"A_0={A_0}, m_over_n={M_OVER_N}, head_rule='global', extend_to_junction=False "
    f'(dreich defaults = what low_t_sweep.py ran)')
say(f'  HULL_BUF {HULL_BUF} m (low_t_sweep.py); move thresholds {MOVE_M} m (task); '
    f'field radius {FIELD_R} m (task)')
say('  stem identity = identical hilltop node (choice C1); head = per-source head before '
    'dedup (C2); degenerate heads excluded (C3)')

hull = ConvexHull(field); cen = field.mean(0); hp = field[hull.vertices]
hb = cen + (hp - cen) * (1.0 + HULL_BUF / np.linalg.norm(hp - cen, axis=1, keepdims=True))
tri = Delaunay(hb)
in_hull = lambda xy: tri.find_simplex(xy) >= 0
ftree = cKDTree(field)
say(f'  survey hull (+{HULL_BUF} m): {int(in_hull(field).sum())} of {len(field)} field heads inside')
xmin, xmax = west, west + z.shape[1] * res
ymin, ymax = north - z.shape[0] * res, north
edge = np.min([hb[:, 0] - xmin, xmax - hb[:, 0], hb[:, 1] - ymin, ymax - hb[:, 1]])
say(f'  smallest distance from a buffered-hull vertex to the DEM edge: {edge:.0f} m')

# ----------------------------------------------------------------- per-T rows
done = set()
if os.path.exists(out_csv):
    with open(out_csv) as f:
        done = {int(r['T_m2']) for r in csv.DictReader(f)}
else:
    with open(out_csv, 'w') as f:
        f.write(','.join(COLS) + '\n')

todo = [T for T in T_LIST if T not in done]
if todo:
    t0 = time.time()
    filled = D.fill(z, nodata, 0.0001, res)
    fi = D.build_flowinfo(filled, nodata, res)
    D.contributing_area(fi)
    D.build_svector(fi)
    D.distance_from_outlet(fi)
    recv, flc, ncontrib = fi['recv'], fi['flc'], fi['ncontrib']
    row_of, col_of = fi['row_of'], fi['col_of']
    xy = lambda n: (west + (col_of[n] + 0.5) * res, north - (row_of[n] + 0.5) * res)
    say(f'fill + flowinfo: {time.time() - t0:.0f} s, {fi["N"]} nodes')

for T in todo:
    t0 = time.time()
    thr = int(T / res**2)
    sources = D.get_sources(fi, thr)
    D.junction_network(fi, sources)
    valley = D.first_order_valleys(fi, sources)
    heads_temp, final = D.channel_heads_from_valleys(fi, filled, valley, MIN_SEG, A_0, M_OVER_N,
                                                     MIN_PROF, False, 'global')
    final = set(int(h) for h in final)
    # same junction order as channel_heads_from_valleys (row-major over valley nodes)
    nz = np.where(valley != -9999)[0]
    order = np.lexsort((col_of[nz], row_of[nz]))
    JV = fi['JunctionVector']
    rows = []
    for k, jn in enumerate(valley[nz[order]]):
        s = int(JV[jn])
        hilltop = D._find_farthest_upslope(fi, s)
        seq = [hilltop]; cur = hilltop                      # hilltop -> source
        while cur != s:
            nxt = int(recv[cur])
            if nxt == cur:
                break
            cur = nxt; seq.append(cur)
        i_src = len(seq) - 1
        end_node = s; n_up = len(seq); cur = s              # min_profile_nodes extension
        while n_up < MIN_PROF:
            nxt = int(recv[cur])
            if nxt == cur:
                break
            cur = nxt; n_up += 1
        end_node = cur
        nodeseq, chi, elev = D._build_channel_chi(fi, filled, hilltop, end_node, A_0, M_OVER_N)
        head = int(D._calculate_channel_head(nodeseq, chi, elev, MIN_SEG))
        assert head == int(heads_temp[k]), (T, k, head, int(heads_temp[k]))
        step = np.where(flc[np.array(nodeseq)] == 2, np.sqrt(2.0) * res, res)
        dist = np.concatenate([[0.0], np.cumsum(step[:-1])])
        degenerate = head not in nodeseq
        hi = -1 if degenerate else nodeseq.index(head)
        hx, hy = xy(head); tx, ty = xy(hilltop)
        dF, iF = ftree.query([hx, hy])
        rows.append([T, hilltop, f'{tx:.1f}', f'{ty:.1f}', s, f'{dist[i_src]:.2f}', end_node,
                     int(end_node != s), len(nodeseq), f'{dist[-1]:.2f}', head, hi,
                     f'{hx:.1f}', f'{hy:.1f}', 'nan' if degenerate else f'{dist[hi]:.2f}',
                     f'{ncontrib[head] * res * res:.0f}',
                     'nan' if degenerate else f'{dist[hi] / dist[-1]:.4f}',
                     int(head in final), int(degenerate), int(in_hull(np.array([[hx, hy]]))[0]),
                     f'{dF:.2f}', int(iF)])
    with open(out_csv, 'a') as f:
        f.write(''.join(','.join(str(v) for v in r) + '\n' for r in rows))
    say(f'T={T}: {len(rows)} sources/profiles written, per-source heads identical to '
        f'channel_heads_from_valleys ({time.time() - t0:.0f} s)')

# ----------------------------------------------------------------- analysis (from the CSV only)
with open(out_csv) as f:
    R = list(csv.DictReader(f))
tab = {}
for r in R:
    d = {k: float(v) for k, v in r.items()}
    tab.setdefault(int(d['T_m2']), {})[int(d['hilltop_node'])] = d
Ts = [T for T in T_LIST if T in tab]
q = lambda a, p: float(np.percentile(a, p)) if len(a) else float('nan')

say('')
say('ANCHOR against low_t_sweep_mbr.csv (their crop buffer 400 m; this clip is used whole)')
say('  n_src_hull = sources inside hull+50 m; n_heads_hull = heads after dedup inside hull+50 m')
say('  (here: profiles with is_final=1, counted once per distinct head node, head inside hull)')
anchor = {}
if os.path.exists(ANCHOR_CSV):
    with open(ANCHOR_CSV) as f:
        anchor = {int(r['T_m2']): r for r in csv.DictReader(f)}
say(f'  {"T_m2":>6} {"src_here":>9} {"src_low_t":>9} {"heads_here":>10} {"heads_low_t":>11} match')
for T in Ts:
    v = list(tab[T].values())
    hd = {int(d['head_node']) for d in v if d['is_final'] and d['in_hull']}
    # sources in hull need source xy: not stored, so count via source node -> not available
    # without flowinfo; n_src is therefore recomputed only when flowinfo is in memory.
    if todo and T in todo:
        sn = D.get_sources(fi, int(T / res**2))
        sxy = np.column_stack([west + (col_of[sn] + .5) * res, north - (row_of[sn] + .5) * res])
        ns = str(int(in_hull(sxy).sum()))
    else:
        ns = 'n/a'
    a = anchor.get(T, {})
    ok = (str(len(hd)) == a.get('n_heads_hull')) and (ns in ('n/a', a.get('n_src_hull')))
    say(f'  {T:>6} {ns:>9} {a.get("n_src_hull", "?"):>9} {len(hd):>10} '
        f'{a.get("n_heads_hull", "?"):>11} {"yes" if ok else "NO"}')

say('')
say('PROFILE POPULATION per T, every profile in the DEM clip (not stem-matched)')
say('  n = profiles; degen = degenerate heads (C3); ext = profiles extended below the source;')
say('  nonfinal = heads removed by the dedup; L_med = median profile_len_m; pos_med = median')
say('  head_dist_m; A/T = median head_area_m2 / T; frac q25/med/q75 = head_frac quartiles;')
say('  at_min = fraction of heads at head_idx == 10 (the uppermost split the code can return);')
say('  at_max = fraction at head_idx == n_nodes - 10 (the lowermost)')
say(f'  {"T_m2":>6} {"n":>6} {"degen":>5} {"ext":>5} {"nonfinal":>8} {"L_med":>7} {"pos_med":>7} '
    f'{"A/T":>6} {"f_q25":>6} {"f_med":>6} {"f_q75":>6} {"at_min":>6} {"at_max":>6}')
for T in Ts:
    v = list(tab[T].values()); g = [d for d in v if not d['degenerate']]
    fr = np.array([d['head_frac'] for d in g])
    say(f'  {T:>6} {len(v):>6} {sum(d["degenerate"] for d in v):>5.0f} '
        f'{sum(d["extended"] for d in v):>5.0f} {sum(1 - d["is_final"] for d in g):>8.0f} '
        f'{q([d["profile_len_m"] for d in g], 50):>7.1f} {q([d["head_dist_m"] for d in g], 50):>7.1f} '
        f'{q([d["head_area_m2"] / T for d in g], 50):>6.3f} {q(fr, 25):>6.3f} {q(fr, 50):>6.3f} '
        f'{q(fr, 75):>6.3f} {np.mean([d["head_idx"] == MIN_SEG for d in g]):>6.3f} '
        f'{np.mean([d["head_idx"] == d["n_nodes"] - MIN_SEG for d in g]):>6.3f}')


def stem_tables(Tref, subset):
    ref = {h: d for h, d in tab[Tref].items() if not d['degenerate']
           and (subset == 'all' or d['in_hull'])}
    say('')
    say('=' * 100)
    say(f'REFERENCE T = {Tref} m^2, subset = {subset}: {len(ref)} reference stems '
        f'(profiles at T={Tref} with a non-degenerate head'
        + (', head inside hull+50 m)' if subset == 'hull' else ')'))
    pairs = {T: [(ref[h], tab[T][h]) for h in ref if h in tab[T] and not tab[T][h]['degenerate']]
             for T in Ts}
    f0 = q([b['head_frac'] for T in Ts for _, b in pairs[T]], 50)
    say(f'  pooled median head_frac f0 = {f0:.4f} (C6)')
    say('  TABLE A. head displacement along the stem relative to the reference T')
    say('  followed = reference stems with a profile from the same hilltop node at this T;')
    say('  lost = no source with that hilltop; degen = followed but head degenerate (excluded);')
    say('  L = profile_len_m (hilltop to profile end), pos = head_dist_m (hilltop to head), medians;')
    say('  dpos = pos(T) - pos(Tref) [m], negative = upstream; f>10, f>30 = fraction of followed')
    say('  stems with |dpos| > 10 m, > 30 m; A/T = median head_area_m2 / T; frac = median head_frac')
    say(f'  {"T_m2":>6} {"followed":>8} {"lost":>5} {"degen":>5} {"L_med":>7} {"pos_med":>7} '
        f'{"dpos_q25":>8} {"dpos_med":>8} {"dpos_q75":>8} {"f>10":>5} {"f>30":>5} {"A/T":>6} {"frac":>6}')
    for T in Ts:
        P = pairs[T]
        ndeg = sum(1 for h in ref if h in tab[T] and tab[T][h]['degenerate'])
        nlost = sum(1 for h in ref if h not in tab[T])
        if not P:
            say(f'  {T:>6} {0:>8} {nlost:>5} {ndeg:>5}'); continue
        dp = np.array([b['head_dist_m'] - a['head_dist_m'] for a, b in P])
        say(f'  {T:>6} {len(P):>8} {nlost:>5} {ndeg:>5} {q([b["profile_len_m"] for _, b in P], 50):>7.1f} '
            f'{q([b["head_dist_m"] for _, b in P], 50):>7.1f} {q(dp, 25):>8.1f} {q(dp, 50):>8.1f} '
            f'{q(dp, 75):>8.1f} {np.mean(np.abs(dp) > MOVE_M[0]):>5.2f} {np.mean(np.abs(dp) > MOVE_M[1]):>5.2f} '
            f'{q([b["head_area_m2"] / T for _, b in P], 50):>6.3f} {q([b["head_frac"] for _, b in P], 50):>6.3f}')
    say('  TABLE B. null: head at a fixed fraction of whatever profile it is handed')
    say('  ndpos = f0 * (L(T) - L(Tref)) [m], the displacement the null predicts, quartiles;')
    say('  nf>10, nf>30 = fraction of stems with |ndpos| > 10, 30 m; r = Pearson r between dpos and')
    say('  ndpos over stems; two predictors of pos(T): PINNED = pos(Tref); FIXED = f_T * L(T) with')
    say('  f_T the median head_frac at this T; err_pin, err_fix = median |pos(T) - predictor| [m];')
    say('  pin_wins = fraction of stems where PINNED is the closer predictor (ties count half)')
    say(f'  {"T_m2":>6} {"n":>4} {"ndpos_q25":>9} {"ndpos_med":>9} {"ndpos_q75":>9} {"nf>10":>5} '
        f'{"nf>30":>5} {"r":>6} {"f_T":>6} {"err_pin":>7} {"err_fix":>7} {"pin_wins":>8}')
    for T in Ts:
        P = pairs[T]
        if not P or T == Tref:
            continue
        dp = np.array([b['head_dist_m'] - a['head_dist_m'] for a, b in P])
        ndp = np.array([f0 * (b['profile_len_m'] - a['profile_len_m']) for a, b in P])
        fT = q([b['head_frac'] for _, b in P], 50)
        e_pin = np.abs(dp)
        e_fix = np.abs(np.array([b['head_dist_m'] - fT * b['profile_len_m'] for _, b in P]))
        r = np.corrcoef(dp, ndp)[0, 1] if len(P) > 2 and dp.std() > 0 and ndp.std() > 0 else float('nan')
        wins = np.mean((e_pin < e_fix) + 0.5 * (e_pin == e_fix))
        say(f'  {T:>6} {len(P):>4} {q(ndp, 25):>9.1f} {q(ndp, 50):>9.1f} {q(ndp, 75):>9.1f} '
            f'{np.mean(np.abs(ndp) > MOVE_M[0]):>5.2f} {np.mean(np.abs(ndp) > MOVE_M[1]):>5.2f} {r:>6.2f} '
            f'{fT:>6.3f} {q(e_pin, 50):>7.1f} {q(e_fix, 50):>7.1f} {wins:>8.2f}')
    # Part 5
    near = [h for h, d in ref.items() if d['d_field_m'] <= FIELD_R]
    say(f'  TABLE C. stems whose reference head is within {FIELD_R:.0f} m of a field head: {len(near)}')
    say('  d_near = distance from the stem head at T to the nearest field head (any); d_same = distance')
    say('  to the field head that was nearest at Tref; medians [m]; closer / farther = number of stems')
    say('  whose d_same fell / rose by more than 1 m relative to Tref; in30 = fraction with d_same <= 30 m')
    say(f'  {"T_m2":>6} {"n":>4} {"d_near_med":>10} {"d_same_med":>10} {"closer":>6} {"farther":>7} {"in30":>5}')
    for T in Ts:
        P = [(ref[h], tab[T][h]) for h in near if h in tab[T] and not tab[T][h]['degenerate']]
        if not P:
            say(f'  {T:>6} {0:>4}'); continue
        ds = np.array([np.hypot(b['head_x'] - field[int(a['i_field']), 0],
                                b['head_y'] - field[int(a['i_field']), 1]) for a, b in P])
        d0 = np.array([a['d_field_m'] for a, _ in P])
        say(f'  {T:>6} {len(P):>4} {q([b["d_field_m"] for _, b in P], 50):>10.1f} {q(ds, 50):>10.1f} '
            f'{int(np.sum(ds < d0 - 1)):>6} {int(np.sum(ds > d0 + 1)):>7} {np.mean(ds <= FIELD_R):>5.2f}')


for Tref in REF_LIST:
    if Tref in tab:
        for subset in ('hull', 'all'):
            stem_tables(Tref, subset)
say('', done=True)
