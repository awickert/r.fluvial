"""Does method=divides keep finding more heads as the valley scale T drops BELOW
the real head scale? (Andy, 21 Nov 2026.)

The earlier sweeps stopped at T = 2000-3000 m^2, at or above the field-head scale
(about 5000 m^2 at Mid Bailey Run), so they could not show whether the head count
levels off. A threshold-independent method should stop adding heads once T is
finer than the real valleys: smaller T then only adds hillslope "sources" whose
chi-z profiles have no channel, or that collapse onto the same heads.

Per T (cells = m^2 on the 1 m DEM), inside Clubb's survey hull (+50 m buffer):
  n_src      sources at T (raw drainage-area sources; scale with T by construction)
  n_heads    chi-z heads returned
  n_distinct heads after merging any within MERGE_M of each other
  A_med      median D8 drainage area at the heads (m^2)
  recall30 / precision30 against Clubb's 53 field heads, 30 m tolerance
Field heads' own D8 area is printed once for reference.

Writes one CSV row per T as soon as it is computed (restart skips done T).
DEM: USGS 3DEP 1 m (OH_Statewide_Phase2_2020_B20, tile x40y437), exported from
GRASS location ~/grassdata/MidBaileyRun raster `dem` to a GeoTIFF.

Run: PYTHONPATH=<repo>:<repo>/dev:<repo>/dev/divide_heads /usr/bin/python3 low_t_sweep.py <dem.tif> <out.csv> [T,T,...]
"""
import os
import sys
import time
import numpy as np
import rasterio
from scipy.spatial import cKDTree, ConvexHull, Delaunay
from rivernetworkx import dreich as D
from site_experiment import load_field_heads

dem_path, out_csv = sys.argv[1], sys.argv[2]
T_LIST = [int(t) for t in sys.argv[3].split(',')] if len(sys.argv) > 3 else \
    [10000, 5000, 3000, 2000, 1000, 500, 200]
BUF = 400          # crop buffer around the field heads (m), as in robustness.py
HULL_BUF = 50.0    # survey-hull buffer (m), as in divides_clubb_extent.py
MERGE_M = 10.0     # heads closer than this count as one (Claude's choice)
TOL = 30.0

field = load_field_heads('Bailey')
with rasterio.open(dem_path) as src:
    west, north, res = src.bounds.left, src.bounds.top, src.res[0]
    r0 = int((north - field[:, 1].max()) / res) - BUF
    r1 = int((north - field[:, 1].min()) / res) + BUF
    c0 = int((field[:, 0].min() - west) / res) - BUF
    c1 = int((field[:, 0].max() - west) / res) + BUF
    z = src.read(1, window=((r0, r1), (c0, c1))).astype(np.float64)
    nd = src.nodata
X0, Y0 = west + c0 * res, north - r0 * res
nodata = -9999.0
z = np.where((z == nd) | ~np.isfinite(z) | (z < -1e4), nodata, z)
print(f'DEM {dem_path}: crop {z.shape}, res {res} m, origin ({X0:.0f}, {Y0:.0f}); '
      f'{len(field)} Clubb heads (Mid Bailey Run)')

hull = ConvexHull(field); cen = field.mean(0); hp = field[hull.vertices]
hb = cen + (hp - cen) * (1.0 + HULL_BUF / np.linalg.norm(hp - cen, axis=1, keepdims=True))
tri = Delaunay(hb)
in_hull = lambda xy: tri.find_simplex(xy) >= 0
field_in = field[in_hull(field)]
print(f'Survey hull (+{HULL_BUF} m): {len(field_in)} field heads inside')

done = set()
if os.path.exists(out_csv):
    done = {int(l.split(',')[0]) for l in open(out_csv).read().splitlines()[1:] if l}
else:
    open(out_csv, 'w').write('T_m2,n_src_hull,n_heads_hull,n_distinct_hull,A_med_m2,A_p10_m2,A_p90_m2,'
                             'recall30,precision30,seconds\n')

filled = None
first = True
for T in T_LIST:
    if T in done:
        print(f'T={T}: already in {out_csv}, skipped'); continue
    t0 = time.time()
    heads, filled, fi = D.extract_channel_heads(z, nodata=nodata, cellsize=res, valleys='divides',
                                                threshold=int(T / res**2), return_filled=True,
                                                return_flowinfo=True, filled=filled)
    hr = np.array([h[0] for h in heads]); hc = np.array([h[1] for h in heads])
    hxy = np.column_stack([X0 + (hc + 0.5) * res, Y0 - (hr + 0.5) * res])
    A = fi['ncontrib'][fi['NodeIndex'][hr, hc]] * res * res
    m = in_hull(hxy)
    hxy_in, A_in = hxy[m], A[m]
    keep = []
    if len(hxy_in):
        tr = cKDTree(hxy_in); used = np.zeros(len(hxy_in), bool)
        for i in range(len(hxy_in)):
            if used[i]:
                continue
            used[tr.query_ball_point(hxy_in[i], MERGE_M)] = True; keep.append(i)
    src_nodes = np.asarray(D.get_sources(fi, int(T / res**2)))
    sxy = np.column_stack([X0 + (fi['col_of'][src_nodes] + .5) * res, Y0 - (fi['row_of'][src_nodes] + .5) * res])
    n_src = int(in_hull(sxy).sum())
    if len(hxy_in):
        d_f, _ = cKDTree(hxy_in).query(field_in)
        d_h, _ = cKDTree(field_in).query(hxy_in)
        rec, prec = float(np.mean(d_f <= TOL)), float(np.mean(d_h <= TOL))
        a10, a50, a90 = np.percentile(A_in, [10, 50, 90])
    else:
        rec = prec = a10 = a50 = a90 = float('nan')
    dt = time.time() - t0
    row = f'{T},{n_src},{len(hxy_in)},{len(keep)},{a50:.0f},{a10:.0f},{a90:.0f},{rec:.3f},{prec:.3f},{dt:.0f}'
    open(out_csv, 'a').write(row + '\n')
    print(row, flush=True)
