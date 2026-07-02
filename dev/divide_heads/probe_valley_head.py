"""Quick probe: along the flow line of a few field channel heads, print total
curvature (Laplacian) from crest down to the head. Is there a clean convex(-)->
concave(+) VALLEY HEAD upstream of Clubb's channel head? (curvature convention:
convex hilltop <0, concave valley >0). No detector yet -- just look.
Run: PYTHONPATH=<repo>:<repo>/dev/divide_heads /usr/bin/python3 probe_valley_head.py <mbr|feather_s>
"""
import sys
import numpy as np
from scipy.ndimage import gaussian_filter
from scipy.spatial import cKDTree
from rivernetworkx import dreich as D
from site_experiment import read_flt, load_field_heads, SITES

key = sys.argv[1] if len(sys.argv) > 1 else 'mbr'
SIGMA = 2.0
cfg = SITES[key]
z, west, north, res, nd = read_flt(cfg['flt']); z = np.where(z == nd, np.nan, z)
field = load_field_heads(cfg['key'], cfg.get('nfilter'))
nr, nc = z.shape
cr = ((north - field[:, 1]) / res).astype(int); cc = ((field[:, 0] - west) / res).astype(int)
ins = (cr >= 0) & (cr < nr) & (cc >= 0) & (cc < nc)
R0, R1 = max(0, cr[ins].min() - 300), min(nr, cr[ins].max() + 300)
C0, C1 = max(0, cc[ins].min() - 300), min(nc, cc[ins].max() + 300)
zc = z[R0:R1, C0:C1]; X0, Y0 = west + C0 * res, north - R0 * res; H, W = zc.shape
dem = np.where(np.isfinite(zc), zc, nd).astype(np.float32); field = field[ins]
filled = D.fill(dem, nd, cellsize=res); fi = D.build_flowinfo(filled, nd, res)
D.contributing_area(fi); D.distance_from_outlet(fi)
ncon, fd = fi['ncontrib'], fi['fd']; pxa = res * res
delta, ds = fi['delta'], fi['donorstack']
zs = zc.copy(); m = ~np.isfinite(zs); zs[m] = np.nanmean(zc); zs = gaussian_filter(zs, SIGMA)
lap = (np.gradient(np.gradient(zs, res, axis=0), res, axis=0)
       + np.gradient(np.gradient(zs, res, axis=1), res, axis=1)).ravel()
chan = ncon * pxa >= 2000; cn = np.where(chan)[0]
cx = X0 + (fi['col_of'][chan] + .5) * res; cy = Y0 - (fi['row_of'][chan] + .5) * res
dsnap, cidx = cKDTree(np.column_stack([cx, cy])).query(field)


def path_up(node):
    path = [node]; cur = node
    while True:
        donors = [int(ds[k]) for k in range(delta[cur], delta[cur + 1]) if int(ds[k]) != cur]
        if not donors:
            break
        cur = max(donors, key=lambda d: ncon[d]); path.append(cur)
    return path[::-1]                                    # crest ... node


for w in [k for k in range(len(field)) if dsnap[k] < 20][:4]:
    fhc = int(cn[cidx[w]]); fa = ncon[fhc] * pxa
    path = np.array(path_up(fhc))
    cv = lap[path]; ar = ncon[path] * pxa
    dcrest = fd[path[0]] - fd[path]
    cvs = np.convolve(cv, np.ones(5) / 5, mode='same')   # 5-cell smooth along path
    print('\nHEAD %d  field area=%.0f m2   crest curv C_HT=%.4f   path %d cells' % (w, fa, cvs[0], len(path)))
    print(' dist_from_crest(m) | area(m2) | curv(smooth)   [+ = concave/valley]')
    for i in range(0, len(path), max(1, len(path) // 22)):
        mark = ' <== field head' if path[i] == fhc else ''
        print('   %6.0f            %7.0f    %+.4f%s' % (dcrest[i], ar[i], cvs[i], mark))
