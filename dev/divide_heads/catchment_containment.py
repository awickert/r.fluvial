"""#4 CLUBB -> CATCHMENT / DIVIDE CONTAINMENT TEST.

Repurpose the Clubb field heads NOT to grade our head location (that is the
ephemeral quantity we stepped away from) but to grade our STRUCTURAL delineation:
each field head should fall inside exactly ONE of our divide-delineated first-order
valleys, near its top, on the correct side of our divides.

For each valley scale T we build first-order valleys, snap each field head to the
channel network, and ask which valley's subtree contains it:

  CONTAIN   -- fraction of field heads that land inside some first-order valley.
  PURITY    -- fraction of OCCUPIED valleys holding exactly one head (a valley
               holding two heads = our divide failed to split two of Clubb's
               first-order catchments -> a divide-resolution miss).
  COLLIDE   -- fraction of contained heads that SHARE a valley with another head.
  POSITION  -- median (head area / valley-mouth area): small => the head sits near
               the valley top, as a first-order head should if our valley scale
               matches Clubb's.
  1-to-1    -- occupied valleys / contained heads: ->1 as the mapping approaches
               one head per valley (the ideal structural correspondence).

The T that maximizes containment + purity while keeping the head near the valley
top is where our first-order scale matches Clubb's -- a check on divides, not heads.

Run: PYTHONPATH=<repo>:<repo>/dev/divide_heads /usr/bin/python3 catchment_containment.py [site ...]
"""
import sys
import numpy as np
from scipy.spatial import cKDTree
import domain_engine as DE
from site_experiment import read_flt, load_field_heads, SITES

SITES_ORDER = ['mbr', 'indian', 'feather_s_3dep', 'feather_n_3dep']
T_LIST = (2000.0, 3000.0, 5000.0, 7000.0, 10000.0, 15000.0)
CHAN_AREA = 2000.0     # min area (m^2) to be a "channel" node for snapping
SNAP_MAX = 20.0        # max field-head->channel snap distance (m) to keep a head
D_NEAR = 40.0          # field-head pair spacing (m) for the divide-separation diagnostic


def load_clip(key):
    cfg = SITES[key]
    z, west, north, res, nd = read_flt(cfg['flt']); z = np.where(z == nd, np.nan, z)
    field = load_field_heads(cfg['key'], cfg.get('nfilter')); nr, nc = z.shape
    cr = ((north - field[:, 1]) / res).astype(int); cc = ((field[:, 0] - west) / res).astype(int)
    ins = (cr >= 0) & (cr < nr) & (cc >= 0) & (cc < nc)
    R0, R1 = max(0, cr[ins].min() - 300), min(nr, cr[ins].max() + 300)
    C0, C1 = max(0, cc[ins].min() - 300), min(nc, cc[ins].max() + 300)
    zc = z[R0:R1, C0:C1]; X0, Y0 = west + C0 * res, north - R0 * res
    dem = np.where(np.isfinite(zc), zc, nd).astype(np.float32)
    return dem, nd, res, X0, Y0, field[ins]


def analyze(key):
    dem, nd, res, X0, Y0, field = load_clip(key)
    E = DE.derive(dem, nd, res)
    pxa = E['pxa']; ncon = E['ncon']; N = len(ncon)
    # snap field heads to channel nodes once
    chan = ncon * pxa >= CHAN_AREA; cn = np.where(chan)[0]
    cx = X0 + (E['co'][chan] + .5) * res; cy = Y0 - (E['ro'][chan] + .5) * res
    dsnap, cidx = cKDTree(np.column_stack([cx, cy])).query(field)
    keep = dsnap < SNAP_MAX
    hnodes = cn[cidx[keep]]                      # snapped channel node per kept head
    hxy = field[keep]
    nkept = len(hnodes)
    # near-pair index list for the divide-separation diagnostic
    pairs = []
    if nkept > 1:
        tr = cKDTree(hxy)
        for a, b in tr.query_pairs(D_NEAR):
            pairs.append((a, b))

    print('%s: %d field heads (%d snapped within %.0f m)' % (SITES[key]['name'], len(field), nkept, SNAP_MAX))
    print('  T_m2  nVal | contain purity collide  pos(head/mouth)  1to1 | nearpairs sep')
    for T in T_LIST:
        vals = DE.first_order_valleys(E, T=T)
        node2v = np.full(N, -1, np.int64)
        area_mouth = np.zeros(len(vals))
        for vid, v in enumerate(vals):
            node2v[v['cells']] = vid
            area_mouth[vid] = v['area_m2']
        vid_of = node2v[hnodes]                  # valley id per head (-1 if uncontained)
        contained = vid_of >= 0
        cont_frac = contained.mean() if nkept else np.nan
        vids = vid_of[contained]
        # purity / collisions
        if len(vids):
            uniq, cnts = np.unique(vids, return_counts=True)
            purity = float(np.mean(cnts == 1))                       # occupied valleys with 1 head
            per_head = cnts[np.searchsorted(uniq, vids)]
            collide = float(np.mean(per_head > 1))                   # heads sharing a valley
            one2one = len(uniq) / len(vids)
            pos = np.array([ncon[hnodes[k]] * pxa / max(area_mouth[vid_of[k]], 1e-9)
                            for k in range(nkept) if contained[k]])
            med_pos = float(np.median(pos))
        else:
            purity = collide = one2one = med_pos = np.nan
        # divide separation: near head-pairs placed in different valleys
        if pairs:
            sep = [int(vid_of[a] != vid_of[b]) for a, b in pairs if vid_of[a] >= 0 and vid_of[b] >= 0]
            sepstr = '%d/%d' % (sum(sep), len(sep)) if sep else '0/0'
        else:
            sepstr = '  n/a'
        print('  %5d %4d | %.2f    %.2f   %.2f    %.3f            %.2f | %s'
              % (T, len(vals), cont_frac, purity, collide, med_pos, one2one, sepstr), flush=True)
    print()


if __name__ == '__main__':
    sites = [a for a in sys.argv[1:] if a in SITES] or SITES_ORDER
    print('#4 CLUBB CATCHMENT/DIVIDE CONTAINMENT  (snap<%.0fm, chan>=%.0f m2)\n' % (SNAP_MAX, CHAN_AREA))
    for key in sites:
        analyze(key)
    print('Read: high CONTAIN + high PURITY + low COLLIDE + small POSITION + 1to1~1')
    print('      at some T => our first-order valleys/divides reproduce Clubb\'s first-order')
    print('      catchments (each head in its own valley, near the top). SEP = near head')
    print('      pairs our divides split into different valleys.')
