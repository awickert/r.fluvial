"""Valley heads (rivernetworkx.valleyheads) on the Trout Creek catchment,
southeastern Minnesota, from its lidar-derived 5 m DEM: what the marker that
worked on four 1 m lidar sites does here, parameter by parameter, and two
checks it was not fitted to.

Inputs, and what each is for (all under TROUT; none is written to):
  LongProfiles_5m/TroutCreek_DEM_5m.tif   the surface, 5 m, UTM 15N. The
      curvature is of this surface as it is; the routing (D8,
      rivernetworkx.dreich) is of it pit-filled (dreich.fill, min_slope 1e-4).
  LongProfiles_5m/chi/TroutCreek_5m_AllBasins.bil   the catchment: basin 38.
      Everything is cut to its bounding box plus MARGIN cells.
  LongProfiles_5m/trout5m_channel_extraction_Dsources.csv   the 311 DrEICH
      (chi-z) channel heads LSDTopoTools found on this DEM. Used ONLY for the
      first check; no parameter is set from them.

What is run: for every source at valley scale T (a cell of drainage area >= T
with no such cell draining to it) inside the basin, valleyheads.valley_heads
on its crest-to-junction flow path, for every combination of the parameters
listed in the table's header. Nothing is filtered.

The two checks:
  (1) A valley head is upstream of the channel head. Of the DrEICH heads with
      a source upstream of them, the fraction with a valley head upstream
      ('DrEICH above'); and the number of valley heads that lie on the flow
      path BELOW a DrEICH head ('below DrEICH').
  (2) At the four earlier sites the marker's drainage area was 1e3-4e3 m^2
      (dev/divide_heads/NOTE_two_locations.md). The fraction of valley heads
      here whose drainage area is in that band ('in band').

    python3 dev/valleyheads_trout.py [outdir]
"""
import itertools
import os
import sys

import numpy as np
from osgeo import gdal

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from rivernetworkx import dreich  # noqa: E402
from rivernetworkx import valleyheads as vh  # noqa: E402

gdal.UseExceptions()
TROUT = os.path.expanduser(
    '~/Dropbox/Papers/Completed/TroutCreek_Erosion_Shanti_AGeS2/LongProfiles_5m')
BASIN = 38
MARGIN = 20
# The parameters swept. In each tuple the first value is the prototype's (at
# its 1 m cells); the second smoothing and the second pair of along-path
# lengths are the prototype's counted in cells of this DEM (1.5, 7, and 6
# cells of 5 m).
T_LIST = (5000.0, 2000.0, 10000.0)            # m^2, valley scale of the sources
SMOOTHING = (1.5, 7.5)                        # m, Gaussian sigma
ALONG = ((7.0, 6.0), (35.0, 30.0))            # m, (running mean, sustained reach)
THRESHOLD = (0.10, 0.03, 0.01, 0.003, 0.001, 0.0)   # 1/m
BAND = (1e3, 4e3)                             # m^2, check (2)


def read(path):
    d = gdal.Open(path)
    return d.GetRasterBand(1).ReadAsArray().astype(float), d.GetGeoTransform()


def load():
    """The basin's DEM, its routing, and the DrEICH heads in it, as a dict."""
    dem, gt = read(TROUT + '/TroutCreek_DEM_5m.tif')
    basin, _ = read(TROUT + '/chi/TroutCreek_5m_AllBasins.bil')
    dx = gt[1]
    rows, cols = np.nonzero(basin == BASIN)
    r0, r1 = max(rows.min() - MARGIN, 0), min(rows.max() + MARGIN + 1, dem.shape[0])
    c0, c1 = max(cols.min() - MARGIN, 0), min(cols.max() + MARGIN + 1, dem.shape[1])
    dem, inb = dem[r0:r1, c0:c1], basin[r0:r1, c0:c1] == BASIN
    filled = dreich.fill(dem.astype('f4'), cellsize=dx)
    fi = dreich.build_flowinfo(filled, cellsize=dx)
    dreich.contributing_area(fi)
    dreich.build_svector(fi)
    dreich.distance_from_outlet(fi)
    inside = inb[fi['row_of'], fi['col_of']]
    src = np.loadtxt(TROUT + '/trout5m_channel_extraction_Dsources.csv',
                     delimiter=',', skiprows=1, usecols=(1, 2))
    hj = np.floor((src[:, 0] - gt[0]) / dx).astype(int) - c0
    hi = np.floor((gt[3] - src[:, 1]) / dx).astype(int) - r0
    ok = (hi >= 0) & (hi < dem.shape[0]) & (hj >= 0) & (hj < dem.shape[1])
    dh = fi['NodeIndex'][hi[ok], hj[ok]]
    dh = np.unique(dh[(dh >= 0) & inside[dh]])
    return dict(dem=dem, filled=filled, fi=fi, inside=inside, inb=inb, dx=dx,
                gt=gt, r0=r0, c0=c0, dreich_heads=dh, n_dreich_all=len(src))


def upstream_mask(fi, nodes):
    """True at every node strictly upstream of any of ``nodes``."""
    up = np.zeros(fi['N'], dtype=bool)
    SV, SVI, nc = fi['SVector'], fi['SVectorIndex'], fi['ncontrib']
    for n in np.asarray(nodes).tolist():
        up[SV[SVI[n] + 1:SVI[n] + nc[n]]] = True
    return up


def main(outdir):
    L = load()
    fi, dx, inside, dh = L['fi'], L['dx'], L['inside'], L['dreich_heads']
    area = fi['ncontrib'] * dx * dx
    print('DEM cut to %d x %d cells of %g m; basin %d: %d cells, %.2f km^2'
          % (L['dem'].shape + (dx, BASIN, L['inb'].sum(), L['inb'].sum() * dx**2 / 1e6)))
    print('DrEICH heads in the basin: %d of %d; their drainage area [m^2]: '
          '10th percentile %.0f, median %.0f, 90th %.0f'
          % ((dh.size, L['n_dreich_all']) + tuple(np.percentile(area[dh], [10, 50, 90]))))
    above_dreich = upstream_mask(fi, dh)            # strictly upstream of a DrEICH head
    below_dreich = np.zeros(fi['N'], dtype=bool)    # strictly downstream of one
    for h in dh.tolist():
        k = int(fi['recv'][h])
        while not below_dreich[k]:
            below_dreich[k] = True
            if fi['recv'][k] == k:
                break
            k = int(fi['recv'][k])

    print('\nTangential curvature [1/m] of the unfilled DEM, by smoothing length:')
    tcs = {}
    for sig in SMOOTHING:
        tcs[sig] = vh.tangential_curvature(L['dem'], dx, sig)
        t = tcs[sig][fi['row_of'], fi['col_of']]
        print('  sigma %.1f m: over the basin\'s cells, median %.4f, 90th percentile '
              '%.4f, 99th %.4f, 99.9th %.4f; at the DrEICH heads, 10th %.4f, median '
              '%.4f, 90th %.4f' % ((sig,) + tuple(np.percentile(t[inside], [50, 90, 99, 99.9]))
                                    + tuple(np.percentile(t[dh], [10, 50, 90]))))

    print('\nColumns: T [m^2] valley scale of the sources; sigma [m] Gaussian smoothing; '
          'mean, reach [m] the along-path running mean and sustained reach; thr [1/m] '
          'the curvature threshold; sources: in the basin; found: sources whose path '
          'has a valley head; heads: distinct valley-head cells; A10, A50, A90 [m^2]: '
          'percentiles of the distinct heads\' drainage area; in band: fraction of '
          'them with %g <= A <= %g m^2; DrEICH above: of the DrEICH heads with a '
          'source upstream, the fraction with a valley head upstream; below DrEICH: '
          'distinct valley heads on a flow path below a DrEICH head.' % BAND)
    print('%6s %5s %4s %5s %6s | %7s %6s %6s | %7s %7s %8s | %7s | %12s %12s'
          % ('T', 'sigma', 'mean', 'reach', 'thr', 'sources', 'found', 'heads',
             'A10', 'A50', 'A90', 'in band', 'DrEICH above', 'below DrEICH'))
    rows = []
    for T in T_LIST:
        s = dreich.get_sources(fi, max(2, int(round(T / dx**2))))
        s = s[inside[s]]
        has_source = np.array([np.isin(s, fi['SVector'][fi['SVectorIndex'][h]:
                                                        fi['SVectorIndex'][h] + fi['ncontrib'][h]]).any()
                               for h in dh.tolist()])
        for sig, (mean, reach), thr in itertools.product(SMOOTHING, ALONG, THRESHOLD):
            out = vh.valley_heads(fi, tcs[sig], s, threshold=thr, along_length=mean,
                                  sustain_length=reach)
            heads = np.unique(out['head'][out['head'] >= 0])
            is_head = np.zeros(fi['N'], dtype=bool)
            is_head[heads] = True
            up = np.array([is_head[fi['SVector'][fi['SVectorIndex'][h] + 1:
                                                 fi['SVectorIndex'][h] + fi['ncontrib'][h]]].any()
                           for h in dh.tolist()])
            a = area[heads]
            pct = np.percentile(a, [10, 50, 90]) if heads.size else (np.nan,) * 3
            band = np.mean((a >= BAND[0]) & (a <= BAND[1])) if heads.size else np.nan
            row = (T, sig, mean, reach, thr, s.size, int((out['head'] >= 0).sum()),
                   heads.size) + tuple(pct) + (band, up[has_source].mean(),
                                               int(below_dreich[heads].sum()))
            rows.append(row)
            print('%6.0f %5.1f %4.0f %5.0f %6.3f | %7d %6d %6d | %7.0f %7.0f %8.0f | '
                  '%7.2f | %12.2f %12d' % row, flush=True)
        print('    (DrEICH heads with a source at this T upstream: %d of %d)'
              % (has_source.sum(), dh.size))
    np.savetxt(os.path.join(outdir, 'sweep.csv'), np.array(rows), delimiter=',',
               header='T_m2,sigma_m,mean_m,reach_m,threshold_per_m,sources,found,'
               'heads,A10_m2,A50_m2,A90_m2,in_band,dreich_above,below_dreich', comments='')


def write_heads(outdir, T, sig, mean, reach, thr):
    """The distinct valley heads of one row of the table, as id,x,y (cell
    centers), in the layout of the DrEICH sources file."""
    L = load()
    fi, dx, gt = L['fi'], L['dx'], L['gt']
    s = dreich.get_sources(fi, max(2, int(round(T / dx**2))))
    s = s[L['inside'][s]]
    out = vh.valley_heads(fi, vh.tangential_curvature(L['dem'], dx, sig), s,
                          threshold=thr, along_length=mean, sustain_length=reach)
    heads = np.unique(out['head'][out['head'] >= 0])
    x = gt[0] + (L['c0'] + fi['col_of'][heads] + 0.5) * dx
    y = gt[3] - (L['r0'] + fi['row_of'][heads] + 0.5) * dx
    path = os.path.join(outdir, 'heads_T%g_sigma%g_mean%g_reach%g_thr%g.csv'
                        % (T, sig, mean, reach, thr))
    np.savetxt(path, np.column_stack((np.arange(heads.size), x, y)),
               fmt=('%d', '%.1f', '%.1f'), delimiter=',', header='id,x,y', comments='')
    print('%d valley heads written to %s' % (heads.size, path))


if __name__ == '__main__':
    # python3 dev/valleyheads_trout.py [outdir]                          the table
    # python3 dev/valleyheads_trout.py outdir heads T sigma mean reach thr   one row's heads
    out = sys.argv[1] if len(sys.argv) > 1 else os.path.join(
        os.path.dirname(os.path.abspath(__file__)), 'valleyheads_trout')
    os.makedirs(out, exist_ok=True)
    if len(sys.argv) > 2 and sys.argv[2] == 'heads':
        write_heads(out, *[float(v) for v in sys.argv[3:8]])
    else:
        print(__doc__)
        main(out)
