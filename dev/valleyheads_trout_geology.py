"""Does the tangential curvature - drainage area relation on Trout Creek differ
between bedrock units? And do the heads (DrEICH channel heads; valley heads at
one threshold) sit at different drainage areas on different units?

If curvature against area is the same on every unit, a curvature threshold
carries no geologic signal of its own on this DEM. If it differs, it carries
some.

Inputs (none is written to):
  the Trout Creek DEM, basin raster, and DrEICH sources, as in
      valleyheads_trout.py (same loading, same routing).
  BEDROCK  bg_polygon_win.shp, the bedrock geology polygons of the Geologic
      Atlas of Winona County, Minnesota (Minnesota Geological Survey County
      Atlas C-34, Part A, Plate 2, 2014; https://hdl.handle.net/11299/164935),
      EPSG:26915, mapped at 1:100,000. Its MAP_LABEL is rasterized onto the
      DEM's grid (cell centers). The DEM is WGS 84 / UTM 15N; the meter or so
      between the datums is ignored.

A cell's unit is the bedrock mapped under it. The units are a stack, so a
unit is also a position in the landscape (the dolomites cap the uplands; the
sandstones crop out down the valley sides): unit and position are not
separated here.

Tabulated, per unit: the basin's cells; by drainage-area bin, the median
tangential curvature (smoothing SIGMA) and the fraction of cells where it is
positive; the DrEICH heads on the unit and their drainage areas; and the
valley heads of one row of the valleyheads_trout.py sweep (ROW; not a chosen
value) and theirs.

    python3 dev/valleyheads_trout_geology.py BEDROCK [outdir]
"""
import os
import sys

import numpy as np
from osgeo import gdal, ogr

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import valleyheads_trout as vt  # noqa: E402
from rivernetworkx import dreich  # noqa: E402
from rivernetworkx import valleyheads as vh  # noqa: E402

gdal.UseExceptions()
SIGMA = 1.5                                   # m
BINS = (25, 100, 300, 1e3, 3e3, 1e4, 3e4, 1e5, 1e6)   # m^2
ROW = dict(T=5000.0, mean=7.0, reach=6.0, thr=0.003)   # the row the grid was rebuilt from


def rasterize(shp, L):
    """MAP_LABEL of the polygons under each cell of the cut DEM: (codes, {code: label, name})."""
    nr, nc = L['dem'].shape
    gt, dx = L['gt'], L['dx']
    mem = gdal.GetDriverByName('MEM').Create('', nc, nr, 1, gdal.GDT_Byte)
    mem.SetGeoTransform((gt[0] + L['c0'] * dx, dx, 0, gt[3] - L['r0'] * dx, 0, -dx))
    ds = ogr.Open(shp)
    lyr = ds.GetLayer()
    names = {}
    for f in lyr:
        names[f.GetField('MAP_LABEL')] = f.GetField('DESCRIPTN')
    key = {}
    for c, label in enumerate(sorted(names), start=1):
        lyr.SetAttributeFilter("MAP_LABEL = '%s'" % label)
        gdal.RasterizeLayer(mem, [1], lyr, burn_values=[c])
        key[c] = (label, names[label])
    return mem.ReadAsArray(), key


def main(shp, outdir):
    L = vt.load()
    fi, dx, inside, dh = L['fi'], L['dx'], L['inside'], L['dreich_heads']
    area = fi['ncontrib'] * dx * dx
    codes, key = rasterize(shp, L)
    unit = codes[fi['row_of'], fi['col_of']]
    tc = vh.tangential_curvature(L['dem'], dx, SIGMA)
    t = tc[fi['row_of'], fi['col_of']]
    s = dreich.get_sources(fi, int(round(ROW['T'] / dx**2)))
    s = s[inside[s]]
    out = vh.valley_heads(fi, tc, s, threshold=ROW['thr'], along_length=ROW['mean'],
                          sustain_length=ROW['reach'])
    heads = np.unique(out['head'][out['head'] >= 0])
    print('basin cells: %d; with no unit of this map under them: %d'
          % (inside.sum(), (inside & (unit == 0)).sum()))
    present = [c for c in key if (inside & (unit == c)).sum()]
    print('\nMedian tangential curvature [1/m, x 1000] (smoothing %g m) and, in '
          'parentheses, the fraction of cells where it is positive, by D8 drainage '
          'area [m^2] and bedrock unit. A dash: fewer than 100 cells.' % SIGMA)
    print('%-26s %9s |' % ('unit', 'cells') + ''.join(
        ' %6g-%-6g |' % (a, b) for a, b in zip(BINS[:-1], BINS[1:])))
    for c in present + [None]:
        m0 = inside & ((unit == c) if c else (unit > 0))
        line = '%-26s %9d |' % (('%s %s' % key[c])[:26] if c else 'all units', m0.sum())
        for a, b in zip(BINS[:-1], BINS[1:]):
            m = m0 & (area >= a) & (area < b)
            line += (' %5.2f (%.2f)  |' % (1e3 * np.median(t[m]), (t[m] > 0).mean())
                     if m.sum() >= 100 else '      -        |')
        print(line)

    def by_unit(nodes, name):
        print('\n%s, by the unit under them: number, and their D8 drainage area '
              '[m^2]: 25th percentile, median, 75th.' % name)
        for c in present + [None]:
            m = (unit[nodes] == c) if c else np.ones(nodes.size, dtype=bool)
            if m.sum():
                print('  %-26s %5d | %8.0f %8.0f %8.0f'
                      % (((('%s %s' % key[c])[:26] if c else 'all'), m.sum())
                         + tuple(np.percentile(area[nodes][m], [25, 50, 75]))))
    by_unit(dh, 'DrEICH channel heads')
    by_unit(heads, 'Valley heads (T %(T)g m^2, mean %(mean)g m, reach %(reach)g m, '
            'threshold %(thr)g per m; smoothing ' % ROW + '%g m)' % SIGMA)
    # drainage density of the DrEICH network by unit: channel cells / cells
    chan = np.zeros(fi['N'], dtype=bool)
    for h in dh.tolist():
        k = h
        while inside[k] and not chan[k]:
            chan[k] = True
            if fi['recv'][k] == k:
                break
            k = int(fi['recv'][k])
    print('\nCells of the D8 network below the DrEICH heads per 1000 basin cells, by '
          'the unit under them:')
    for c in present:
        m = inside & (unit == c)
        print('  %-26s %6.2f' % (('%s %s' % key[c])[:26], 1e3 * chan[m].sum() / m.sum()))


if __name__ == '__main__':
    out = sys.argv[2] if len(sys.argv) > 2 else os.path.join(
        os.path.dirname(os.path.abspath(__file__)), 'valleyheads_trout')
    print(__doc__)
    main(sys.argv[1], out)
