"""Write a finished run's elevation as GeoTIFFs and .npy, at the model's cell size and block-averaged.

    python3 export_dem.py runs/NAME          (system python3: numpy and GDAL, no landlab)

Reads runs/NAME/z.npy (rows south to north, all nodes) and params.json. The three closed edges
(east, north, west) carry no elevation of their own (they hold the millimeter roughness of the
start), so they are cut off. The south, open row (z = 0, the outlets) is kept. What is written,
all north-up (row 0 is the north row), elevation in meters, float64:
  dem_<dx>m.tif, dem_<dx>m.npy      the model's nodes, one cell per node
  dem_10m.tif, dem_10m.npy          the mean of each 10 m x 10 m block of those cells
  dem_30m.tif, dem_30m.npy          the mean of each 30 m x 30 m block
If the directory is a snapshot of a layered run (run_layered.py: K.npy, D.npy, layer.npy, E.npy
beside z.npy), those are written on the model's nodes too, cut the same way:
  K_<dx>m.tif [m^(1-2m)/yr], D_<dx>m.tif [m^2/yr], layer_<dx>m.tif (the layer index, as float),
  E_<dx>m.tif (erosion rate, m/yr); no .npy copies (the full-node .npy are already there).
If dzdt_over_U.npy is there (run_lem.py: the mean rate of change of each node over the last
stretch of the run, over U), it is written as dzdt_over_U_<dx>m.tif.
Blocks are counted from the south-west corner, so the outlet row is inside the southern blocks;
rows or columns left over at the north and east (when the size is not a multiple) are dropped,
and the script says how many.
CRS EPSG:26915 (NAD83 / UTM 15N), chosen only so that the units are meters; the south-west
corner of the south-west cell is put at E 500000, N 4900000, which is arbitrary.
"""
import json
import os
import sys

import numpy as np
from osgeo import gdal, osr

gdal.UseExceptions()
X0, Y0, EPSG = 500000., 4900000., 26915
BLOCKS_M = (10., 30.)


def write(path, arr_north_up, cell, npy=True):
    ny, nx = arr_north_up.shape
    ds = gdal.GetDriverByName("GTiff").Create(path, nx, ny, 1, gdal.GDT_Float64,
                                              ["COMPRESS=DEFLATE", "PREDICTOR=3", "TILED=YES"])
    ds.SetGeoTransform((X0, cell, 0., Y0 + ny * cell, 0., -cell))
    srs = osr.SpatialReference()
    srs.ImportFromEPSG(EPSG)
    ds.SetProjection(srs.ExportToWkt())
    ds.GetRasterBand(1).WriteArray(arr_north_up)
    ds.FlushCache()
    ds = None
    if npy:
        np.save(path[:-4] + ".npy", arr_north_up)
    print("wrote %s  %d rows x %d columns of %g m  values %.6g to %.6g" % (
        path, ny, nx, cell, arr_north_up.min(), arr_north_up.max()))


def main(run):
    p = json.load(open(os.path.join(run, "params.json")))
    dx = p["dx_m"]
    z = np.load(os.path.join(run, "z.npy"))
    z = z[:-1, 1:-1]                       # south row kept; north, west, east edges cut
    print("input %s: %d rows x %d columns kept of %s nodes" % (run, z.shape[0], z.shape[1],
                                                               (p["nrows"], p["ncols"])))
    write(os.path.join(run, "dem_%gm.tif" % dx), z[::-1], dx)
    for nm in ("K", "D", "layer", "E", "dzdt_over_U"):
        f = os.path.join(run, nm + ".npy")
        if os.path.exists(f):
            write(os.path.join(run, "%s_%gm.tif" % (nm, dx)),
                  np.load(f)[:-1, 1:-1][::-1].astype(float), dx, npy=False)
    for b in BLOCKS_M:
        k = int(round(b / dx))
        ny, nx = (z.shape[0] // k) * k, (z.shape[1] // k) * k
        print("%g m blocks: %d x %d cells each; dropped %d north rows and %d east columns" % (
            b, k, k, z.shape[0] - ny, z.shape[1] - nx))
        zb = z[:ny, :nx].reshape(ny // k, k, nx // k, k).mean(axis=(1, 3))
        write(os.path.join(run, "dem_%gm.tif" % b), zb[::-1], b)


if __name__ == "__main__":
    main(sys.argv[1].rstrip("/"))
