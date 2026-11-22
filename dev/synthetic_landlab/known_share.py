"""The known share of the erosion that stream power does, at every cell of a
run of run_lem.py or a snapshot of run_layered.py.

    I = K A^m S / E
K is the run's (params.json) or, where RUN/K_2m.tif exists (a layered
snapshot), each cell's own; E is U or, where RUN/E_2m.tif exists, each cell's
erosion rate over the window before the snapshot; I is nan where
E < E_MIN_OVER_U * U (the ratio means nothing on ground that is not eroding).
A, S are the caller's (D8 area; the drop to the D8 receiver over the step).
"""
import json
import os

import numpy as np
from osgeo import gdal

gdal.UseExceptions()
E_MIN_OVER_U = 0.01


def load(run):
    """params, and per-raster-cell K, D, E (2-D arrays, row 0 north) with
    `layered` True where they came from the snapshot's rasters."""
    p = json.load(open(os.path.join(run, 'params.json')))
    shape = gdal.Open(os.path.join(run, 'dem_2m.tif')).ReadAsArray().shape
    out, layered = {}, False
    for key, name, base in (('K', 'K_2m.tif', p['K']), ('D', 'D_2m.tif', p['D_m2_per_yr']),
                            ('E', 'E_2m.tif', p['U_m_per_yr'])):
        f = os.path.join(run, name)
        if os.path.exists(f):
            out[key] = gdal.Open(f).ReadAsArray().astype(float)
            layered = True
        else:
            out[key] = np.full(shape, float(base))
    return p, out, layered


def share(p, fields, row_of, col_of, area, slope):
    K = fields['K'][row_of, col_of]
    E = fields['E'][row_of, col_of]
    with np.errstate(divide='ignore', invalid='ignore'):
        I = K * area ** p['m'] * slope / E
    I[E < E_MIN_OVER_U * p['U_m_per_yr']] = np.nan
    return I
