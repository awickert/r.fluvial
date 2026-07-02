"""Clean CALIFORNIA-only overlay: Feather River South + North DEM hillshades
(clearly labelled, no chance of confusing with the Ohio sites) + Clubb's 15 Feather
channel heads, for viewing against Google Earth imagery. Zoom to lon ~-121.3.
Run: PROJ_DATA=<proj.db dir> PYTHONPATH=<repo>:<repo>/dev/divide_heads /usr/bin/python3 make_feather_kmz.py
"""
import zipfile
from io import BytesIO
import numpy as np
import matplotlib
matplotlib.use('Agg')
from matplotlib.colors import LightSource
from PIL import Image
from pyproj import Transformer
from site_experiment import read_flt, load_field_heads, SITES

OUT = '/home/awickert/Downloads/clubb_california_feather.kmz'
MARGIN = 400
JOBS = [('feather_s', '10N', 'ff00ff00', 'CALIFORNIA - Feather River SOUTH'),
        ('feather_n', '10N', 'ff00ffff', 'CALIFORNIA - Feather River NORTH')]
_tf = {}


def to_lonlat(E, N, zone):
    epsg = 32600 + int(''.join(c for c in zone if c.isdigit()))
    _tf.setdefault(epsg, Transformer.from_crs('EPSG:%d' % epsg, 'EPSG:4326', always_xy=True))
    return _tf[epsg].transform(E, N)


kml_parts, pngs = [], {}
for key, zone, color, label in JOBS:
    cfg = SITES[key]
    z, west, north, res, nd = read_flt(cfg['flt']); z = np.where(z == nd, np.nan, z)
    field = load_field_heads(cfg['key'], cfg.get('nfilter'))
    nr, nc = z.shape
    cr = ((north - field[:, 1]) / res).astype(int); cc = ((field[:, 0] - west) / res).astype(int)
    ins = (cr >= 0) & (cr < nr) & (cc >= 0) & (cc < nc)
    R0, R1 = max(0, cr[ins].min() - MARGIN), min(nr, cr[ins].max() + MARGIN)
    C0, C1 = max(0, cc[ins].min() - MARGIN), min(nc, cc[ins].max() + MARGIN)
    zc = z[R0:R1, C0:C1]; H, W = zc.shape
    X0 = west + C0 * res; Ytop = north - R0 * res
    ls = LightSource(azdeg=315, altdeg=45)
    hs = ls.hillshade(np.where(np.isfinite(zc), zc, np.nanmin(zc)), vert_exag=2, dx=res, dy=res)
    g = (np.clip(hs, 0, 1) * 255).astype(np.uint8)
    rgba = np.zeros((H, W, 4), np.uint8); rgba[..., 0] = rgba[..., 1] = rgba[..., 2] = g
    rgba[..., 3] = np.where(np.isfinite(zc), 170, 0).astype(np.uint8)
    fn = 'hs_%s.png' % key
    buf = BytesIO(); Image.fromarray(rgba, 'RGBA').save(buf, 'PNG'); pngs[fn] = buf.getvalue()
    corners = [(X0, Ytop - H * res), (X0 + W * res, Ytop - H * res),
               (X0 + W * res, Ytop), (X0, Ytop)]           # SW, SE, NE, NW
    quad = ' '.join('%.7f,%.7f' % to_lonlat(E, N, zone) for E, N in corners)
    pins = []
    for k in np.where(ins)[0]:
        lon, lat = to_lonlat(field[k, 0], field[k, 1], zone)
        pins.append('<Placemark><styleUrl>#s_%s</styleUrl>'
                    '<Point><coordinates>%.7f,%.7f,0</coordinates></Point></Placemark>' % (key, lon, lat))
    kml_parts.append(
        '<Style id="s_%s"><IconStyle><color>%s</color>'
        '<Icon><href>http://maps.google.com/mapfiles/kml/pushpin/wht-pushpin.png</href></Icon></IconStyle></Style>'
        '<Folder><name>%s</name>'
        '<GroundOverlay><name>%s hillshade</name><Icon><href>%s</href></Icon>'
        '<gx:LatLonQuad><coordinates>%s</coordinates></gx:LatLonQuad></GroundOverlay>'
        '<Folder><name>%s field heads (n=%d)</name>%s</Folder></Folder>'
        % (key, color, label, label, fn, quad, label, len(pins), ''.join(pins)))
    print('%s: clip %dx%d, %d heads, center lon~%.2f'
          % (label, H, W, len(pins), to_lonlat(X0 + W * res / 2, Ytop - H * res / 2, zone)[0]))

kml = ('<?xml version="1.0" encoding="UTF-8"?>\n'
       '<kml xmlns="http://www.opengis.net/kml/2.2" xmlns:gx="http://www.google.com/kml/ext/2.2">'
       '<Document><name>Clubb CALIFORNIA (Feather River) heads + DEM hillshade</name>'
       + ''.join(kml_parts) + '</Document></kml>')
with zipfile.ZipFile(OUT, 'w', zipfile.ZIP_DEFLATED) as zf:
    zf.writestr('doc.kml', kml)
    for fn, data in pngs.items():
        zf.writestr(fn, data)
print('wrote %s' % OUT)
