"""Decisive registration test: overlay the DEM HILLSHADE (topography) on Google Earth
imagery, together with Clubb's field channel heads, for MBR and Feather South. Lets
us see whether (a) DEM valleys align with imagery channels [registration OK] and
(b) Clubb's heads sit on the valley axes or off them. If topography aligns with
imagery but Clubb's points don't, the benchmark -- not our method -- is the issue.

Per site: clip the DEM around the field heads, render a semi-transparent hillshade
PNG, reproject the four clip corners (per-site UTM, WGS84) to lon/lat, and place it
as a gx:LatLonQuad GroundOverlay. Field heads added as pins.
Run: PROJ_DATA=<proj.db dir> PYTHONPATH=<repo>:<repo>/dev/divide_heads /usr/bin/python3 make_dem_overlay_kmz.py
"""
import zipfile
import numpy as np
import matplotlib
matplotlib.use('Agg')
from matplotlib.colors import LightSource
from PIL import Image
from pyproj import Transformer
from site_experiment import read_flt, load_field_heads, SITES

OUT = '/home/awickert/Downloads/clubb_dem_overlay.kmz'
MARGIN = 400
JOBS = [('mbr', '17N', 'ff0000ff'), ('feather_s', '10N', 'ff00ff00')]
_tf = {}


def to_lonlat(E, N, zone):
    epsg = 32600 + int(''.join(c for c in zone if c.isdigit()))
    if epsg not in _tf:
        _tf[epsg] = Transformer.from_crs('EPSG:%d' % epsg, 'EPSG:4326', always_xy=True)
    return _tf[epsg].transform(E, N)


kml_parts, pngs = [], {}
for key, zone, color in JOBS:
    cfg = SITES[key]
    z, west, north, res, nd = read_flt(cfg['flt']); z = np.where(z == nd, np.nan, z)
    field = load_field_heads(cfg['key'], cfg.get('nfilter'))
    nr, nc = z.shape
    cr = ((north - field[:, 1]) / res).astype(int); cc = ((field[:, 0] - west) / res).astype(int)
    ins = (cr >= 0) & (cr < nr) & (cc >= 0) & (cc < nc)
    R0, R1 = max(0, cr[ins].min() - MARGIN), min(nr, cr[ins].max() + MARGIN)
    C0, C1 = max(0, cc[ins].min() - MARGIN), min(nc, cc[ins].max() + MARGIN)
    zc = z[R0:R1, C0:C1]; H, W = zc.shape
    X0 = west + C0 * res; Ytop = north - R0 * res          # UTM of clip top-left (NW)
    # hillshade -> RGBA (grey, nodata transparent)
    ls = LightSource(azdeg=315, altdeg=45)
    hs = ls.hillshade(np.where(np.isfinite(zc), zc, np.nanmin(zc)), vert_exag=2, dx=res, dy=res)
    g = (np.clip(hs, 0, 1) * 255).astype(np.uint8)
    rgba = np.zeros((H, W, 4), np.uint8); rgba[..., 0] = rgba[..., 1] = rgba[..., 2] = g
    rgba[..., 3] = np.where(np.isfinite(zc), 170, 0).astype(np.uint8)   # ~67% opacity, nodata clear
    fn = 'hs_%s.png' % key
    from io import BytesIO
    buf = BytesIO(); Image.fromarray(rgba, 'RGBA').save(buf, 'PNG'); pngs[fn] = buf.getvalue()
    # four corners (image LL,LR,UR,UL = SW,SE,NE,NW) -> lon,lat
    corners_utm = [(X0, Ytop - H * res), (X0 + W * res, Ytop - H * res),
                   (X0 + W * res, Ytop), (X0, Ytop)]        # SW, SE, NE, NW
    quad = ' '.join('%.7f,%.7f' % to_lonlat(E, N, zone) for E, N in corners_utm)
    pins = []
    for k in np.where(ins)[0]:
        lon, lat = to_lonlat(field[k, 0], field[k, 1], zone)
        pins.append('<Placemark><styleUrl>#s_%s</styleUrl>'
                    '<Point><coordinates>%.7f,%.7f,0</coordinates></Point></Placemark>' % (key, lon, lat))
    kml_parts.append(
        '<Style id="s_%s"><IconStyle><color>%s</color><scale>1.0</scale>'
        '<Icon><href>http://maps.google.com/mapfiles/kml/pushpin/wht-pushpin.png</href></Icon></IconStyle></Style>'
        '<Folder><name>%s</name>'
        '<GroundOverlay><name>DEM hillshade</name><Icon><href>%s</href></Icon>'
        '<gx:LatLonQuad><coordinates>%s</coordinates></gx:LatLonQuad></GroundOverlay>'
        '<Folder><name>Clubb heads (n=%d)</name>%s</Folder></Folder>'
        % (key, color, cfg['name'], fn, quad, len(pins), ''.join(pins)))
    print('%s: clip %dx%d, %d heads' % (cfg['name'], H, W, len(pins)))

kml = ('<?xml version="1.0" encoding="UTF-8"?>\n'
       '<kml xmlns="http://www.opengis.net/kml/2.2" xmlns:gx="http://www.google.com/kml/ext/2.2">'
       '<Document><name>Clubb heads vs DEM topography (registration check)</name>'
       + ''.join(kml_parts) + '</Document></kml>')
with zipfile.ZipFile(OUT, 'w', zipfile.ZIP_DEFLATED) as zf:
    zf.writestr('doc.kml', kml)
    for fn, data in pngs.items():
        zf.writestr(fn, data)
print('wrote %s' % OUT)
