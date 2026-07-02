"""Export Clubb et al. field-mapped channel heads to a KMZ for viewing in Google
Earth against topography/imagery. Reads the 3-site spreadsheet, reprojects each
point from its UTM zone (per-row, WGS84) to lon/lat, and writes colour-coded
folders (Feather split N/S at N=4,394,000, as we analyse them).
Run: PROJ_DATA=<proj.db dir> /usr/bin/python3 make_clubb_kmz.py
"""
import os
import zipfile
import xml.sax.saxutils as sx
import openpyxl
from pyproj import Transformer

XLSX = '/home/awickert/Downloads/Channel_head_coords.xlsx'
OUT = '/home/awickert/Downloads/clubb_channel_heads.kmz'
FEATHER_SPLIT = 4394000.0
# KML colours are aabbggrr (alpha,blue,green,red)
GROUPS = {                                                 # order -> folder order
    'Mid Bailey Run, OH': ('ff0000ff', 'Bailey'),          # red
    'Indian Creek, OH':   ('ffff0000', 'Indian'),          # blue
    'Feather River South, CA': ('ff00ff00', 'Feather'),    # green
    'Feather River North, CA': ('ff00ffff', 'Feather'),    # yellow
}
_tf = {}                                                   # cache Transformers per epsg


def to_lonlat(E, N, zone):
    epsg = 32600 + int(''.join(c for c in zone if c.isdigit()))   # WGS84 UTM N
    if epsg not in _tf:
        _tf[epsg] = Transformer.from_crs('EPSG:%d' % epsg, 'EPSG:4326', always_xy=True)
    return _tf[epsg].transform(E, N)


def group_of(site, N):
    if 'Feather' in site:
        return 'Feather River %s, CA' % ('South' if N < FEATHER_SPLIT else 'North')
    if 'Bailey' in site:
        return 'Mid Bailey Run, OH'
    if 'Indian' in site:
        return 'Indian Creek, OH'
    return site


wb = openpyxl.load_workbook(XLSX, data_only=True, read_only=True)
ws = wb['Sheet1']
rows = {g: [] for g in GROUPS}
for r in ws.iter_rows(min_row=3, values_only=True):
    site = r[0]
    if not site:
        continue
    N, E, zone = float(r[2]), float(r[3]), str(r[4])
    hid = str(r[1]) if r[1] is not None else '?'
    g = group_of(site, N)
    lon, lat = to_lonlat(E, N, zone)
    rows.setdefault(g, []).append((hid, lon, lat, E, N, zone))

styles, folders = [], []
for g, (color, _) in GROUPS.items():
    sid = 's_' + g.split(',')[0].replace(' ', '_')
    styles.append(
        '<Style id="%s"><IconStyle><color>%s</color><scale>1.1</scale>'
        '<Icon><href>http://maps.google.com/mapfiles/kml/pushpin/wht-pushpin.png</href></Icon>'
        '</IconStyle><LabelStyle><scale>0.8</scale></LabelStyle></Style>' % (sid, color))
    pins = []
    for hid, lon, lat, E, N, zone in rows.get(g, []):
        desc = 'Clubb et al. channel head %s\n%s\nUTM %s: E=%.1f N=%.1f' % (hid, g, zone, E, N)
        pins.append(
            '<Placemark><name>%s</name><styleUrl>#%s</styleUrl>'
            '<description>%s</description>'
            '<Point><coordinates>%.7f,%.7f,0</coordinates></Point></Placemark>'
            % (sx.escape(hid), sid, sx.escape(desc), lon, lat))
    folders.append('<Folder><name>%s (n=%d)</name>%s</Folder>' % (sx.escape(g), len(rows.get(g, [])), ''.join(pins)))

kml = ('<?xml version="1.0" encoding="UTF-8"?>\n'
       '<kml xmlns="http://www.opengis.net/kml/2.2"><Document>'
       '<name>Clubb et al. field-mapped channel heads</name>'
       + ''.join(styles) + ''.join(folders) + '</Document></kml>')

with zipfile.ZipFile(OUT, 'w', zipfile.ZIP_DEFLATED) as z:
    z.writestr('doc.kml', kml)

total = sum(len(v) for v in rows.values())
for g in GROUPS:
    print('  %-28s %3d heads' % (g, len(rows.get(g, []))))
print('wrote %s  (%d heads total)' % (OUT, total))
