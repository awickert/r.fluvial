"""DEFINITIVE Feather test: clean (pre-Feather Ohio-validated) method=divides on the
USGS 3DEP 1 m ground-classified bare-earth DEMs -- both South and North. This is the
first Feather test on data we fully trust (roughness std 0.34-0.38 m, ~ MBR). Answers:
is the Feather channel-head mismatch real geomorphology, or was it ever the DEM?
Run: PYTHONPATH=<repo>:<repo>/dev/divide_heads /usr/bin/python3 rerun_feather_3dep.py
"""
from site_experiment import run_site

summary = []
for key in ['feather_s_3dep', 'feather_n_3dep']:
    print('\n' + '=' * 78)
    r = run_site(key)                                      # clean default detector
    summary.append((r['site'], r['n_field_in'], r['field_dens'], r['matched']))

print('\n\n### USGS 3DEP bare-earth Feather -- density-matched summary (clean default) ###')
print('%-34s nHd  dens | recall@30 recall@50 prec@50 median_m' % 'site')
for site, nfin, dens, (r30, r50, prc, med) in summary:
    print('%-34s %3d %5.1f | %.2f      %.2f      %.2f    %.1f'
          % (site, nfin, dens, r30, r50, prc, med))
print('\nAnchors: Ohio bare earth recall@50 ~0.85 @ ~20 m | Zmin-South (canopy-residual) 0.10 @ 161 m')
