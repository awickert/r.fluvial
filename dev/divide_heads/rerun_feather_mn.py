"""Diagnostic: does the chi concavity m/n explain our Feather recall gap? Clubb used
m/n=0.3 for Feather; we default to 0.525. Sweep m/n on the USGS 3DEP bare-earth
Feather DEMs (clean pre-Feather method=divides) and compare density-matched recall.
NB tuned-parameter test -- if 0.3 helps, the non-preconditioned fix is to ESTIMATE
m/n per basin (chi-collapse), not assume it.
Run: PYTHONPATH=<repo>:<repo>/dev/divide_heads /usr/bin/python3 rerun_feather_mn.py
"""
from site_experiment import run_site

MN = [0.3, 0.4, 0.45, 0.525]
rows = []
for key in ['feather_s_3dep', 'feather_n_3dep']:
    for mn in MN:
        print('\n' + '=' * 70 + '\n%s  m/n=%.3f' % (key, mn))
        r = run_site(key, det_kwargs={'m_over_n': mn})
        rows.append((key, mn, r['field_dens'], r['matched']))

print('\n\n### Feather 3DEP -- concavity (m/n) sweep, density-matched ###')
print('%-16s m/n   dens | recall@30 recall@50 prec@50 median_m' % 'site')
for key, mn, dens, (r30, r50, prc, med) in rows:
    print('%-16s %.3f %5.1f | %.2f      %.2f      %.2f    %.1f'
          % (key.replace('_3dep', ''), mn, dens, r30, r50, prc, med))
print('\n(Ohio anchor recall@50 ~0.85; our earlier Feather @0.525: S 0.20, N 0.33)')
