"""Re-run method=divides on the BARE-EARTH (Zmin, despiked) Feather South DEM --
the first honest test of the Ohio-validated detector on real Feather ground (the
prior Feather DEM was canopy). Compares detector versions to decide keep-current
vs revert-to-pre-Feather:
  - CLEAN (pre-Feather default): head_rule='global', extend_to_junction=False
  - Feather-era tweak A: head_rule='uppermost'
  - Feather-era tweak B: extend_to_junction=True
Prints the per-T sweep + density-matched recall@30/@50 for each.
Run: PYTHONPATH=<repo>:<repo>/dev/divide_heads /usr/bin/python3 rerun_feather_south_be.py
"""
from site_experiment import run_site

CONFIGS = [
    ('CLEAN default (pre-Feather)', {}),
    ('tweak: head_rule=uppermost', {'head_rule': 'uppermost'}),
    ('tweak: extend_to_junction', {'extend_to_junction': True}),
]
summary = []
for label, det in CONFIGS:
    print('\n' + '=' * 78 + '\n%s  det=%s\n' % (label, det) + '=' * 78)
    r = run_site('feather_s_be', det_kwargs=det)
    summary.append((label, r['matched']))

print('\n\n### BARE-EARTH Feather South -- density-matched summary ###')
print('%-32s recall@30  recall@50  prec@50  median_m' % 'detector version')
for label, (r30, r50, prc, med) in summary:
    print('%-32s  %.2f       %.2f      %.2f     %.1f' % (label, r30, r50, prc, med))
print('\n(Ohio bare-earth anchor: MBR/Indian density-matched recall@50 ~0.83-0.91)')
