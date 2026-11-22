"""One table from the outputs of zero_curvature_tips.py at several SIGMA:
every number is read from those files, none computed here.

    python3 dev/synthetic_landlab/zero_curvature_sweep_table.py DIR SIGMA [SIGMA ...]
(DIR holds zero_curvature_tips_s<SIGMA>.txt)

Columns: sigma [m]; pieces of the zero-curvature line and its length [m];
chord W [m]; turnarounds (turn >= TURN_MIN); local maxima of 60-90 degrees
(the gap, if the angles separate); share of turnarounds within 5 m of a model
top; share of model tops within 5 m of a turnaround.
"""
import os
import re
import sys

d = sys.argv[1]
print(__doc__)
print('sigma pieces length |    W  turnarounds  60-90  t->top<=5m  top->t<=5m')
for sg in sys.argv[2:]:
    t = open(os.path.join(d, 'zero_curvature_tips_s%s.txt' % sg)).read()
    pieces, length = re.search(r'line: (\d+) pieces \(\d+ closed\), (\d+) m', t).groups()
    ntop = re.search(r'model tops: (\d+)', t).group(1)
    for blk in t.split('\nW = ')[1:]:
        w = blk.split(' m:')[0]
        n = re.search(r'turnarounds \(turn >= [\d.]+\): (\d+)', blk).group(1)
        gap = sum(int(re.search(r'%d-%d: (\d+)' % (lo, lo + 15), blk).group(1)) for lo in (60, 75))
        a = re.search(r'turnaround to the nearest of the model tops.*within 3, 5, 10 m: \S+ (\S+)', blk)
        b = re.search(r'model top to the nearest turnaround.*within 3, 5, 10 m: \S+ (\S+)', blk)
        print('%5s %6s %6s | %4s %12s %6d %11s %11s'
              % (sg, pieces, length, w, n, gap, a.group(1) if a else '-', b.group(1) if b else '-'))
    print('   (model tops: %s)' % ntop)
