"""The quantile-quantile curvature threshold (Lashermes et al., 2007, as GeoNet
uses it: Passalacqua et al., 2010) for the tangential curvature of Trout
Creek's 5 m DEM: is there a curvature threshold that the landscape gives?

Input: the Trout Creek DEM and basin, loaded as valleyheads_trout.py does. The
curvature is valleyheads.tangential_curvature of the unfilled DEM over the
basin's cells, at each smoothing length of that script.

Printed, per smoothing length: the curvature at standard normal variate z = 1
(the quantile at probability 0.8413), where Passalacqua and Foufoula-Georgiou
(2015) say the departure from Gaussian "usually" lies; the slope b of the
Gaussian line through the quartiles; and the z at which the empirical
quantile first exceeds that line by TOL * b, for each TOL (my construction, to
see whether z = 1 is a fair reading here).

    python3 dev/valleyheads_trout_qq.py
"""
import os
import sys

import numpy as np
from scipy.stats import norm

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import valleyheads_trout as vt  # noqa: E402
from rivernetworkx import valleyheads as vh  # noqa: E402

TOL = (0.05, 0.1, 0.2, 0.5)

if __name__ == '__main__':
    print(__doc__)
    L = vt.load()
    fi = L['fi']
    for sig in vt.SMOOTHING:
        t = vh.tangential_curvature(L['dem'], L['dx'], sig)[fi['row_of'], fi['col_of']]
        t = t[L['inside']]
        q25, q50, q75 = np.percentile(t, [25, 50, 75])
        b = (q75 - q25) / (norm.ppf(0.75) - norm.ppf(0.25))
        z = np.linspace(0, 3, 301)
        over = np.quantile(t, norm.cdf(z)) - (q50 + b * z)
        print('smoothing %.1f m: %d cells; curvature at z = 1: %.5f per m; b = %.5f per '
              'm; departure from the quartile line at tolerance %s b: z = %s'
              % (sig, t.size, np.quantile(t, norm.cdf(1.0)), b,
                 ', '.join('%g' % v for v in TOL),
                 ', '.join('%.2f' % z[np.argmax(over > v * b)] for v in TOL)))
