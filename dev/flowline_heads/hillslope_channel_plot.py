"""eta-z and chi-z for the six paths of chi_single_profiles.py, with the split
of hillslope_channel_split.py (a from traced lines; path cut at A_STOP).
Definitions and inputs are that script's. Also drawn in eta-z: the line
through the crest with the slope the crest's own Laplacian predicts
(-E/D = Laplacian of the DEM smoothed over SIGMA), which nothing was fitted to.

    python3 dev/flowline_heads/hillslope_channel_plot.py RASTERS DEM HEADS OUT.png
"""
import os
import sys

import numpy as np
from osgeo import gdal
from scipy.ndimage import gaussian_filter
from scipy.spatial import cKDTree

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
import chi_single_profiles as cs  # noqa: E402
import head_profiles as hp  # noqa: E402
import hillslope_channel_split as hs  # noqa: E402
from rivernetworkx import dreich  # noqa: E402

gdal.UseExceptions()


def main(rasters, dem_path, heads_path, out):
    gt = gdal.Open(dem_path).GetGeoTransform()
    dx = gt[1]
    r = np.load(os.path.join(rasters, 'rasters.npz'))
    filled = r['filled']
    fi = dreich.build_flowinfo(filled, cellsize=dx)
    dreich.contributing_area(fi)
    dreich.distance_from_outlet(fi)
    row_of, col_of, fd = fi['row_of'], fi['col_of'], fi['fd']
    area = fi['ncontrib'] * dx * dx
    z_n = filled[row_of, col_of].astype(float)
    a = np.maximum(r['a_line'][row_of, col_of].astype(float), dx * dx) / dx
    zs = gaussian_filter(filled.astype(float), hs.SIGMA / dx)
    g0, g1 = np.gradient(zs, dx)
    lap = (np.gradient(g0, dx, axis=0) + np.gradient(g1, dx, axis=1))[row_of, col_of]
    x = gt[0] + (col_of + 0.5) * dx
    y = gt[3] - (row_of + 0.5) * dx
    step = np.where(fi['flc'] == 2, np.sqrt(2.0) * dx, dx)
    field = np.loadtxt(heads_path, delimiter=',', skiprows=1)
    tree = cKDTree(np.column_stack((x, y)))
    a_stop = int(hp.A_STOP / dx**2)
    heads = []
    for fx, fy in field:
        near = np.array(tree.query_ball_point((fx, fy), hp.SNAP_DISTS[0]))
        path, _ = hp.main_stem(fi, near[np.argmax(area[near])], a_stop)
        heads.append(path[np.argmin(np.hypot(x[path] - fx, y[path] - fy))])
    heads = np.array(heads)
    order = np.argsort(area[heads])
    pick = heads[order[np.round(np.linspace(0, len(heads) - 1, cs.N_PROFILES)).astype(int)]]
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    fig, axes = plt.subplots(cs.N_PROFILES, 2, figsize=(15, 4.2 * cs.N_PROFILES))
    for n, h in enumerate(pick.tolist()):
        path, k0 = hp.main_stem(fi, h, a_stop)
        d = step[path]
        z = z_n[path]
        eta = np.r_[0.0, np.cumsum(0.5 * (a[path][:-1] + a[path][1:]) * d[:-1])]
        w = (hs.A_0 / area[path]) ** hs.M_OVER_N * d
        chi = np.r_[np.cumsum(w[:-1][::-1])[::-1], 0.0]
        k, rh, rc, b1, c1 = hs.split(eta, chi, z)
        print('profile %d: field head at %.0f m^2; split %.0f m from it along the path; '
              'RMS misfit hillslope %.2f m, channel %.2f m; E/D fitted %.4f per m, from '
              'the crest Laplacian %.4f per m'
              % (n + 1, area[path[k0]], fd[path[k0]] - fd[path[k]], rh, rc, -b1,
                 -lap[path[0]]))
        for ax, u, lab, sl in ((axes[n, 0], eta, '$\\eta = \\int a\\,dx$ from the crest [m$^2$]', slice(0, k)),
                               (axes[n, 1], chi, '$\\chi$ from the lower end [m]', slice(k, None))):
            ax.plot(u, z, color='0.15', lw=1.6)
            f = np.polyfit(u[sl], z[sl], 1)
            ax.plot(u[sl], np.polyval(f, u[sl]), color='#eb6834', lw=2.2, alpha=0.9,
                    label='fitted line (%s part)' % ('hillslope' if sl.start == 0 else 'channel'))
            ax.plot(u[k0], z[k0], 'o', color='#2a78d6', ms=9, mec='white', label='field head')
            ax.plot(u[k], z[k], '^', color='#eb6834', ms=9, mec='white', label='split')
            ax.set_xlabel(lab)
            ax.set_ylabel('Elevation $z$ [m]')
        ax = axes[n, 0]
        ax.plot(eta, z[0] + lap[path[0]] * eta, color='#1baf7a', lw=1.3, ls='--',
                label='slope the crest curvature predicts')
        ax.set_xlim(-0.02 * eta[k] * 3, eta[min(len(eta) - 1, k + (len(eta) - k) // 4)])
        ax.set_ylim(z.min() - 1, z.max() + 1)
        ax.set_title('Profile %d: field head at %.0f m$^2$' % (n + 1, area[path[k0]]),
                     loc='left')
        if n == 0:
            axes[n, 0].legend(fontsize=8)
            axes[n, 1].legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(out, dpi=90)


if __name__ == '__main__':
    main(*sys.argv[1:5])
