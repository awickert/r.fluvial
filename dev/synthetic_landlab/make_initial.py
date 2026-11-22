"""A rough, fully drained starting surface, so that the valley network is not laid out by the grid.

    python3 make_initial.py NROWS NCOLS DX SEED OUT.npy [STD_M] [HURST] [TILT]

Why: from lemdemo's flat start with a millimeter of white noise, diffusion erases the noise in a
few steps and the network then grows headward along the grid's rows, columns, and diagonals
(REPORT.md, "grid lock"). Here the start carries relief at every wavelength, and the first
drainage follows that relief.

What it is (every number here is a choice of this script, and a proposal):
  1. a random field with power spectrum |k|^-(2 HURST + 2) (a self-affine surface; HURST = 0.5
     by default), made by FFT from numpy default_rng(SEED) white noise, mean removed, scaled to a
     standard deviation of STD_M (default 2 m) over the core nodes;
  2. plus TILT * y (default 0.01, sg_grid's tilt in sgm_lecture.py; y = distance from the open
     edge), so that the regional slope is towards the open edge and closed basins are small;
     shifted so that its lowest core node is at +0.01 m; the south (open) row set to 0;
  3. depressions filled by priority flood from the open row (eight neighbors), each filled node
     raised to at least its spill neighbor + EPS (1e-4 m), so that every core node has a way
     down to the open row and there are no pits or flats at the start.
The closed edges (west, east, north) are left at the field's values; the model never reads them.
Output: OUT.npy, (NROWS, NCOLS), row 0 = south. The steady state does not keep this surface (the
rock it is made of is eroded away); it keeps the planform of the network that grew on it.
"""
import heapq
import sys

import numpy as np

EPS = 1e-4


def main(nrows, ncols, dx, seed, out, std=2.0, hurst=0.5, tilt=0.01):
    rng = np.random.default_rng(seed)
    w = rng.standard_normal((nrows, ncols))
    ky = np.fft.fftfreq(nrows)[:, None]
    kx = np.fft.fftfreq(ncols)[None, :]
    k = np.hypot(kx, ky)
    k[0, 0] = np.inf
    f = np.fft.ifft2(np.fft.fft2(w) * k**(-(hurst + 1.0))).real
    core = np.zeros((nrows, ncols), bool)
    core[1:-1, 1:-1] = True
    f -= f[core].mean()
    f *= std / f[core].std()
    f += tilt * dx * np.arange(nrows)[:, None]
    f += 0.01 - f[core].min()
    f[0, :] = 0.0
    z = f.copy()
    done = ~core                                  # closed edges never enter
    heap = [(0.0, 0, c) for c in range(1, ncols - 1)]
    done[0, :] = True
    heapq.heapify(heap)
    nfilled = 0
    while heap:
        zc, r, c = heapq.heappop(heap)
        for dr in (-1, 0, 1):
            for dc in (-1, 0, 1):
                rr, cc = r + dr, c + dc
                if (dr or dc) and 0 <= rr < nrows and 0 <= cc < ncols and not done[rr, cc]:
                    done[rr, cc] = True
                    if z[rr, cc] < zc + EPS:
                        z[rr, cc] = zc + EPS
                        nfilled += 1
                    heapq.heappush(heap, (z[rr, cc], rr, cc))
    np.save(out, z)
    print("wrote %s: %d x %d nodes of %g m, seed %d, HURST %g, random field std %g m, TILT %g; "
          "before filling: range %.3f to %.3f m; filled (raised) nodes %d of %d core nodes, largest raise "
          "%.3f m; after: range %.3f to %.3f m" % (
              out, nrows, ncols, dx, seed, hurst, std, tilt, f[core].min(), f[core].max(),
              nfilled, core.sum(), (z - f)[core].max(), z[core].min(), z[core].max()))


if __name__ == "__main__":
    a = sys.argv
    main(int(a[1]), int(a[2]), float(a[3]), int(a[4]), a[5],
         *(float(x) for x in a[6:9]))
