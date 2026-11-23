"""Which process is the greater at each cell of a finished run of run_lem.py, and what follows
from it, for one run or for several side by side (the same definitions for every run).

    python3 process_shares.py OUT.png RUN [RUN ...]        (system python3; no landlab)

Written for runs/uniform_max (run_lem.py --erosion max: dz/dt = U - max(K A^m S^n, -D del^2 z))
beside runs/uniform_dep0 (dz/dt = U - K A^m S^n + min(D del^2 z, 0)). known_share.py is not
changed and not used: its I = K A^m S / E is, in a max() model, the ratio of stream power to the
total erosion, which is 1 on a stream-power cell and anything from 0 to 1 on a hillslope cell.

INPUTS, per RUN: params.json (U, K, D, m, n, dx, erosion), z.npy, area.npy, receiver.npy (the
model's own surface, Landlab drainage area, and Landlab D8 receiver; row 0 the south, open row).
Where RUN holds esp_over_U.npy and ehill_over_U.npy (--erosion max), the two rates as the model
itself computed them, they are compared with this script's and the largest difference is printed.

DEFINITIONS (core cells: all but the open south row and the three closed edges)
  S          (z - z of the D8 receiver) / distance to it (dx or dx sqrt 2), never below 0
  E_sp / U   K A^m S^n / U
  E_h / U    -D del^2 z / U = minus the Laplacian over U / D; five-point, across a closed edge
             the missing neighbor is the cell itself (no flux), as in verify_dem.py
  stream-power cell   E_sp >= E_h (stream power is the greater); every other core cell is a
             hillslope cell. In the sum model at steady state this is the same as I >= 1/2.
  E / U      the run's own erosion rate on this surface: max(E_sp, E_h) / U (--erosion max) or
             (E_sp + max(E_h, 0)) / U (--erosion sum, deposit 0); 1 everywhere at steady state
  top        a stream-power cell that no stream-power cell drains into
  drainage density   the summed D8 step lengths of the stream-power cells over the area of the
             core cells [1/m]
  dropped flux       the sum over core cells of max(D del^2 z, 0), over U times the number of
             core cells: the diffusive flux that converges on cells and is not laid down there
             (neither equation deposits), as a share of the rock uplifted
  slope across a top: S at the top's donor of largest drainage area (a hillslope cell), at the
             top, and at the top's receiver
No threshold, filter, or fit is used. Figure OUT.png: for each run, the hillshade (light from the
NW at 35 degrees, 2x vertical, as verify_dem.py) and the same with the stream-power cells marked.
"""
import json
import os
import sys

import numpy as np


def q(x, ps=(0, 25, 50, 75, 100)):
    return "  ".join("%.4f" % v for v in np.percentile(x, ps))


def analyze(run):
    p = json.load(open(os.path.join(run, "params.json")))
    U, K, D, m, n, dx = p["U_m_per_yr"], p["K"], p["D_m2_per_yr"], p["m"], p["n"], p["dx_m"]
    mode = p.get("erosion", "sum")
    z = np.load(os.path.join(run, "z.npy"))
    A = np.load(os.path.join(run, "area.npy"))
    rcv = np.load(os.path.join(run, "receiver.npy"))
    ny, nx = z.shape
    print("\nRUN %s: %s; erosion %s, deposit %s\n  inputs z.npy, area.npy, receiver.npy (%d x %d "
          "nodes of %g m); U %g m/yr, K %g, D %g m^2/yr, m %g, n %g; t_end %.0f yr" % (
              run, p["equation"], mode, p["deposit"], ny, nx, dx, U, K, D, m, n, p["t_end_yr"]))
    core = np.zeros(z.shape, bool)
    core[1:-1, 1:-1] = True
    idx = np.arange(z.size).reshape(z.shape)
    dist = np.where((rcv // nx != idx // nx) & (rcv % nx != idx % nx), np.sqrt(2.0), 1.0) * dx
    S = np.maximum((z - z.ravel()[rcv]) / dist, 0.0)
    zz = z.copy()
    zz[-1, :], zz[:, 0], zz[:, -1] = zz[-2, :], zz[:, 1], zz[:, -2]
    lap = np.zeros(z.shape)
    lap[1:-1, 1:-1] = (zz[2:, 1:-1] + zz[:-2, 1:-1] + zz[1:-1, 2:] + zz[1:-1, :-2]
                       - 4 * zz[1:-1, 1:-1]) / dx**2
    esp = K * A**m * S**n / U
    eh = -D * lap / U
    for nm, mine in (("esp_over_U", esp), ("ehill_over_U", eh)):
        f = os.path.join(run, nm + ".npy")
        if os.path.exists(f):
            print("  %s.npy (the model's own) against this script's, over core cells: largest "
                  "difference %.3e" % (nm, np.abs(np.load(f) - mine)[core].max()))
    nc = core.sum()
    sp = core & (esp >= eh)
    hl = core & ~sp
    E = np.maximum(esp, eh) if mode == "max" else esp + np.maximum(eh, 0)
    print("  core cells %d: mean z %.4f m, max z %.4f m" % (nc, z[core].mean(), z[core].max()))
    print("  E / U over core cells (min 25th median 75th max):  %s" % q(E[core]))
    print("  stream-power cells (E_sp >= E_h): %d (share %.5f); hillslope cells: %d (share %.5f)"
          % (sp.sum(), sp.sum() / nc, hl.sum(), hl.sum() / nc))
    print("  E_h / U = minus the Laplacian over U / D (min 25th median 75th max):\n"
          "    on hillslope cells     %s\n    on stream-power cells  %s" % (q(eh[hl]), q(eh[sp])))
    print("  E_sp / U (min 25th median 75th max):\n"
          "    on hillslope cells     %s\n    on stream-power cells  %s" % (q(esp[hl]), q(esp[sp])))
    for lo, hi in ((0.99, 1.01), (0.9, 1.1)):
        print("  hillslope cells with E_h / U within %g to %g: share %.4f; stream-power cells with "
              "E_sp / U within the same: share %.4f" % (
                  lo, hi, ((eh[hl] >= lo) & (eh[hl] <= hi)).mean(),
                  ((esp[sp] >= lo) & (esp[sp] <= hi)).mean()))
    print("  hillslope cells with del^2 z > 0 (concave): %d; stream-power cells with del^2 z > 0: "
          "%d of %d" % ((lap[hl] > 0).sum(), (lap[sp] > 0).sum(), sp.sum()))
    r = rcv.ravel()
    spf = sp.ravel()
    ndon_sp = np.bincount(r[spf], minlength=z.size)
    top = spf & (ndon_sp == 0)
    dd = dist[sp].sum() / (nc * dx * dx)
    print("  tops (stream-power cells that no stream-power cell drains into): %d; drainage area at "
          "them [m^2] (min 25th median 75th max): %s" % (top.sum(), q(A.ravel()[top])))
    print("  drainage density: %.1f m of stream-power cells over %.0f m^2 = %.6f 1/m (1 / that: "
          "%.1f m)" % (dist[sp].sum(), nc * dx * dx, dd, 1 / dd))
    print("  dropped flux: sum of max(D del^2 z, 0) over core cells / (U * core cells) = %.4f; "
          "the part of it on stream-power cells %.4f" % (
              D * np.maximum(lap[core], 0).sum() / (U * nc),
              D * np.maximum(lap[sp], 0).sum() / (U * nc)))
    # slope across the tops: the donor of largest area, the top, the receiver
    Af = A.ravel()
    o = np.argsort(Af, kind="stable")
    o = o[r[o] != o]
    big = np.full(z.size, -1)
    big[r[o]] = o
    t = np.flatnonzero(top & (big >= 0))
    Sf = S.ravel()
    print("  slope across the %d tops that have a donor (25th median 75th): donor of largest area "
          "%s; the top %s; its receiver %s; top over donor %s" % (
              t.size, q(Sf[big[t]], (25, 50, 75)), q(Sf[t], (25, 50, 75)),
              q(Sf[r[t]], (25, 50, 75)), q(Sf[t] / Sf[big[t]], (25, 50, 75))))
    return p["name"], z[:-1, 1:-1], sp[:-1, 1:-1], dx


def main(out, runs):
    res = [analyze(r.rstrip("/")) for r in runs]
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.colors import LightSource
    fig, ax = plt.subplots(2, len(res), figsize=(8.5 * len(res), 17), squeeze=False)
    for k, (name, z, sp, dx) in enumerate(res):
        ext = (0, z.shape[1] * dx, 0, z.shape[0] * dx)
        hs = LightSource(315, 35).hillshade(z, vert_exag=2, dx=dx, dy=dx)
        for row in (0, 1):
            ax[row, k].imshow(hs, cmap="gray", origin="lower", extent=ext, vmin=0, vmax=1)
            ax[row, k].set(xlabel="x [m]", ylabel="y [m]")
        ax[0, k].set_title("%s: hillshade (light from the NW at 35 degrees, 2x vertical)" % name)
        ax[1, k].imshow(np.ma.masked_where(~sp, sp.astype(float)), cmap="autumn", origin="lower",
                        extent=ext, interpolation="nearest", vmin=0, vmax=1)
        ax[1, k].set_title("%s: the %d cells where stream power is the greater" % (name, sp.sum()))
    fig.tight_layout()
    fig.savefig(out, dpi=110)
    print("\nfigure: %s" % out)


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2:])
