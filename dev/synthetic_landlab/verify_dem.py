"""Checks of a finished synthetic DEM against the equation and parameters that made it.

    python3 verify_dem.py runs/NAME          (system python3: numpy, GDAL, matplotlib; no landlab)

Reads ONLY runs/NAME/dem_<dx>m.tif (the elevation) and params.json (U, K, D, m, n, dx, and which
of the two equations: deposit true or false). Nothing from the model run is read: the flow
routing here is this script's own D8, and the Landlab drainage area (area.npy) is opened once, at
the end, only to count the cells on which the two disagree.

DEFINITIONS (all on the model's nodes; "core" = every cell but the south, open row)
  receiver  of a core cell: of its eight neighbors, the one to which (z - z_nbr) / distance is
            greatest (distance dx or dx sqrt 2); none if that is <= 0 (a pit). South-row cells
            are outlets. Nothing lies beyond the west, east, and north edges (closed).
  S         that greatest (z - z_nbr) / distance [-].
  A         dx^2 times the number of core cells that drain through the cell, itself included
            [m^2]: Landlab's drainage_area.
  lap       five-point del^2 z = (sum of the four edge neighbors - 4 z) / dx^2 [1/m]; across a
            closed edge the missing neighbor is the cell itself (no flux), as in LinearDiffuser.
  diffusion term  D lap  (deposit true)  or  min(D lap, 0)  (deposit false)       [m/yr]
  incision term   K A^m S^n                                                         [m/yr]
  residual  R = U - K A^m S^n + diffusion term [m/yr]: dz/dt as the equation gives it on this
            surface. 0 everywhere at an exact steady state.
  crest cell   a core cell that no cell drains to (A = dx^2).
  summit cell  a core cell higher than all of its neighbors.
  chi       sum, from the outlet up the D8 path, of (A_0 / A)^(m/n) * step length [m];
            A_0 = 1000 m^2 (dreich's default, as in dev/flowline_heads).
  l_c       D / (K A_0^m) [m], the length in chi_diffusion.py.
  blend slope  S_b = U / (K A^m + D / a) with a = A / dx: chi_diffusion.py's local blend, D8 form.

CHECKS
  0  the residual R / U over all core cells.
  1  -D lap / U on crest cells and on summit cells. The equation gives 1 - K A^m S^n / U there
     (the incision term acts on every cell, crests included), so that is printed beside it.
  2  channels: the least-squares slope of z on chi over the cells with A >= A_min, against
     (U / (K A_0^m))^(1/n); and the median of K A^m S^n / U over the same cells.
  3  the cross-over. Predicted: a (A / A_0)^m = l_c with a = A / dx, which is the drainage area
     A_x = (D dx / K)^(1/(1+m)); also L_c = (D / K)^(1/(2m+1)). Measured: down the D8 path from
     every crest cell, the first cell at which the incision term is at least U / 2 (it equals
     the diffusion term there if R = 0) and the first at which it is at least U (lap = 0 if
     R = 0): that cell's A, its a (A / A_0)^m / l_c, and the path length to it from the crest.
     And, by drainage-area bin (four per decade), the medians of S, of the incision term over U,
     of -D lap / U, and of S / S_b.
  4  grid lock. Over channel cells (A >= A_min): the share whose D8 receiver lies along a row or
     column against a diagonal, each of the eight directions, and the lengths [cells] of the
     straight runs (consecutive channel cells down a path with one and the same direction).
     There is no exact expectation for these on a grid; the numbers are for comparison between
     DEMs, a real one included (gridlock_real.py).
  5  hillslope length: the D8 path length, in cells (steps) and in meters, from every crest cell
     down to the first cell with K A^m >= D / a, a = A / dx (the cell where the two terms of
     chi_D cross; with uniform K and D that is the first cell with A >= A_x).
A_MINS and the bins are this script's choices; they select what is summarized, nothing is fitted
with them. Output: the printed text (kept as verify.txt by the caller), verify.png, hillshade.png,
and two rasters on the DEM's grid:
  balance_ratio.tif    K A^m a / D with a = A / dx  [-]: > 1 where the stream-power term of
                       chi_D is the larger, < 1 where the diffusion term is; NaN on the open row
  crossover_cells.tif  1 on the cells where that ratio is >= 1 and the ratio of every cell
                       draining into them is < 1 (the first such cell down each path), else 0
"""
import glob
import json
import os
import sys

import numpy as np
from osgeo import gdal

gdal.UseExceptions()
A_0 = 1000.0
A_MINS = (1e3, 1e4, 1e5)
SQ2 = np.sqrt(2.0)
# (drow, dcol, distance in cells)
NBRS = ((1, 0, 1.), (-1, 0, 1.), (0, 1, 1.), (0, -1, 1.), (1, 1, SQ2), (1, -1, SQ2), (-1, 1, SQ2),
        (-1, -1, SQ2))


def route(z, dx):
    """receiver (flat index, -1 for none), S, A, order (flat indices, high to low), donors count.
    z has row 0 = the south, open row."""
    ny, nx = z.shape
    best = np.full(z.shape, -np.inf)
    rcv = np.full(z.shape, -1, dtype=np.int64)
    idx = np.arange(z.size).reshape(z.shape)
    zp = np.pad(z, 1, constant_values=np.inf)          # nothing drains off a closed edge
    ip = np.pad(idx, 1, constant_values=-1)
    for dr, dc, d in NBRS:
        zn = zp[1 + dr:1 + dr + ny, 1 + dc:1 + dc + nx]
        s = (z - zn) / (d * dx)
        take = s > best
        best[take] = s[take]
        rcv[take] = ip[1 + dr:1 + dr + ny, 1 + dc:1 + dc + nx][take]
    rcv[best <= 0] = -1
    rcv[0, :] = -1                                      # outlets
    S = np.where(best > 0, best, 0.0)
    S[0, :] = 0.0
    order = np.argsort(-z, axis=None, kind="stable")
    A = np.full(z.size, dx * dx)
    A[:nx] = 0.0                                        # the open row has no cells of its own
    r = rcv.ravel()
    Al, rl = A.tolist(), r.tolist()
    for i in order.tolist():
        j = rl[i]
        if j >= 0:
            Al[j] += Al[i]
    A = np.array(Al).reshape(z.shape)
    ndon = np.bincount(r[r >= 0], minlength=z.size).reshape(z.shape)
    return rcv, S, A, order, ndon


def laplacian(z, dx):
    zp = np.pad(z, 1, mode="edge")                      # closed edges: no flux
    return (zp[:-2, 1:-1] + zp[2:, 1:-1] + zp[1:-1, :-2] + zp[1:-1, 2:] - 4 * z) / dx**2


def write_like(src_tif, path, arr_south_up, gdt):
    src = gdal.Open(src_tif)
    ds = gdal.GetDriverByName("GTiff").Create(path, src.RasterXSize, src.RasterYSize, 1, gdt,
                                              ["COMPRESS=DEFLATE", "TILED=YES"])
    ds.SetGeoTransform(src.GetGeoTransform())
    ds.SetProjection(src.GetProjection())
    ds.GetRasterBand(1).WriteArray(arr_south_up[::-1])
    ds = None
    print("wrote %s" % path)


def crossover(A, rcv, Kc, Dc, m, dx, core):
    """K A^m a / D with a = A / dx, and the first cell down each path at which it is >= 1.
    Kc and Dc are numbers or per-cell arrays."""
    with np.errstate(divide="ignore", invalid="ignore"):
        ratio = np.where(core, Kc * A**m * (A / dx) / Dc, np.nan)
    over = core & (ratio >= 1)
    r = rcv.ravel()
    ok = (r >= 0) & over.ravel()                       # donors that are themselves over
    has_over_donor = np.bincount(r[ok], minlength=A.size).reshape(A.shape) > 0
    return ratio, over & ~has_over_donor, over


def grid_lock(rcv, A, order, core, nx, a_mins):
    r = rcv.ravel()
    rows, cols = np.divmod(np.arange(r.size), nx)
    ok = r >= 0
    dr, dc = np.zeros(r.size, int), np.zeros(r.size, int)
    dr[ok], dc[ok] = rows[r[ok]] - rows[ok], cols[r[ok]] - cols[ok]
    code = (dr + 1) * 3 + (dc + 1)                     # 4 = no receiver
    names = {7: "N", 1: "S", 5: "E", 3: "W", 8: "NE", 6: "NW", 2: "SE", 0: "SW"}
    for amin in a_mins:
        ch = (core & (A >= amin)).ravel() & ok
        if ch.sum() < 10:
            print("  A >= %g: %d channel cells, skipped" % (amin, ch.sum()))
            continue
        card = np.isin(code[ch], (7, 1, 5, 3)).mean()
        print("  A >= %-8g n %7d  along rows or columns %.3f, diagonal %.3f;  by direction: %s" % (
            amin, ch.sum(), card, 1 - card,
            "  ".join("%s %.3f" % (names[k], (code[ch] == k).mean()) for k in (7, 1, 5, 3, 8, 6, 2, 0))))
        run = np.zeros(r.size, int)
        cont = np.zeros(r.size, bool)                  # a channel donor continues the run upstream
        runl, codel, chl, rl = run.tolist(), code.tolist(), ch.tolist(), r.tolist()
        contl = cont.tolist()
        for i in order[::-1].tolist():                 # low to high: receivers first
            if not chl[i]:
                continue
            j = rl[i]
            if chl[j] and codel[j] == codel[i]:
                runl[i] = runl[j] + 1
                contl[j] = True
            else:
                runl[i] = 1
        run, cont = np.array(runl), np.array(contl)
        tops = run[ch & ~cont]                         # one value per run: its full length
        print("       straight runs: n %d; length [cells] median %g, 90th percentile %g, 99th %g, "
              "longest %d; share of channel cells in runs of 10 or more cells %.3f" % (
                  tops.size, *np.percentile(tops, (50, 90, 99)), tops.max(),
                  tops[tops >= 10].sum() / tops.sum()))


def q(x, ps=(25, 50, 75)):
    return tuple(np.percentile(x, ps))


def main(run):
    p = json.load(open(os.path.join(run, "params.json")))
    U, K, D, m, n, dx, dep = (p["U_m_per_yr"], p["K"], p["D_m2_per_yr"], p["m"], p["n"],
                              p["dx_m"], p["deposit"])
    tif = os.path.join(run, "dem_%gm.tif" % dx)
    z = gdal.Open(tif).ReadAsArray().astype(float)[::-1]       # row 0 = south
    ny, nx = z.shape
    lc = D / (K * A_0**m)
    print("INPUT  elevation: %s (%d x %d cells of %g m; south row is the open edge)" % (
        tif, ny, nx, dx))
    print("INPUT  parameters: %s" % os.path.join(run, "params.json"))
    print("  equation %s" % p["equation"])
    print("  U = %g m/yr, K = %g m^(1-2m)/yr, D = %g m^2/yr, m = %g, n = %g, dx = %g m" % (
        U, K, D, m, n, dx))
    print("  derived: U/D = %.6g 1/m; U/K = %.6g; l_c = D/(K A_0^m) = %.4f m with A_0 = %g m^2;"
          % (U / D, U / K, lc, A_0))
    print("           (U/(K A_0^m))^(1/n) = %.6f; L_c = (D/K)^(1/(2m+1)) = %.3f m;" % (
        (U / (K * A_0**m))**(1 / n), (D / K)**(1 / (2 * m + 1))))
    Ax = (D * dx / K)**(1 / (1 + m))
    print("           A_x = (D dx/K)^(1/(1+m)) = %.2f m^2, i.e. a = A_x/dx = %.2f m" % (Ax, Ax / dx))
    print("  relief %.3f m; mean elevation of core cells %.3f m" % (z.max() - z.min(), z[1:].mean()))

    rcv, S, A, order, ndon = route(z, dx)
    lap = laplacian(z, dx)
    core = np.zeros(z.shape, bool)
    core[1:] = True
    pits = core & (rcv < 0)
    print("  core cells %d; pits (core cells with no lower neighbor) %d" % (core.sum(), pits.sum()))
    print("  S over core cells: median %.4f, 90th percentile %.4f, 99th %.4f, max %.4f" % (
        np.median(S[core]), *np.percentile(S[core], (90, 99)), S[core].max()))
    inc = K * A**m * S**n
    dif = D * lap if dep else np.minimum(D * lap, 0.0)
    R = (U - inc + dif) / U

    print("\nCHECK 0  residual R/U = (U - K A^m S^n + diffusion term) / U over the %d core cells"
          % core.sum())
    r = R[core]
    print("  mean %.3e; median %.3e; |R/U|: median %.3e, 90th percentile %.3e, 99th %.3e, max %.3e"
          % (r.mean(), np.median(r), np.median(np.abs(r)), *np.percentile(np.abs(r), (90, 99)),
             np.abs(r).max()))
    for lo, hi, lab in ((0, 2 * dx * dx, "A = one cell"), (2 * dx * dx, 1e3, "A to 1e3 m^2"),
                        (1e3, 1e4, "1e3 <= A < 1e4"), (1e4, np.inf, "A >= 1e4")):
        s = core & (A >= lo) & (A < hi) if lo else core & (A < hi)
        if s.sum():
            print("  %-16s n %7d  median R/U %+.3e  median |R/U| %.3e  99th |R/U| %.3e" % (
                lab, s.sum(), np.median(R[s]), np.median(np.abs(R[s])),
                np.percentile(np.abs(R[s]), 99)))

    print("\nCHECK 1  -D lap / U at crests (predicted by the equation: 1 - K A^m S^n / U; "
          "by diffusion alone: 1)")
    zp = np.pad(z, 1, constant_values=-np.inf)
    summit = core.copy()
    for dr, dc, d in NBRS:
        summit &= z > zp[1 + dr:1 + dr + ny, 1 + dc:1 + dc + nx]
    crest = core & (ndon == 0)
    for lab, s in (("crest cells (no donors)", crest), ("summit cells (local maxima)", summit)):
        v, pr = -D * lap[s] / U, 1 - inc[s] / U
        print("  %-28s n %6d" % (lab, s.sum()))
        print("    -D lap/U        : quartiles %.4f %.4f %.4f; mean %.4f" % (*q(v), v.mean()))
        print("    1 - K A^m S^n/U : quartiles %.4f %.4f %.4f; mean %.4f" % (*q(pr), pr.mean()))
        print("    their ratio     : quartiles %.4f %.4f %.4f" % q(v / pr))
        print("    lap [1/m]: median %.6e against -U/D = %.6e" % (np.median(lap[s]), -U / D))

    print("\nCHECK 2  channels in chi-z (chi with A_0 = %g m^2, m/n = %g); predicted slope "
          "(U/(K A_0^m))^(1/n) = %.6f" % (A_0, m / n, (U / (K * A_0**m))**(1 / n)))
    chi = np.zeros(z.size)
    rl = rcv.ravel()
    zf, Af = z.ravel(), A.ravel()
    rows, cols = np.divmod(np.arange(z.size), nx)
    step = np.zeros(z.size)
    ok = rl >= 0
    step[ok] = dx * np.hypot(rows[ok] - rows[rl[ok]], cols[ok] - cols[rl[ok]])
    w = np.zeros(z.size)
    w[ok] = (A_0 / Af[ok])**(m / n) * step[ok]
    chil, wl, rll = chi.tolist(), w.tolist(), rl.tolist()
    for i in order[::-1].tolist():
        j = rll[i]
        if j >= 0:
            chil[i] = chil[j] + wl[i]
    chi = np.array(chil)
    fits = {}
    for amin in A_MINS:
        s = (core & (A >= amin)).ravel()
        if s.sum() < 10:
            print("  A >= %g: %d cells, skipped" % (amin, s.sum()))
            continue
        b1, b0 = np.polyfit(chi[s], zf[s], 1)
        rms = np.sqrt(np.mean((zf[s] - b0 - b1 * chi[s])**2))
        ksn = (inc.ravel()[s] / U)
        fits[amin] = (b1, b0)
        print("  A >= %-8g n %6d  slope of z on chi %.6f (ratio to predicted %.4f), intercept "
              "%.3f m, RMS %.3f m;" % (amin, s.sum(), b1, b1 / (U / (K * A_0**m))**(1 / n), b0, rms))
        print("       K A^m S^n / U over the same cells: quartiles %.4f %.4f %.4f; "
              "1 + diffusion term/U: quartiles %.4f %.4f %.4f" % (
                  *q(ksn), *q(1 + dif.ravel()[s] / U)))

    print("\nCHECK 3  the cross-over")
    print("  predicted: l_c = %.4f m; a (A/A_0)^m = l_c with a = A/dx at A_x = %.2f m^2 "
          "(a = %.2f m); L_c = %.3f m" % (lc, Ax, Ax / dx, (D / K)**(1 / (2 * m + 1))))
    incf = inc.ravel()
    start = np.flatnonzero(crest.ravel())
    for frac, lab in ((0.5, "incision term >= U/2"), (1.0, "incision term >= U")):
        cur, dist = start.copy(), np.zeros(start.size)
        prevA = Af[cur].copy()
        resA, resD, resP = (np.full(start.size, np.nan) for _ in range(3))
        live = np.ones(start.size, bool)
        while live.any():
            hit = live & (incf[cur] >= frac * U)
            resA[hit], resD[hit], resP[hit] = Af[cur[hit]], dist[hit], prevA[hit]
            live &= ~hit
            nxt = rl[cur]
            live &= nxt >= 0
            live &= Af[np.where(nxt >= 0, nxt, 0)] > 0        # stop at the open row
            prevA[live] = Af[cur[live]]
            dist[live] += step[cur[live]]
            cur[live] = nxt[live]
        f = np.isfinite(resA)
        ratio = (resA[f] / dx) * (resA[f] / A_0)**m / lc
        print("  first cell down each crest path with %s: found on %d of %d paths" % (
            lab, f.sum(), start.size))
        print("    its A [m^2]                  : quartiles %.1f %.1f %.1f" % q(resA[f]))
        print("    A of the cell above it [m^2] : quartiles %.1f %.1f %.1f" % q(resP[f]))
        print("    its a (A/A_0)^m / l_c, a=A/dx: quartiles %.3f %.3f %.3f" % q(ratio))
        print("    path length from the crest [m]: quartiles %.1f %.1f %.1f" % q(resD[f]))
    print("  by drainage area (core cells; medians)")
    print("    %-22s %8s %8s %12s %10s %8s" % ("A bin [m^2]", "n", "S", "K A^m S^n/U",
                                               "-D lap/U", "S/S_b"))
    lo = np.log10(dx * dx) - 0.125
    edges = 10**np.arange(lo, np.log10(A.max()) + 0.25, 0.25)
    Sb = U / (K * A**m + D * dx / np.where(A > 0, A, 1.0))
    binrows = []
    for a0, a1 in zip(edges[:-1], edges[1:]):
        s = core & (A >= a0) & (A < a1)
        if s.sum() < 5:
            continue
        row = (np.sqrt(a0 * a1), s.sum(), np.median(S[s]), np.median(inc[s] / U),
               np.median(-D * lap[s] / U), np.median(S[s] / Sb[s]))
        binrows.append(row)
        print("    %9.1f - %-10.1f %8d %8.4f %12.4f %10.4f %8.4f" % (a0, a1, *row[1:]))
    binrows = np.array(binrows)
    k = int(np.argmax(binrows[:, 2]))
    print("  the bin with the greatest median S is centered on A = %.1f m^2 (S = %.4f)" % (
        binrows[k, 0], binrows[k, 2]))

    print("\nCHECK 4  grid lock: D8 directions of channel cells and their straight runs")
    grid_lock(rcv, A, order, core, nx, A_MINS)

    print("\nCHECK 5  hillslope length: crest cell down to the first cell with K A^m >= D/a, "
          "a = A/dx")
    ratio, first, over = crossover(A, rcv, K, D, m, dx, core)
    overf = over.ravel()
    cur, dist = start.copy(), np.zeros(start.size)
    nstep = np.zeros(start.size, int)
    resD, resN = np.full(start.size, np.nan), np.full(start.size, np.nan)
    live = np.ones(start.size, bool)
    while live.any():
        hit = live & overf[cur]
        resD[hit], resN[hit] = dist[hit], nstep[hit]
        live &= ~hit
        nxt = rl[cur]
        live &= nxt >= 0
        live &= Af[np.where(nxt >= 0, nxt, 0)] > 0
        dist[live] += step[cur[live]]
        nstep[live] += 1
        cur[live] = nxt[live]
    f = np.isfinite(resD)
    pc = (5, 25, 50, 75, 95)
    print("  crest cells %d; reached such a cell on %d (the rest drain to the open row first)" % (
        start.size, f.sum()))
    print("  length [cells, D8 steps]: 5th %g, quartiles %g %g %g, 95th %g; share of paths of 5 or "
          "fewer steps %.3f" % (*np.percentile(resN[f], pc), (resN[f] <= 5).mean()))
    print("  length [m]              : 5th %.1f, quartiles %.1f %.1f %.1f, 95th %.1f" % tuple(
        np.percentile(resD[f], pc)))
    print("  cells with ratio >= 1: %d of %d core cells; first-crossing cells %d" % (
        over.sum(), core.sum(), first.sum()))
    write_like(tif, os.path.join(run, "balance_ratio.tif"), ratio, gdal.GDT_Float64)
    write_like(tif, os.path.join(run, "crossover_cells.tif"), first.astype(np.uint8), gdal.GDT_Byte)

    ll = os.path.join(run, "area.npy")
    if os.path.exists(ll):
        Al = np.load(ll)[:-1, 1:-1]
        d = np.abs(Al - A)[core]
        print("\nCROSS-CHECK of the routing only: Landlab's drainage_area (area.npy) differs from "
              "this script's A on %d of %d core cells (max difference %.1f m^2)" % (
                  (d > 1e-6).sum(), core.sum(), d.max()))

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.colors import LightSource
    fig, ax = plt.subplots(2, 3, figsize=(17, 10.5))
    ext = (0, nx * dx, 0, ny * dx)
    hs = LightSource(315, 35).hillshade(z, vert_exag=2, dx=dx, dy=dx)
    ax[0, 0].imshow(hs, cmap="gray", origin="lower", extent=ext)
    im = ax[0, 0].imshow(z, cmap="terrain", origin="lower", extent=ext, alpha=0.45)
    plt.colorbar(im, ax=ax[0, 0], label="z [m]", shrink=0.8)
    ax[0, 0].set(title="%s: elevation" % p["name"], xlabel="x [m]", ylabel="y [m]")
    v = np.clip(-D * lap / U, -3, 3)
    im = ax[0, 1].imshow(v, cmap="RdBu", origin="lower", extent=ext, vmin=-3, vmax=3)
    plt.colorbar(im, ax=ax[0, 1], label="-D lap / U (clipped at 3)", shrink=0.8)
    ax[0, 1].set(title="-D del$^2$z / U (1 where diffusion alone balances uplift)", xlabel="x [m]")
    im = ax[0, 2].imshow(np.clip(R, -0.2, 0.2), cmap="PuOr", origin="lower", extent=ext,
                         vmin=-0.2, vmax=0.2)
    plt.colorbar(im, ax=ax[0, 2], label="R / U (clipped at 0.2)", shrink=0.8)
    ax[0, 2].set(title="residual of the equation, R / U", xlabel="x [m]")
    c = core & (S > 0)
    sub = np.flatnonzero(c.ravel())[::max(1, c.sum() // 40000)]
    ax[1, 0].loglog(Af[sub], S.ravel()[sub], ".", ms=1, color="0.6", label="cells (a subsample)")
    ax[1, 0].loglog(binrows[:, 0], binrows[:, 2], "ko-", ms=4, label="median S by bin")
    aa = np.logspace(np.log10(dx * dx), np.log10(A.max()), 200)
    ax[1, 0].loglog(aa, (U / (K * aa**m))**(1 / n), "b-", label="(U / K A$^m$)$^{1/n}$")
    ax[1, 0].loglog(aa, U / (K * aa**m + D * dx / aa), "r--", label="blend S$_b$, a = A/dx")
    ax[1, 0].axvline(Ax, color="r", lw=0.8, ls=":", label="A$_x$")
    ax[1, 0].set(xlabel="A [m$^2$]", ylabel="S", title="slope-area", ylim=(1e-3, 3))
    ax[1, 0].legend(fontsize=8)
    s = (core & (A >= A_MINS[0])).ravel()
    sc = ax[1, 1].scatter(chi[s], zf[s], c=np.log10(Af[s]), s=1, cmap="viridis")
    plt.colorbar(sc, ax=ax[1, 1], label="log10 A [m$^2$]", shrink=0.8)
    cc = np.array([0, chi[s].max()])
    ax[1, 1].plot(cc, (U / (K * A_0**m))**(1 / n) * cc, "r-", lw=1, label="predicted slope")
    ax[1, 1].set(xlabel="chi [m]", ylabel="z [m]", title="chi-z, cells with A >= %g m$^2$" % A_MINS[0])
    ax[1, 1].legend(fontsize=8)
    ax[1, 2].semilogx(binrows[:, 0], binrows[:, 3], "bo-", ms=4, label="K A$^m$ S$^n$ / U")
    ax[1, 2].semilogx(binrows[:, 0], binrows[:, 4], "rs-", ms=4, label="-D lap / U")
    ax[1, 2].semilogx(binrows[:, 0], binrows[:, 5], "k^-", ms=4, label="S / S$_b$")
    ax[1, 2].axvline(Ax, color="r", lw=0.8, ls=":", label="A$_x$")
    ax[1, 2].axhline(1, color="0.5", lw=0.6)
    ax[1, 2].axhline(0, color="0.5", lw=0.6)
    lim = max(2.0, min(60.0, 1.1 * np.nanmax(binrows[:, 3])))
    ax[1, 2].set(xlabel="A [m$^2$]", title="medians by drainage-area bin", ylim=(-lim, lim))
    ax[1, 2].legend(fontsize=8)
    fig.tight_layout()
    out = os.path.join(run, "verify.png")
    fig.savefig(out, dpi=110)
    print("\nfigure: %s" % out)
    plt.close(fig)
    fig, a1 = plt.subplots(figsize=(10, 10 * ny / nx))
    a1.imshow(LightSource(315, 35).hillshade(z, vert_exag=2, dx=dx, dy=dx), cmap="gray",
              origin="lower", extent=ext)
    a1.set(xlabel="x [m]", ylabel="y [m]", title="%s: hillshade (light from the NW at 35 degrees, "
           "2x vertical)" % p["name"])
    fig.tight_layout()
    out = os.path.join(run, "hillshade.png")
    fig.savefig(out, dpi=150)
    print("figure: %s" % out)


if __name__ == "__main__":
    main(sys.argv[1].rstrip("/"))
