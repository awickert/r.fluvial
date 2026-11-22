"""Checks of one snapshot of a layered run, from its saved rasters alone.

    python3 verify_layered.py runs/NAME/snap_<t>yr      (system python3; no landlab)

Reads the GeoTIFFs that export_dem.py wrote in that directory: dem_<dx>m.tif (elevation),
K_<dx>m.tif, D_<dx>m.tif, layer_<dx>m.tif, E_<dx>m.tif (erosion rate over the E window before the
snapshot, as run_layered.py defines it), and params.json for U, m, n, dx, the layer thickness, and
which diffusion term (deposit). Routing, S, A, lap, crest cells, chi: verify_dem.py's, unchanged.

DEFINITIONS added here
  away from contacts   a core cell whose distance to the nearest cell of a different layer is at
                       least CONTACT_M (10 m: this script's choice), by Euclidean distance
                       transform of the layer raster.
  local steepness      S (A / A_0)^(m/n), the slope of z on chi at a cell; predicted from the
                       local erosion rate: (E / (K A_0^m))^(1/n).
  balance ratio        K A^m a / D with a = A / dx and the cell's own K and D.
  E floor              ratios to E are taken only on cells with E >= E_MIN_OVER_U * U (0.01: this
                       script's choice). In a weak layer above a resistant one the channels cut
                       down to the contact and then lie flat on it, with S and E both at rounding
                       level (1e-13); a ratio of the two means nothing. The cells left out are
                       counted.
A layer here is an outcrop band: all the cells with one layer index.

PRINTED
  the snapshot's mean and max elevation; E / U over core cells and by layer (median, quartiles,
  5th to 95th percentile);
  channels (A >= A_MIN, away from contacts), by layer: quartiles of
      [S (A/A_0)^(m/n)] / [(E / (K A_0^m))^(1/n)]     (1 if the channel obeys E = K A^m S^n)
      and of K A^m S^n / E, and of 1 + diffusion term / E for comparison;
  crests (no-donor cells away from contacts), by layer: quartiles of -D lap / E, beside those of
      1 - K A^m S^n / E (what the equation gives there, the incision term acting on crests too);
  the cross-over: cells with balance ratio >= 1, and the first such cell down each path.
WRITTEN  balance_ratio.tif, crossover_cells.tif (as verify_dem.py), verify_layered.png, hillshade.png,
  and by_layer.csv: one row per layer with the medians printed (columns named in its header;
  "away" = away from contacts and above the E floor; channel columns are for A >= 1e4 m^2; empty
  where under 10 cells).
"""
import json
import os
import sys

import numpy as np
from osgeo import gdal
from scipy.ndimage import distance_transform_edt

import verify_dem as v

gdal.UseExceptions()
CONTACT_M = 10.0
E_MIN_OVER_U = 0.01
A_MINS = (1e3, 1e4)


def rd(path):
    return gdal.Open(path).ReadAsArray().astype(float)[::-1]


def main(run):
    p = json.load(open(os.path.join(run, "params.json")))
    U, m, n, dx, dep, H = (p["U_m_per_yr"], p["m"], p["n"], p["dx_m"], p["deposit"],
                           p["layer_thickness_m"])
    tif = os.path.join(run, "dem_%gm.tif" % dx)
    z = rd(tif)
    K, D, L, E = (rd(os.path.join(run, "%s_%gm.tif" % (nm, dx))) for nm in ("K", "D", "layer", "E"))
    L = np.rint(L).astype(int)
    ny, nx = z.shape
    print("INPUT  %s and K, D, layer, E beside it (%d x %d cells of %g m)" % (tif, ny, nx, dx))
    print("  case %s; equation %s with K and D of the exposed layer; layers %g m thick; "
          "t = %.0f yr since the layers were switched on; E window %g yr" % (
              p["case"], p["equation"], H, p["t_since_layers_yr"], p["e_window_yr"]))
    print("  U = %g m/yr, m = %g, n = %g; K values present %s; D values present %s" % (
        U, m, n, np.unique(K).tolist(), np.unique(D).tolist()))
    core = np.zeros(z.shape, bool)
    core[1:] = True
    print("  mean elevation of core cells %.3f m; max %.3f m" % (z[core].mean(), z.max()))
    rcv, S, A, order, ndon = v.route(z, dx)
    lap = v.laplacian(z, dx)
    print("  pits %d" % (core & (rcv < 0)).sum())
    inc = K * A**m * S**n
    dif = D * lap if dep else np.minimum(D * lap, 0.0)

    # distance to the nearest cell of another layer
    diff = np.zeros(z.shape, bool)
    diff[:-1] |= L[:-1] != L[1:]
    diff[1:] |= L[:-1] != L[1:]
    diff[:, :-1] |= L[:, :-1] != L[:, 1:]
    diff[:, 1:] |= L[:, :-1] != L[:, 1:]
    diff[0] = False                                     # the open row is not an outcrop
    dist = distance_transform_edt(~diff) * dx
    away = core & (dist >= CONTACT_M)
    layers = np.unique(L[core])

    def qq(x):
        return tuple(np.percentile(x, (25, 50, 75)))

    print("\nEROSION RATE  E / U (E = U - dz/dt over the E window)")
    e = E[core] / U
    print("  all core cells   n %7d  median %.4f  quartiles %.4f %.4f  5th-95th %.4f to %.4f" % (
        e.size, np.median(e), *np.percentile(e, (25, 75, 5, 95))))
    for l in layers:
        s = core & (L == l)
        e = E[s] / U
        print("  layer %3d (K %.3g, D %.3g; z %.1f to %.1f m)  n %7d  median %.4f  quartiles %.4f "
              "%.4f  5th-95th %.4f to %.4f;  away from contacts n %7d median %.4f" % (
                  l, np.median(K[s]), np.median(D[s]), z[s].min(), z[s].max(), s.sum(),
                  np.median(e), *np.percentile(e, (25, 75, 5, 95)), (s & away).sum(),
                  np.median(E[s & away] / U) if (s & away).any() else np.nan))

    print("\nCHANNELS away from contacts (>= %g m from another layer), by layer" % CONTACT_M)
    with np.errstate(divide="ignore", invalid="ignore"):
        ks_obs = S * (A / v.A_0)**(m / n)
        ks_pred = np.where(E > 0, (np.abs(E) / (K * v.A_0**m))**(1 / n), np.nan)
    for amin in A_MINS:
        for l in layers:
            s = away & (L == l) & (A >= amin)
            if s.sum() < 10:
                print("  A >= %-6g layer %3d: %d cells, skipped" % (amin, l, s.sum()))
                continue
            ok = s & (E >= E_MIN_OVER_U * U)
            if ok.sum() < 10:
                print("  A >= %-6g layer %3d: %d cells, %d above the E floor, skipped" % (
                    amin, l, s.sum(), ok.sum()))
                continue
            print("  A >= %-6g layer %3d  n %6d (above the E floor: %d)  steepness / predicted from local E: "
                  "quartiles %.4f %.4f %.4f;  K A^m S^n / E: %.4f %.4f %.4f;  1 + diffusion term/E: "
                  "%.4f %.4f %.4f" % (amin, l, s.sum(), ok.sum(), *qq(ks_obs[ok] / ks_pred[ok]),
                                      *qq(inc[ok] / E[ok]), *qq(1 + dif[ok] / E[ok])))

    print("\nCRESTS (no-donor cells) away from contacts, by layer")
    crest = core & (ndon == 0)
    for l in layers:
        s = away & crest & (L == l) & (E >= E_MIN_OVER_U * U)
        if s.sum() < 10:
            print("  layer %3d: %d cells, skipped" % (l, s.sum()))
            continue
        print("  layer %3d  n %6d  -D lap / E: quartiles %.4f %.4f %.4f;  1 - K A^m S^n / E: "
              "%.4f %.4f %.4f;  -D lap / U: %.4f %.4f %.4f" % (
                  l, s.sum(), *qq(-D[s] * lap[s] / E[s]), *qq(1 - inc[s] / E[s]),
                  *qq(-D[s] * lap[s] / U)))

    rows = ["t_yr,layer,K,D,z_min_m,z_max_m,n_cells,E_over_U_median,E_over_U_q25,E_over_U_q75,"
            "E_over_U_p05,E_over_U_p95,n_crest_away,crest_minusDlap_over_E_median,"
            "crest_1_minus_incision_over_E_median,n_channel_away_A1e4,"
            "channel_steepness_over_predicted_median,channel_1_plus_diffusion_over_E_median"]
    for l in layers:
        s = core & (L == l)
        e = E[s] / U
        c = away & crest & (L == l) & (E >= E_MIN_OVER_U * U)
        ch = away & (L == l) & (A >= 1e4) & (E >= E_MIN_OVER_U * U)
        f = lambda x, k: "%.6g" % np.median(x[k]) if k.sum() >= 10 else ""
        with np.errstate(divide="ignore", invalid="ignore"):
            rows.append(",".join([
                "%.0f" % p["t_since_layers_yr"], str(l), "%.6g" % np.median(K[s]),
                "%.6g" % np.median(D[s]), "%.3f" % z[s].min(), "%.3f" % z[s].max(), str(s.sum()),
                *("%.4f" % x for x in np.percentile(e, (50, 25, 75, 5, 95))), str(c.sum()),
                f(-D * lap / E, c), f(1 - inc / E, c), str(ch.sum()), f(ks_obs / ks_pred, ch),
                f(1 + dif / E, ch)]))
    open(os.path.join(run, "by_layer.csv"), "w").write("\n".join(rows) + "\n")

    print("\nRESIDUAL of the equation with the measured rate: (E - K A^m S^n + diffusion term) / U; "
          "0 if the surface was eroding at E by this equation")
    r = (E - inc + dif) / U
    for lab, s in (("all core cells", core), ("away from contacts", away)):
        print("  %-20s n %7d  median %+.3e  |.|: median %.3e, 90th %.3e, 99th %.3e" % (
            lab, s.sum(), np.median(r[s]), *np.percentile(np.abs(r[s]), (50, 90, 99))))

    print("\nCROSS-OVER  balance ratio K A^m a / D with each cell's own K and D")
    ratio, first, over = v.crossover(A, rcv, K, D, m, dx, core)
    print("  cells with ratio >= 1: %d of %d core cells; first-crossing cells %d" % (
        over.sum(), core.sum(), first.sum()))
    for l in layers:
        s = first & (L == l)
        if s.sum() >= 5:
            print("  layer %3d  first-crossing cells %6d; their A [m^2]: quartiles %.1f %.1f %.1f" % (
                l, s.sum(), *qq(A[s])))
    v.write_like(tif, os.path.join(run, "balance_ratio.tif"), ratio, gdal.GDT_Float64)
    v.write_like(tif, os.path.join(run, "crossover_cells.tif"), first.astype(np.uint8),
                 gdal.GDT_Byte)

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.colors import LightSource
    ext = (0, nx * dx, 0, ny * dx)
    hs = LightSource(315, 35).hillshade(z, vert_exag=2, dx=dx, dy=dx)
    fig, ax = plt.subplots(1, 3, figsize=(19, 6.3))
    ax[0].imshow(hs, cmap="gray", origin="lower", extent=ext)
    im = ax[0].imshow(np.where(core, L, np.nan), cmap="coolwarm", origin="lower", extent=ext,
                      alpha=0.45)
    plt.colorbar(im, ax=ax[0], label="layer index (odd = contrast layer)", shrink=0.8)
    ax[0].set(title="%s\nexposed layer" % p["name"], xlabel="x [m]", ylabel="y [m]")
    im = ax[1].imshow(np.clip(E / U, 0, 3), cmap="viridis", origin="lower", extent=ext)
    plt.colorbar(im, ax=ax[1], label="E / U (clipped to 0-3)", shrink=0.8)
    ax[1].set(title="erosion rate over uplift rate", xlabel="x [m]")
    with np.errstate(divide="ignore", invalid="ignore"):
        im = ax[2].imshow(np.clip(np.log10(ratio), -2, 2), cmap="RdBu_r", origin="lower",
                          extent=ext, vmin=-2, vmax=2)
    plt.colorbar(im, ax=ax[2], label="log10 (K A$^m$ a / D)", shrink=0.8)
    ax[2].set(title="balance ratio (white: the cross-over)", xlabel="x [m]")
    fig.tight_layout()
    fig.savefig(os.path.join(run, "verify_layered.png"), dpi=110)
    plt.close(fig)
    fig, a1 = plt.subplots(figsize=(10, 10 * ny / nx))
    a1.imshow(hs, cmap="gray", origin="lower", extent=ext)
    a1.set(xlabel="x [m]", ylabel="y [m]", title="%s: hillshade" % p["name"])
    fig.tight_layout()
    fig.savefig(os.path.join(run, "hillshade.png"), dpi=150)
    print("figures: verify_layered.png, hillshade.png in %s" % run)


if __name__ == "__main__":
    main(sys.argv[1].rstrip("/"))
