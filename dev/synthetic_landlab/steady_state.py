"""Steady state of a run, from its history.csv: the numbers and a figure.

    python3 steady_state.py runs/NAME [N_LAST]

history.csv has one row per step (run_lem.py): t, dt, the mean and max elevation over core nodes,
the max, 99th percentile, and median over core nodes of |z(t) - z(t - dt)| / (U dt), and the
number of pits on the surface that was routed. U is read from params.json.
Printed: those three, as their largest and their median over the last N_LAST steps (default 100),
the change of mean elevation over those steps (also as a rate over U), the last step that had a
pit, and the mean and max elevation at ten times through the run. Figure: steady_state.png (mean and max elevation against time; |dz/dt| / U against time).
"""
import json
import os
import sys

import numpy as np


def main(run, nlast=100):
    path = os.path.join(run, "history.csv")
    h = np.genfromtxt(path, delimiter=",", names=True)
    print("INPUT %s: %d steps, t = %.0f to %.0f yr; dt values used: %s" % (
        path, h.size, h["t_yr"][0], h["t_yr"][-1], sorted(set(h["dt_yr"].tolist()))))
    U = json.load(open(os.path.join(run, "params.json")))["U_m_per_yr"]
    wp = np.flatnonzero(h["pits"] > 0)
    print("steps with pits: %d; the last at t = %s yr" % (wp.size, "%.0f" % h["t_yr"][wp[-1]]
                                                         if wp.size else "none"))
    L = h[-nlast:]
    print("last %d steps (t %.0f to %.0f yr, dt %s yr):" % (nlast, L["t_yr"][0], L["t_yr"][-1],
                                                           sorted(set(L["dt_yr"].tolist()))))
    for col, lab in (("max_absdzdt_over_U", "max over core nodes of |dz/dt|/U"),
                     ("p99_absdzdt_over_U", "99th percentile over core nodes"),
                     ("median_absdzdt_over_U", "median over core nodes")):
        print("  %-34s largest of the steps %.3e, median of the steps %.3e" % (
            lab + ":", L[col].max(), np.median(L[col])))
    dz, dT = L["mean_z_m"][-1] - L["mean_z_m"][0], L["t_yr"][-1] - L["t_yr"][0]
    print("  mean elevation: %.6f m at the first of them, %.6f m at the last (change %.3e m in "
          "%.0f yr: d(mean z)/dt = %.3e U)" % (L["mean_z_m"][0], L["mean_z_m"][-1], dz, dT,
                                              dz / dT / U))
    print("mean and max elevation through the run:")
    for i in np.linspace(0, h.size - 1, 11).round().astype(int)[1:]:
        print("  t %10.0f yr  mean z %9.4f m  max z %9.4f m" % (h["t_yr"][i], h["mean_z_m"][i],
                                                              h["max_z_m"][i]))
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(1, 2, figsize=(13, 4.5))
    ax[0].plot(h["t_yr"] / 1e6, h["mean_z_m"], label="mean")
    ax[0].plot(h["t_yr"] / 1e6, h["max_z_m"], label="max")
    ax[0].set(xlabel="t [Myr]", ylabel="elevation over core nodes [m]", title=os.path.basename(run))
    ax[0].legend()
    k = max(1, h.size // 3000)
    for col, lab in (("max_absdzdt_over_U", "max"), ("p99_absdzdt_over_U", "99th percentile"),
                     ("median_absdzdt_over_U", "median")):
        ax[1].semilogy(h["t_yr"][::k] / 1e6, np.maximum(h[col][::k], 1e-16), label=lab)
    ax[1].set(xlabel="t [Myr]", ylabel="|dz/dt| / U over core nodes, per step")
    ax[1].legend()
    fig.tight_layout()
    out = os.path.join(run, "steady_state.png")
    fig.savefig(out, dpi=110)
    print("figure: %s" % out)


if __name__ == "__main__":
    main(sys.argv[1].rstrip("/"), int(sys.argv[2]) if len(sys.argv) > 2 else 100)
