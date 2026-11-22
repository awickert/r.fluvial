"""Horizontal strata of alternating K and/or D rising through a landscape (Landlab).

    dz/dt = U - K(layer) A^m S^n + D(layer) del^2 z        (or min(D del^2 z, 0): the base run's)

Starts from a finished uniform run (--base runs/NAME: its z.npy and params.json) and keeps its
grid, U, m, n, boundaries, components, and loop (run_lem.py). The only change: K and D at a node
are those of the layer exposed at its surface.

LAYERS. Flat, of thickness H [m], fixed in the rock. The rock rises at U, so the rock now at
elevation z was, at the start of this run (t = 0), at z - U t:
    layer index  L = floor((z - U t) / H)         (an integer; negative for rock from below z = 0)
    even L: the base layer.   odd L: the contrast layer.
  case a  K = K_base (even), K_base / kfac (odd, resistant);  D = D_base everywhere
  case b  D = D_base (even), dfac * D_base (odd);             K = K_base everywhere
  case c  odd (resistant): K_base / kfac and D_base;  even: K_base and dfac * D_base
          (the resistant-K layers are the low-D layers)
The exposed layer is computed from this formula at the top of every step, from the surface as it
stands, and written into the node fields that FastscapeEroder (K_sp, a node array) and
LinearDiffuser (linear_diffusivity, a node array) read. Landlab's LithoLayers is not used: for
flat layers under uniform uplift the exposed layer is this closed form, with no state to carry or
checkpoint. LinearDiffuser puts a node array on links as the LARGER of the link's two nodes
(map_max_of_link_nodes_to_link), so across a contact the flux uses the larger D; and it sub-steps
at 0.15 dx^2 / max(D). The open row (z = 0) gets the formula's value like any node.

There is no steady state. Each step appends to history.csv: step, t, dt, mean and max z over core
nodes, and the max, 99th percentile, and median of |dz/dt| / U over core nodes.

SNAPSHOTS at --snap-times (years since the start of this run), each in snap_<t>yr/ :
  z.npy, area.npy, receiver.npy   as run_lem.py writes them (area and receivers from one routing
                                  of the snapshot surface)
  K.npy, D.npy, layer.npy         per node, from the formula on the snapshot surface
  E.npy                           erosion rate [m/yr] = U - (z(t) - z(t - E_WINDOW)) / E_WINDOW,
                                  E_WINDOW = --e-window years (the surface at t - E_WINDOW is held
                                  in memory for this)
  params.json                     the base run's parameters and this run's
All arrays: rows south to north, every node (closed edges included, as in the base run).

    python run_layered.py --name NAME --base runs/BASE --case a --H 15 --schedule 6e5:25 \
        --snap-times 375000,450000,525000,600000
"""
import argparse
import json
import os
import sys
import time

import numpy as np
import landlab
from landlab import RasterModelGrid
from landlab.components import FlowAccumulator, FastscapeEroder, LinearDiffuser

HERE = os.path.dirname(os.path.abspath(__file__))


def layer_fields(z, t, U, H, case, Kb, Db, kfac, dfac):
    L = np.floor((z - U * t) / H).astype(np.int64)
    odd = (L % 2) == 1
    K = np.full(z.shape, Kb)
    D = np.full(z.shape, Db)
    if case in ("a", "c"):
        K[odd] = Kb / kfac
    if case == "b":
        D[odd] = dfac * Db
    if case == "c":
        D[~odd] = dfac * Db
    return L, K, D


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--name", required=True)
    p.add_argument("--outdir", default=os.path.join(HERE, "runs"))
    p.add_argument("--base", required=True)
    p.add_argument("--case", required=True, choices=("a", "b", "c"))
    p.add_argument("--H", type=float, required=True)
    p.add_argument("--kfac", type=float, default=3.0)
    p.add_argument("--dfac", type=float, default=3.0)
    p.add_argument("--schedule", required=True)
    p.add_argument("--snap-times", required=True)
    p.add_argument("--e-window", type=float, default=500.0)
    p.add_argument("--checkpoint-every", type=int, default=200)
    p.add_argument("--resume", type=int, default=0, choices=(0, 1))
    a = p.parse_args()
    out = os.path.join(a.outdir, a.name)
    os.makedirs(out, exist_ok=True)
    b = json.load(open(os.path.join(a.base, "params.json")))
    U, Kb, Db, m, n, dx = b["U_m_per_yr"], b["K"], b["D_m2_per_yr"], b["m"], b["n"], b["dx_m"]
    schedule = [(float(s.split(":")[0]), float(s.split(":")[1])) for s in a.schedule.split(",")]
    snaps = sorted(float(s) for s in a.snap_times.split(","))

    g = RasterModelGrid((b["nrows"], b["ncols"]), xy_spacing=dx)
    g.set_closed_boundaries_at_grid_edges(True, True, True, False)
    z = g.add_field("topographic__elevation", np.load(os.path.join(a.base, "z.npy")).ravel().copy(),
                    at="node")
    t, step, wall0 = 0., 0, 0.
    ck_z, ck_j = os.path.join(out, "checkpoint.npy"), os.path.join(out, "checkpoint.json")
    hist_path = os.path.join(out, "history.csv")
    if a.resume and os.path.exists(ck_j):
        state = json.load(open(ck_j))
        z[:] = np.load(ck_z).ravel()
        t, step, wall0 = state["t"], state["step"], state["wall_s"]
        rows = open(hist_path).read().splitlines()
        keep = [rows[0]] + [r for r in rows[1:] if int(r.split(",")[0]) <= step]
        open(hist_path, "w").write("\n".join(keep) + "\n")
        print("resumed at step %d, t = %.0f yr" % (step, t), flush=True)
    else:
        open(hist_path, "w").write(
            "step,t_yr,dt_yr,mean_z_m,max_z_m,max_absdzdt_over_U,p99_absdzdt_over_U,"
            "median_absdzdt_over_U\n")

    L, Kn, Dn = layer_fields(z, t, U, a.H, a.case, Kb, Db, a.kfac, a.dfac)
    Kf = g.add_field("K_sp", Kn, at="node")
    Df = g.add_field("linear_diffusivity", Dn, at="node")
    fa = FlowAccumulator(g, flow_director="D8", depression_finder="DepressionFinderAndRouter")
    sp = FastscapeEroder(g, K_sp="K_sp", m_sp=m, n_sp=n)
    df = LinearDiffuser(g, linear_diffusivity="linear_diffusivity", deposit=bool(b["deposit"]))
    assert sp.K is Kf or np.shares_memory(sp.K, Kf), "the eroder does not read the K field"
    assert np.shares_memory(df._kd, Df), "the diffuser does not read the D field"
    core = g.core_nodes
    last_pits = True
    hist = open(hist_path, "a")
    wall = time.time()
    held = {}                                # snapshot time -> z at (time - e_window)

    def checkpoint():
        np.save(ck_z + ".tmp.npy", z.reshape(g.shape))
        os.replace(ck_z + ".tmp.npy", ck_z)
        json.dump(dict(t=t, step=step, wall_s=wall0 + time.time() - wall), open(ck_j + ".tmp", "w"))
        os.replace(ck_j + ".tmp", ck_j)
        hist.flush()

    def snapshot(ts):
        d = os.path.join(out, "snap_%dyr" % round(ts))
        os.makedirs(d, exist_ok=True)
        fa.run_one_step()
        Ls, Ks, Ds = layer_fields(z, t, U, a.H, a.case, Kb, Db, a.kfac, a.dfac)
        E = U - (z - held.pop(ts)) / a.e_window
        for nm, arr in (("z", z), ("area", g.at_node["drainage_area"]),
                        ("receiver", g.at_node["flow__receiver_node"]), ("K", Ks), ("D", Ds),
                        ("layer", Ls), ("E", E)):
            np.save(os.path.join(d, nm + ".npy"), np.asarray(arr).reshape(g.shape))
        par = dict(b)
        par.update(name="%s/snap_%dyr" % (a.name, round(ts)), base_run=a.base, case=a.case,
                   layer_thickness_m=a.H, K_factor=a.kfac, D_factor=a.dfac,
                   t_since_layers_yr=t, e_window_yr=a.e_window,
                   layer_rule="L = floor((z - U t) / H); odd L is the contrast layer",
                   schedule_tend_yr_dt_yr=schedule, landlab=landlab.__version__,
                   command=" ".join(sys.argv), wall_s=wall0 + time.time() - wall)
        json.dump(par, open(os.path.join(d, "params.json"), "w"), indent=1)
        e = E[core] / U
        print("SNAPSHOT t %.0f yr: mean z %.3f m, max z %.3f m; E/U over core nodes: median %.4f, "
              "5th-95th percentile %.4f to %.4f" % (t, z[core].mean(), z[core].max(), np.median(e),
                                                    *np.percentile(e, (5, 95))), flush=True)

    for t_end, dt in schedule:
        while t < t_end - 1e-6 * dt:
            for ts in snaps:                 # hold the surface e_window before each snapshot
                if ts not in held and t <= ts - a.e_window + 1e-6 * dt < t + dt:
                    held[ts] = z.copy()
            z_old = z[core].copy()
            L, Kn, Dn = layer_fields(z, t, U, a.H, a.case, Kb, Db, a.kfac, a.dfac)
            Kf[:] = Kn
            Df[:] = Dn
            z[core] += U * dt
            df.run_one_step(dt)
            fa.flow_director.run_one_step()
            pits = bool(fa.pits_present())
            fa.accumulate_flow(update_flow_director=False,
                               update_depression_finder=pits or last_pits)
            last_pits = pits
            sp.run_one_step(dt)
            t += dt
            step += 1
            r = np.abs(z[core] - z_old) / (U * dt)
            hist.write("%d,%.1f,%.1f,%.6f,%.6f,%.6e,%.6e,%.6e\n" % (
                step, t, dt, z[core].mean(), z[core].max(), r.max(), np.percentile(r, 99),
                np.median(r)))
            for ts in snaps:
                if abs(t - ts) < 1e-6 * dt and ts in held:
                    snapshot(ts)
            if step % a.checkpoint_every == 0:
                checkpoint()
                print("step %d  t %.0f yr  dt %.0f  mean z %.3f  max z %.3f  median|dz/dt|/U %.3e  "
                      "wall %.0f s" % (step, t, dt, z[core].mean(), z[core].max(), np.median(r),
                                       wall0 + time.time() - wall), flush=True)
    checkpoint()
    hist.close()
    print("done: %s  t = %.0f yr  %d steps  wall %.0f s" % (out, t, step,
                                                            wall0 + time.time() - wall))


if __name__ == "__main__":
    main()
