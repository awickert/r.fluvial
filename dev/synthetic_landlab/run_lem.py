"""A steady-state landscape under uplift, stream-power incision, and linear diffusion (Landlab).

    dz/dt = U - K A^m S^n + D del^2 z            (--deposit 1, the equation as written)
    dz/dt = U - K A^m S^n + min(D del^2 z, 0)    (--deposit 0, lemdemo's default)
    dz/dt = U - max(K A^m S^n, -D del^2 z)       (--erosion max; see below)

Follows ~/models/landscape-evolution-demo/src/lemdemo/model.py (class Landscape), the code behind
the GeomorphOnline lem_panel app:
  components  FlowAccumulator(flow_director="D8", depression_finder="DepressionFinderAndRouter"),
              FastscapeEroder(K_sp, m_sp, n_sp)   implicit in z, no threshold (threshold_sp = 0),
              LinearDiffuser(linear_diffusivity, deposit)   explicit, sub-stepped inside
                  run_one_step at 0.15 dx^2 / D (its _ALPHA), five-point del^2 z
  loop        z[core] += U dt;  diffuse(dt);  route;  erode(dt)        (first-order splitting)
  routing     the flow director runs every step. Depression finder, per stretch of the schedule:
                "lemdemo"  the finder runs on a step that has pits and on the one after
                           (lemdemo's rule; identical to running it every step, and to having
                           none at all whenever the surface has no pits)
                "none"     no finder: a pit is a sink that takes no flow onward and is not
                           incised; it rises with the uplift until it spills. For the growth of
                           the network into the flat, rough plateau, where
                           DepressionFinderAndRouter costs about 10 s per step on 250000 nodes
                           (REPORT.md). The number of pits is logged every step either way.
  start       --init flat (default): z = RandomState(seed).rand(n_nodes) / 1000, lemdemo's start
              (up to a millimeter of roughness on a flat surface). --init tilt: z = 0.01 * y +
              0.1 * default_rng(seed).random(n_nodes), sg_grid's start in sgm_lecture.py; KEPT ONLY
              AS THE RECORD OF A DEAD END: it gives a sheet of parallel flow down the grid columns
              and no valleys (REPORT.md).
  edges       south row open at z = 0, the other three closed (no flux)
Nothing else acts: no incision threshold, no nonlinear diffusion, no sediment deposition by the
streams. U, K, and D are uniform. The only choice between the two equations above is --deposit.

--erosion max (Andy, 22 November 2026: "either stream power or hillslope processes cause erosion,
depending on which is greater in any given cell. Compute both each time, take the greater one."):
  each step routes the flow on the surface as it stands, computes on that one surface the
  stream-power rate K A^m S^n (S the drop to the D8 receiver over the step, Landlab's
  topographic__steepest_slope, never below 0) and the hillslope rate -D del^2 z (five-point, no
  flux across the closed edges, as in LinearDiffuser), and then, over core nodes,
      z += (U - max(K A^m S^n, -D del^2 z)) dt          (forward Euler; no splitting)
  Where D del^2 z > 0 the max() is the stream-power rate (>= 0): nothing is deposited, as with
  --deposit 0, which this option requires. FastscapeEroder and LinearDiffuser are not used.
  Forward Euler needs dt < dx^2 / (4 D) for the diffusion and dt < dx / (K A^m) for the stream
  power (n = 1); the script stops if the dt of a stretch does not meet the first, and logs the
  largest K A^m S^(n-1) dt / dx. loop = "route; z[core] += (U - max(...)) dt". Also written:
  process.csv (per step: the number of core nodes where stream power is the greater, and the
  number whose greater process differs from the step before) and, for the final surface,
  esp_over_U.npy and ehill_over_U.npy (K A^m S^n / U and -D del^2 z / U, all nodes, 0 off the core).
  The default, --erosion sum, is the model described above, unchanged.

Every step appends one row to history.csv:
  step, t [yr], dt [yr], mean z [m] and max z [m] over core nodes, the max, the 99th
  percentile, and the median over core nodes of |z(t) - z(t - dt)| / (U dt)   (|dz/dt| over U),
  and the number of pits the flow director found on the surface it routed.
The elevation array and the clock are checkpointed (checkpoint.npy, checkpoint.json; written to a
temporary name and renamed) every --checkpoint-every steps; --resume 1 starts from them.
--schedule "T1:dt1:finder1,T2:dt2:finder2,..." runs to time T1 [yr] with step dt1 and finder1
("none" or "lemdemo"; "lemdemo" if left out), then to T2 with dt2, and so on.

When the last stretch of the schedule begins, the surface is saved as z_last_stretch_start.npy
(with its time in z_last_stretch_start.json); at the end dzdt_over_U.npy = (z - that surface) /
(U * the time between them): the mean rate of change of every node over the last stretch.

At the end: z.npy (rows south to north, float64, the closed edges and the open row included),
area.npy and receiver.npy as Landlab's FlowAccumulator holds them after one more routing of the
final surface, and params.json.

    python run_lem.py --name NAME --nrows 500 --ncols 500 --dx 2 --U 1e-4 --K 1e-5 --D 0.02 \
        --m 0.525 --n 1 --seed 0 --deposit 1 --schedule 3e6:500:none,3.05e6:50:lemdemo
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


def parse():
    p = argparse.ArgumentParser()
    p.add_argument("--name", required=True)
    p.add_argument("--outdir", default=os.path.join(HERE, "runs"))
    p.add_argument("--nrows", type=int, required=True)
    p.add_argument("--ncols", type=int, required=True)
    p.add_argument("--dx", type=float, required=True)
    p.add_argument("--U", type=float, required=True)
    p.add_argument("--K", type=float, required=True)
    p.add_argument("--D", type=float, required=True)
    p.add_argument("--m", type=float, required=True)
    p.add_argument("--n", type=float, required=True)
    p.add_argument("--seed", type=int, required=True)
    p.add_argument("--deposit", type=int, required=True, choices=(0, 1))
    p.add_argument("--schedule", required=True)
    p.add_argument("--init", default="flat", choices=("tilt", "flat"))
    p.add_argument("--checkpoint-every", type=int, default=200)
    p.add_argument("--resume", type=int, default=0, choices=(0, 1))
    p.add_argument("--erosion", default="sum", choices=("sum", "max"),
                   help="sum: the two equations above; max: U - max(K A^m S^n, -D del^2 z)")
    p.add_argument("--start-from", default=None,
                   help="a z.npy of the same shape to start from instead of the roughness")
    return p.parse_args()


def main():
    a = parse()
    out = os.path.join(a.outdir, a.name)
    os.makedirs(out, exist_ok=True)
    schedule = [(float(s.split(":")[0]), float(s.split(":")[1]),
                 (s.split(":") + ["lemdemo"])[2]) for s in a.schedule.split(",")]
    assert all(f in ("none", "lemdemo") for _, _, f in schedule)

    g = RasterModelGrid((a.nrows, a.ncols), xy_spacing=a.dx)
    g.set_closed_boundaries_at_grid_edges(True, True, True, False)   # right, top, left, bottom
    if a.init == "flat":
        start = np.random.RandomState(a.seed).rand(g.number_of_nodes) / 1000.
    else:
        start = 0.01 * g.y_of_node + 0.1 * np.random.default_rng(a.seed).random(g.number_of_nodes)
        start[g.y_of_node == 0] = 0.
    z = g.add_field("topographic__elevation", start, at="node")
    t, step, wall0 = 0., 0, 0.
    ck_z, ck_j = os.path.join(out, "checkpoint.npy"), os.path.join(out, "checkpoint.json")
    hist_path = os.path.join(out, "history.csv")
    if a.resume and os.path.exists(ck_j):
        state = json.load(open(ck_j))
        z[:] = np.load(ck_z).ravel()
        t, step, wall0 = state["t"], state["step"], state["wall_s"]
        # drop history rows written after the checkpoint
        rows = open(hist_path).read().splitlines()
        keep = [rows[0]] + [r for r in rows[1:] if int(r.split(",")[0]) <= step]
        open(hist_path, "w").write("\n".join(keep) + "\n")
        print("resumed at step %d, t = %.0f yr" % (step, t), flush=True)
    else:
        if a.start_from:
            z[:] = np.load(a.start_from).ravel()
        open(hist_path, "w").write(
            "step,t_yr,dt_yr,mean_z_m,max_z_m,max_absdzdt_over_U,p99_absdzdt_over_U,"
            "median_absdzdt_over_U,pits\n")

    fa = FlowAccumulator(g, flow_director="D8", depression_finder="DepressionFinderAndRouter")
    sp = FastscapeEroder(g, K_sp=a.K, m_sp=a.m, n_sp=a.n)
    df = LinearDiffuser(g, linear_diffusivity=a.D, deposit=bool(a.deposit))
    core = g.core_nodes
    emax = a.erosion == "max"
    if emax:
        assert not a.deposit, "--erosion max deposits nothing: use --deposit 0"
        for _, dt, _ in schedule:
            assert dt < a.dx ** 2 / (4 * a.D), "forward Euler diffusion needs dt < dx^2 / (4 D)"
        z2 = z.reshape(g.shape)
        proc_path = os.path.join(out, "process.csv")
        if a.resume and os.path.exists(proc_path) and step > 0:
            rows = open(proc_path).read().splitlines()
            open(proc_path, "w").write("\n".join(
                [rows[0]] + [r for r in rows[1:] if int(r.split(",")[0]) <= step]) + "\n")
        else:
            open(proc_path, "w").write("step,t_yr,n_stream_power_greater,n_changed_process,"
                                       "max_courant_stream_power\n")
        proc = open(proc_path, "a")
        was_sp = None

        def rates():
            """K A^m S^n and -D del^2 z [m/yr] at every node, from z and the routing as they are."""
            zz = z2.copy()
            zz[-1, :], zz[:, 0], zz[:, -1] = zz[-2, :], zz[:, 1], zz[:, -2]   # closed: no flux
            lap = np.zeros(g.shape)
            lap[1:-1, 1:-1] = (zz[2:, 1:-1] + zz[:-2, 1:-1] + zz[1:-1, 2:] + zz[1:-1, :-2]
                               - 4 * zz[1:-1, 1:-1]) / a.dx ** 2
            ka = a.K * g.at_node["drainage_area"] ** a.m
            s = np.maximum(g.at_node["topographic__steepest_slope"], 0.)
            return ka * s ** a.n, -a.D * lap.ravel(), ka * s ** (a.n - 1)
    last_pits, n_pit_steps = True, 0
    hist = open(hist_path, "a")
    wall = time.time()

    def checkpoint():
        np.save(ck_z + ".tmp.npy", z.reshape(g.shape))
        os.replace(ck_z + ".tmp.npy", ck_z)
        json.dump(dict(t=t, step=step, wall_s=wall0 + time.time() - wall), open(ck_j + ".tmp", "w"))
        os.replace(ck_j + ".tmp", ck_j)
        hist.flush()
        if emax:
            proc.flush()

    ls_z, ls_j = (os.path.join(out, "z_last_stretch_start." + e) for e in ("npy", "json"))
    for k, (t_end, dt, finder) in enumerate(schedule):
        if k == len(schedule) - 1 and t < t_end - 1e-6 * dt and not (
                os.path.exists(ls_j) and json.load(open(ls_j))["schedule_last"] == [t_end, dt]):
            np.save(ls_z, z.reshape(g.shape))
            json.dump(dict(t=t, schedule_last=[t_end, dt]), open(ls_j, "w"))
        while t < t_end - 1e-6 * dt:
            z_old = z[core].copy()
            if not emax:
                z[core] += a.U * dt
                df.run_one_step(dt)
            fa.flow_director.run_one_step()
            npits = int((g.at_node["flow__sink_flag"][core]).sum())
            pits = npits > 0
            fa.accumulate_flow(update_flow_director=False,
                               update_depression_finder=(finder == "lemdemo")
                               and (pits or last_pits))
            last_pits = pits
            n_pit_steps += pits
            if emax:
                e_sp, e_h, cel = rates()
                is_sp = e_sp[core] >= e_h[core]
                z[core] += (a.U - np.where(is_sp, e_sp[core], e_h[core])) * dt
                proc.write("%d,%.1f,%d,%d,%.4f\n" % (
                    step + 1, t + dt, is_sp.sum(), -1 if was_sp is None else (is_sp != was_sp).sum(),
                    (cel[core].max() if a.n == 1 else np.nan) * dt / a.dx))
                was_sp = is_sp
            else:
                sp.run_one_step(dt)
            t += dt
            step += 1
            r = np.abs(z[core] - z_old) / (a.U * dt)
            hist.write("%d,%.1f,%.1f,%.6f,%.6f,%.6e,%.6e,%.6e,%d\n" % (
                step, t, dt, z[core].mean(), z[core].max(), r.max(), np.percentile(r, 99),
                np.median(r), npits))
            if step % a.checkpoint_every == 0:
                checkpoint()
                print("step %d  t %.0f yr  dt %.0f  mean z %.3f  max z %.3f  max|dz/dt|/U %.3e  "
                      "median %.3e  pits %d  wall %.0f s" % (
                          step, t, dt, z[core].mean(), z[core].max(), r.max(), np.median(r),
                          npits, wall0 + time.time() - wall), flush=True)
    checkpoint()
    hist.close()
    fa.run_one_step()                          # A and receivers of the final surface (finder on)
    np.save(os.path.join(out, "z.npy"), z.reshape(g.shape))
    t_ls = json.load(open(ls_j))["t"]
    np.save(os.path.join(out, "dzdt_over_U.npy"),
            (z.reshape(g.shape) - np.load(ls_z)) / (a.U * (t - t_ls)))
    np.save(os.path.join(out, "area.npy"), g.at_node["drainage_area"].reshape(g.shape))
    np.save(os.path.join(out, "receiver.npy"), g.at_node["flow__receiver_node"].reshape(g.shape))
    if emax:
        proc.close()
        e_sp, e_h, _ = rates()
        for nm, e in (("esp_over_U", e_sp), ("ehill_over_U", e_h)):
            e = np.where(g.status_at_node == g.BC_NODE_IS_CORE, e / a.U, 0.)
            np.save(os.path.join(out, nm + ".npy"), e.reshape(g.shape))
    params = dict(
        name=a.name, equation=("dz/dt = U - max(K A^m S^n, -D del^2 z)" if emax else
                               "dz/dt = U - K A^m S^n + D del^2 z" if a.deposit else
                               "dz/dt = U - K A^m S^n + min(D del^2 z, 0)"),
        U_m_per_yr=a.U, K=a.K, K_units="m^(1-2m)/yr", D_m2_per_yr=a.D, m=a.m, n=a.n,
        dx_m=a.dx, nrows=a.nrows, ncols=a.ncols, seed=a.seed, deposit=bool(a.deposit),
        schedule_tend_yr_dt_yr_finder=schedule, t_end_yr=t, steps=step,
        diffuser_substep_yr=None if emax else float(df._dt), init=a.init, erosion=a.erosion,
        steps_with_pits_this_process=int(n_pit_steps), start_from=a.start_from,
        boundaries="south row open at z = 0; east, north, west closed",
        initial_surface=("numpy RandomState(seed).rand(n_nodes) / 1000 [m]" if a.init == "flat" else
                         "0.01 * y + 0.1 * numpy default_rng(seed).random(n_nodes) [m], open row 0"),
        components=("FlowAccumulator(D8, DepressionFinderAndRouter); the two rates and the forward "
                    "Euler step are run_lem.py's own" if emax else
                    "FlowAccumulator(D8, DepressionFinderAndRouter); FastscapeEroder; LinearDiffuser"),
        loop=("route; z[core] += (U - max(K A^m S^n, -D del^2 z)) dt, both rates from the routed "
              "surface" if emax else "z[core] += U dt; diffuse(dt); route; erode(dt)"),
        array_orientation="z.npy row 0 is the south (open) row; node spacing dx",
        landlab=landlab.__version__, numpy=np.__version__, python=sys.version.split()[0],
        dzdt_over_U_window_yr=[t_ls, t],
        wall_s=wall0 + time.time() - wall, command=" ".join(sys.argv))
    json.dump(params, open(os.path.join(out, "params.json"), "w"), indent=1)
    print("done: %s  t = %.0f yr  %d steps  wall %.0f s" % (out, t, step, params["wall_s"]))


if __name__ == "__main__":
    main()
