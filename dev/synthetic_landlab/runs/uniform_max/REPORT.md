STATUS: COMPLETE

# uniform_max: erosion by the greater of stream power and hillslope diffusion

Andy, 22 November 2026: "can you run a LEM in which either stream power or hillslope processes
cause erosion, depending on which is greater in any given cell? Compute both each time, take the
greater one. Perhaps this is better than the sum for real processes?"

    dz/dt = U - max(K A^m S^n, -D del^2 z)

against `runs/uniform_dep0`, which solves dz/dt = U - K A^m S^n + min(D del^2 z, 0). Same U, K, D,
m, n, grid, boundaries, and D8 routing. Where D del^2 z > 0 the hillslope term is negative and the
max() takes the stream-power term, which is never below 0: no deposition, as in uniform_dep0.

This file is appended to as results are confirmed (log below, oldest first).

## Log

### 1. The model option (run_lem.py --erosion max)

`run_lem.py` has a new option `--erosion {sum,max}` (default `sum`). With `max`, each step routes
the flow (the same FlowAccumulator, D8, the same finder rule), computes K A^m S^n and -D del^2 z on
that one surface, and takes one forward Euler step z += (U - max(...)) dt over core nodes. No
operator splitting, no FastscapeEroder, no LinearDiffuser. Extra outputs: `process.csv` (per step:
cells where stream power is the greater; cells whose greater process changed since the step before;
the largest K A^m dt / dx) and `esp_over_U.npy`, `ehill_over_U.npy` for the final surface.

Verified, default behavior unchanged: the script as it was before the edit and the edited one,
both run with `--deposit 0` on 151 x 152 nodes for 80 steps (three stretches, dt 500, 100, 25,
finders none and lemdemo), give byte-identical `z.npy`, `history.csv`, and `area.npy` (`cmp`).

### 2. Small-grid tests: time step and chatter (150 x 150 nodes, 2 m)

Both from `runs/test150_dep0/z.npy` (the sum model's surface at 4 Myr), `--erosion max`, 1 Myr,
dt = 25 yr and dt = 12.5 yr; outputs in the session scratchpad (`maxtest/`), not kept in the repo.
Pasted from the comparison:

    max_dt25 steps 40000 n_sp at 10 times [2331  282  280  287  287  291  289  293  291  291] 291.0
      changed-process cells per step, mean over each tenth: [0.5254, 0.0075, 0.0133, 0.023, 0.007, 0.004, 0.003, 0.0005, 0.0, 0.0]
      steps with any change in last tenth: 0 of 4000 ; max courant 0.0421
      mean z at tenths [18.2169 18.5347 18.6615 18.6839 18.5674 18.485  18.4301 18.4017 18.3865 18.3784] max|dzdt|/U last 0.003237824 median 0.0001727721
    max_dt12 steps 80000 n_sp at 10 times [2331  282  280  287  287  291  289  293  291  291] 291.0
      changed-process cells per step, mean over each tenth: [0.2627, 0.0035, 0.0066, 0.0115, 0.0035, 0.002, 0.0015, 0.0003, 0.0, 0.0]
      steps with any change in last tenth: 0 of 8000 ; max courant 0.0211
    z(dt25)-z(dt12.5) at 1 Myr over core: max abs 4.618e-06 m, RMS 1.555e-06 m, mean -9.717e-07 m; relief 36.56
    z(max, dt25) - z(dep0 start): max abs 6.268, RMS 1.922, mean 1.003
    max_dt25 max(E)/U: min 0.9989 median 1.0001 max 1.0032; fluvial 291 of 21904; ehill/U on hillslope cells quartiles [0.999 1. 1.0002 1.0009 1.0032] esp/U on fluvial [0.9989 1. 1.]
    fluvial masks differ on 0 cells

- Halving dt changes the surface at 1 Myr by at most 4.6e-6 m (relief 36.6 m), and the set of
  stream-power cells not at all. dt = 25 yr is used for the full run.
- No chatter: cells change process at well under one cell per step after the first 100 kyr, and
  none did in the last 100 kyr at either dt (the per-step count halves with dt, so the changes are
  events in time, not a per-step oscillation).
- Observation: the number of cells where stream power is the greater falls from 2331 on the sum
  model's surface (evaluated by the max rule at the first step) to 291 of 21904 at 1 Myr.

### 3. Full run launched

`launch_max.sh`: 601 x 602 nodes, from `runs/uniform_dep0/z.npy`, dt = 25 yr, schedule
`1.9e6:25:lemdemo,2e6:25:lemdemo` (t counts from uniform_dep0's final surface); checkpoint every
2000 steps; log `runs/uniform_max.log`. Resume: `./launch_max.sh --resume 1`.

### 4. process_shares.py (new, separate from known_share.py)

`python3 process_shares.py OUT.png RUN [RUN ...]` computes, the same way for any run, E_sp / U =
K A^m S^n / U and E_h / U = -D del^2 z / U from the run's z.npy, area.npy, and receiver.npy, calls a
cell a stream-power cell where E_sp >= E_h, and prints the shares, the Laplacian statistics, the
tops, the drainage density, the dropped diffusive flux, and the slope across the tops; the figure is
the hillshades side by side. `known_share.py` is untouched: in a max() model its I = K A^m S / E is
the ratio of stream power to total erosion (1 on a stream-power cell, 0 to 1 on a hillslope cell).

Check on the 150 x 150 test (pasted): the model's own rates against the script's,
`esp_over_U.npy ... largest difference 4.441e-16`, `ehill_over_U.npy ... largest difference 0.000e+00`.

Observation from the 150 x 150 test figure: at 1 Myr the max() surface is one channel, one cell
wide, with two branches and no side valleys, between smooth convex hillslopes; the sum model's
surface it started from has a branching valley network.

### 5. Full run to 2 Myr: steady over the southern two thirds, channel tips still moving in the north

80000 steps of 25 yr, 3223 s wall, no pits at any step, largest K A^m dt / dx 0.1587. Kept from this
state: `z_2Myr.npy`, `params_2Myr.json`, `steady_state_2Myr.txt`, `dzdt_over_U_1.9to2.0Myr.npy/.png`.
Pasted (steady_state.py, last 100 steps; then the last-stretch map against uniform_dep0's):

      max over core nodes of |dz/dt|/U:  largest of the steps 5.768e-01, median of the steps 5.609e-01
      99th percentile over core nodes:   largest of the steps 1.818e-02, median of the steps 1.806e-02
      median over core nodes:            largest of the steps 5.134e-04, median of the steps 5.123e-04
      mean elevation: 24.798959 m at the first of them, 24.799003 m at the last (change 4.400e-05 m in 2475 yr: d(mean z)/dt = 1.778e-04 U)
    dzdt_over_U over last stretch: abs max 0.2080 p99 0.01655 median 0.000513 mean 0.000190
    dep0 same: abs max 0.0945 p99 0.00799 median 0.000453 mean -0.000569
    n_sp every 8000 steps: [6113 6146 6175 6178 6177 6179 6185 6181 6174 6180]
    p99 per step every 8000 steps: [0.0783 0.0555 0.0474 0.0305 0.0199 0.0131 0.0117 0.0121 0.0160 0.0182]

By uniform_dep0's own numbers (max 5.8e-2 median of steps, p99 8.4e-3, median 2.7e-4) this is not
yet as steady: the median is within a factor of two, the 99th percentile is twice as large and
rose over the last 0.5 Myr, and the max is ten times larger. The map (`dzdt_over_U_1.9to2.0Myr.png`)
puts all of it at a few channel tips in the northern third (the largest patch 2078 cells around
row 454, column 495, up to 0.21 U); the southern two thirds are white.

Decision (mine, a proposal): run on to 4 Myr (`SCHEDULE=3.9e6:25:lemdemo,4e6:25:lemdemo
./launch_max.sh --resume 1`), then measure. The 2 Myr surface is kept for comparison.

### 6. The whole measurement chain on the 2 Myr state (`at_2Myr/`, a complete copy; kept)

export_dem.py, verify_dem.py, flowline_convergence.py, chi_diffusion_known.py,
chi_three_integrals_known.py, all unchanged, and process_shares.py, run on `at_2Myr/` while the
model runs on. They all run on a max() surface without change. The 2 Myr numbers are in
`at_2Myr/chi_three_integrals.txt` and `at_2Myr/process_shares.txt`; the 4 Myr ones follow below.
Flow lines at 2 Myr: arrived 83878, stalled 0, left 5594 (uniform_dep0: 83518, 0, 5959).

### 7. Run to 4 Myr (final): what exists

`params.json` (equation "dz/dt = U - max(K A^m S^n, -D del^2 z)"), `z.npy`, `area.npy`,
`receiver.npy`, `esp_over_U.npy`, `ehill_over_U.npy`, `process.csv`, `history.csv`, `dem_2m.tif`
(and 10 m, 30 m), `flowline/` (a_line, a_lost, a_d8, filled, a_len, rasters.npz, known_tips.csv,
model_tops.csv), `chi_diffusion_known.txt`, `chi_three_integrals.txt/.csv/.png`,
`process_shares.txt`, `hillshade_uniform_dep0_uniform_max.png`, `steady_state.txt/.png`,
`verify.txt` (its CHECK 0 residual is that of the SUM equation and does not apply here).
160000 steps of 25 yr, 9526 s wall, no pits at any step. Everything was made by
`./launch_max.sh` (then `SCHEDULE=3.9e6:25:lemdemo,4e6:25:lemdemo ./launch_max.sh --resume 1`)
and `./postprocess_max.sh`.

Steady state (steady_state.py, last 100 steps; then per-cell means over the last 100 kyr):

    last 100 steps (t 3997525 to 4000000 yr, dt [25.0] yr):
      max over core nodes of |dz/dt|/U:  largest of the steps 4.886e-01, median of the steps 2.049e-01
      99th percentile over core nodes:   largest of the steps 1.783e-02, median of the steps 1.780e-02
      median over core nodes:            largest of the steps 2.482e-04, median of the steps 2.481e-04
      mean elevation: 24.782354 m at the first of them, 24.782364 m at the last (change 1.000e-05 m in 2475 yr: d(mean z)/dt = 4.040e-05 U)
    uniform_max 3.9-4.0 Myr mean dz/dt over U per cell: abs max 0.1622 p99 0.01676 median 0.000242 mean 0.000012; cells > 0.01: 8181
    uniform_max 1.9-2.0 Myr mean dz/dt over U per cell: abs max 0.2080 p99 0.01655 median 0.000513 mean 0.000190; cells > 0.01: 7211
    uniform_dep0 8.1-8.2 Myr mean dz/dt over U per cell: abs max 0.0945 p99 0.00799 median 0.000453 mean -0.000569; cells > 0.01: 2664
    every 0.4 Myr: stream-power cells [6146 6178 6179 6181 6180 6167 6173 6170 6160 6161]
    p99 per step: [0.0555 0.0305 0.01308 0.01206 0.01818 0.01868 0.00641 0.02403 0.01913 0.01773]
    z(4 Myr) - z(2 Myr): mean -0.0166 RMS 0.5420 min -10.585 max 6.987 m
    z(4 Myr) - z(uniform_dep0): mean 0.5388 RMS 1.4933 min -11.344 max 10.693 m

The median cell and the mean elevation are as steady as in uniform_dep0 (median 2.5e-4 against
2.7e-4 per step; d(mean z)/dt 4e-5 U). The 99th percentile is not: 1.8e-2 against 8.4e-3, and it did
not fall between 2 and 4 Myr. A few channel tips in the north keep moving (up to 10 m of change in
elevation between 2 and 4 Myr at them). I stopped at 4 Myr; whether to run on is Andy's call.

### 8. Measurements at 4 Myr (pasted from the output files)

chi_three_integrals.txt, uniform_max:

    RUN runs/uniform_max: K 1e-05, D 0.02, U 0.0001; known l_c = D / (K A_0^m) = 53.2145 m; k_s = U / (K A_0^m) = 0.266073; U / D = 0.005000 1/m. Model tops (I >= 0.9, none draining in, not on the edge): 215, written to runs/uniform_max/flowline/model_tops.csv
    Heads with a full path: 192 of 215; D8 area at the snapped head, 25th, median, 75th: 320, 422, 525 m^2.
    Chosen: head 16 (row of HEADS, from 0) at 500663.0, 4901139.0; snapped cell A = 424 m^2.
    Path: 163 cells, 347 m from crest to lower end; crest 46.0 m, head 40.5 m, lower end 16.9 m (A = 94464 m^2).
      chi_D: slope 0.281, RMS misfit 0.34 m
    The channel alone, head to lower end (149 cells, 310 m along the path, A 424 to 94464 m^2): one line z ~ chi, chi measured from the lower cell of the part: slope 0.2659 (known k_s 0.2661), intercept 16.91 m (that cell 16.90 m), RMS misfit 0.00 m, R^2 1.0000.
    The hillslope alone, crest to head (15 cells, 37 m along the path, A 4 to 424 m^2): one line z ~ chi_h, chi_h measured from the lower cell of the part: slope 0.2416 (known k_s 0.2661), intercept 40.50 m (that cell 40.46 m), RMS misfit 0.08 m, R^2 0.9980.
    Residual of the one line z ~ chi_D over the whole path (slope 0.281, known k_s 0.2661; elevation minus the line) [m]: min -0.60 at 295 m upstream of the lower end, max +0.94 at 327 m; RMS 0.34; crest to head: mean +0.72, RMS 0.74; head to lower end: mean -0.07, RMS 0.27.

The same lines of runs/uniform_dep0/chi_three_integrals.txt AS IT STANDS NOW (it was regenerated at
00:53 on 23 November by another session with an updated dev/flowline_heads/chi_three_integrals.py;
the hillslope and chi_D numbers differ from the 0.2055 / 0.12 and 0.2777 / 0.25 of the brief;
uniform_max was run with the same, updated scripts):

    RUN runs/uniform_dep0: K 1e-05, D 0.02, U 0.0001; known l_c = D / (K A_0^m) = 53.2145 m; k_s = U / (K A_0^m) = 0.266073; U / D = 0.005000 1/m. Model tops (I >= 0.9, none draining in, not on the edge): 147, written to runs/uniform_dep0/flowline/model_tops.csv
    Heads with a full path: 147 of 147; D8 area at the snapped head, 25th, median, 75th: 424, 520, 620 m^2.
    Chosen: head 14 (row of HEADS, from 0) at 500573.0, 4901153.0; snapped cell A = 520 m^2.
    Path: 157 cells, 357 m from crest to lower end; crest 47.8 m, head 37.5 m, lower end 19.1 m (A = 86984 m^2).
      chi_D: slope 0.2868, RMS misfit 0.37 m
    The channel alone, head to lower end (130 cells, 285 m along the path, A 520 to 86984 m^2): one line z ~ chi, chi measured from the lower cell of the part: slope 0.2661 (known k_s 0.2661), intercept 19.08 m (that cell 19.08 m), RMS misfit 0.00 m, R^2 1.0000.
    The hillslope alone, crest to head (28 cells, 72 m along the path, A 4 to 520 m^2): one line z ~ chi_h, chi_h measured from the lower cell of the part: slope 0.2386 (known k_s 0.2661), intercept 37.31 m (that cell 37.47 m), RMS misfit 0.15 m, R^2 0.9980.
    Residual of the one line z ~ chi_D over the whole path (slope 0.2868, known k_s 0.2661; elevation minus the line) [m]: min -0.81 at 280 m upstream of the lower end, max +0.71 at 314 m; RMS 0.37; crest to head: mean +0.42, RMS 0.46; head to lower end: mean -0.09, RMS 0.35.

Flow lines the same way: the current flowline_convergence.py, rerun on uniform_dep0's dem_2m.tif
into the scratchpad, gives a_line, a_lost, a_d8, filled, a_len byte-identical (`cmp`) to
runs/uniform_dep0/flowline, so the two runs' rasters come from one method.

process_shares.txt (both runs, one script):

    RUN runs/uniform_dep0: dz/dt = U - K A^m S^n + min(D del^2 z, 0); erosion sum, deposit False
      inputs z.npy, area.npy, receiver.npy (601 x 602 nodes of 2 m); U 0.0001 m/yr, K 1e-05, D 0.02 m^2/yr, m 0.525, n 1; t_end 8200000 yr
      core cells 359400: mean z 24.2435 m, max z 63.3230 m
      E / U over core cells (min 25th median 75th max):  0.7928  0.9999  1.0001  1.0004  1.0715
      stream-power cells (E_sp >= E_h): 11815 (share 0.03287); hillslope cells: 347585 (share 0.96713)
      E_h / U = minus the Laplacian over U / D (min 25th median 75th max):
        on hillslope cells     0.4382  0.7625  0.8581  0.9293  1.0081
        on stream-power cells  -98.4699  -47.6085  0.1567  0.4368  0.5136
      E_sp / U (min 25th median 75th max):
        on hillslope cells     0.0008  0.0710  0.1422  0.2377  0.5121
        on stream-power cells  0.4379  0.5597  0.8075  1.0000  1.0715
      hillslope cells with E_h / U within 0.99 to 1.01: share 0.0154; stream-power cells with E_sp / U within the same: share 0.4870
      hillslope cells with E_h / U within 0.9 to 1.1: share 0.3596; stream-power cells with E_sp / U within the same: share 0.4942
      hillslope cells with del^2 z > 0 (concave): 0; stream-power cells with del^2 z > 0: 5781 of 11815
      tops (stream-power cells that no stream-power cell drains into): 1581; drainage area at them [m^2] (min 25th median 75th max): 84.0000  160.0000  188.0000  232.0000  732.0000
      drainage density: 26259.4 m of stream-power cells over 1437600 m^2 = 0.018266 1/m (1 / that: 54.7 m)
      dropped flux: sum of max(D del^2 z, 0) over core cells / (U * core cells) = 0.7678; the part of it on stream-power cells 0.7678
      slope across the 1581 tops that have a donor (25th median 75th): donor of largest area 0.2840  0.3116  0.3367; the top 0.3034  0.3308  0.3628; its receiver 0.1616  0.3087  0.3477; top over donor 1.0176  1.0572  1.1324

    RUN runs/uniform_max: dz/dt = U - max(K A^m S^n, -D del^2 z); erosion max, deposit False
      inputs z.npy, area.npy, receiver.npy (601 x 602 nodes of 2 m); U 0.0001 m/yr, K 1e-05, D 0.02 m^2/yr, m 0.525, n 1; t_end 4000000 yr
      esp_over_U.npy (the model's own) against this script's, over core cells: largest difference 4.441e-16
      ehill_over_U.npy (the model's own) against this script's, over core cells: largest difference 0.000e+00
      core cells 359400: mean z 24.7824 m, max z 65.6463 m
      E / U over core cells (min 25th median 75th max):  0.8533  0.9997  1.0000  1.0002  1.4539
      stream-power cells (E_sp >= E_h): 6161 (share 0.01714); hillslope cells: 353239 (share 0.98286)
      E_h / U = minus the Laplacian over U / D (min 25th median 75th max):
        on hillslope cells     0.8958  0.9997  1.0000  1.0002  1.2552
        on stream-power cells  -114.1458  -66.5129  -54.1343  -40.4491  0.4983
      E_sp / U (min 25th median 75th max):
        on hillslope cells     0.0009  0.0728  0.1474  0.2545  0.9988
        on stream-power cells  0.8533  0.9997  1.0000  1.0003  1.4539
      hillslope cells with E_h / U within 0.99 to 1.01: share 0.9777; stream-power cells with E_sp / U within the same: share 0.9722
      hillslope cells with E_h / U within 0.9 to 1.1: share 0.9999; stream-power cells with E_sp / U within the same: share 0.9987
      hillslope cells with del^2 z > 0 (concave): 0; stream-power cells with del^2 z > 0: 6158 of 6161
      tops (stream-power cells that no stream-power cell drains into): 154; drainage area at them [m^2] (min 25th median 75th max): 196.0000  396.0000  480.0000  572.0000  804.0000
      drainage density: 14034.4 m of stream-power cells over 1437600 m^2 = 0.009762 1/m (1 / that: 102.4 m)
      dropped flux: sum of max(D del^2 z, 0) over core cells / (U * core cells) = 0.9229; the part of it on stream-power cells 0.9229
      slope across the 154 tops that have a donor (25th median 75th): donor of largest area 0.3323  0.3822  0.4270; the top 0.3592  0.3913  0.4395; its receiver 0.3142  0.3384  0.3712; top over donor 0.9653  1.0341  1.1422

chi_diffusion_known.txt (I = K A^m S / U; in a max() run I >= 1/2 does NOT mark a process tip):

    I = K A^m S / E over 360000 cells: 16929 with I >= 1/2. Known tips (not on the DEM's edge): 2491, written to dev/synthetic_landlab/runs/uniform_max/flowline/known_tips.csv
      at the known tips: I quartiles 0.507 0.515 0.533; D8 area [m^2] 140 160 196; D8 area of the largest donor [m^2] 128 148 180

### 9. Observations (measurement, no interpretation)

1. Hillslope cells: minus the Laplacian over U / D is 1.0000 at the median, quartiles 0.9997 and
   1.0002, 97.8 % of cells within 1 %; in uniform_dep0 the median is 0.8581 and 1.5 % are within 1 %.
2. Stream-power cells: 6161 (1.71 % of core cells) against 11815 (3.29 %) by the same rule in
   uniform_dep0; drainage density 0.009762 against 0.018266 1/m. Tops by the process rule: 154
   against 1581. Tops by the unchanged I >= 0.9 rule: 215 against 147; in a max() run that rule also
   takes hillslope cells (E_sp / U on hillslope cells reaches 0.9988), so 215 and 147 are not the
   same kind of count. Drainage area at the process tops: median 480 m^2 against 188 m^2.
3. The channels are one cell wide and concave in every cell but 3 (6158 of 6161 with del^2 z > 0,
   median Laplacian 54 times -U / D); no hillslope cell is concave (0 of 353239).
4. Dropped flux: the diffusive flux that converges on stream-power cells and is not laid down is
   0.9229 of the rock uplifted, against 0.7678 in uniform_dep0.
5. Slope across a top (donor of largest area, top, receiver; medians): 0.3822, 0.3913, 0.3384;
   uniform_dep0 0.3116, 0.3308, 0.3087. The step down the path is of the same size in both.
6. The valley network of uniform_max is the one it was given: the hillshades of the two runs
   show the same valleys in the same places (`hillshade_uniform_dep0_uniform_max.png`). The
   surface is on average 0.54 m higher (mean z 24.7824 against 24.2435 m).
7. The 150 x 150 test ended as one unbranched channel pair between smooth convex slopes (section 4).
8. Chosen channel: channel chi slope 0.2659, RMS 0.00 m (known 0.2661); hillslope chi_h slope
   0.2416, RMS 0.08 m; chi_D over the whole path slope 0.281, RMS 0.34 m. uniform_dep0 now:
   0.2661 / 0.00; 0.2386 / 0.15; 0.2868 / 0.37. The chosen channel is not the same one in the two
   runs, and at 2 Myr another channel of uniform_max was chosen and gave chi_h slope 0.3591, RMS
   0.25 m (`at_2Myr/chi_three_integrals.txt`): the hillslope number depends on the channel.

### 10. What is physically odd about the max() rule (interpretation, marked as such)

- Hypothesis from 1, 3, 4: the hillslope is the solution of del^2 z = -U / D hung from the channel
  cells, and all of its sediment (92 % of the uplifted rock, the rest leaves at the open edge) is
  handed to channel cells that take it at no cost. The sum model drops flux the same way (77 %,
  deposit 0), so this is a matter of degree, not a new defect of max().
- Hypothesis from 2, 6, 7: nothing in the rule grows a channel on a smooth convex slope, because a
  hillslope cell becomes a channel only if K A^m S reaches U there, and A on a convex slope stays
  small. The network may therefore be inherited from the start rather than set by the rule. A run
  from the random initial surface would test this (about 3.6 h for 8 Myr at 25 yr steps); NOT run.
- The switch is sharp in curvature (from -U / D to about +54 U / D in one cell) and not in slope.
- There is no cell with I between about 0 and 1 that is "half channel": the transition zone that
  uniform_dep0 has (hillslope E_h / U from 0.44 to 1) is gone, so chi_h on the hillslope is the
  pure U / D parabola of the Poisson surface.

### 11. Choices of mine that the brief did not make (each a proposal)

1. Forward Euler, unsplit, dt = 25 yr throughout (the brief allowed changes; the sum model is
   implicit in stream power with dt up to 500 yr). Halving dt changed the 150 x 150 surface by at
   most 4.6e-6 m.
2. Start from uniform_dep0's final surface (the parent session's proposal), t counted from it.
3. Run length: 2 Myr, then on to 4 Myr; stopped there although the tips still move.
4. Last-stretch window of dzdt_over_U.npy: 100 kyr, as uniform_dep0's.
5. Stream-power cell: E_sp >= E_h (ties to stream power); S clipped at 0.
6. Finder rule "lemdemo" throughout (no pit ever occurred, so it never ran).
7. The 2 Myr state is kept as `at_2Myr/` with its own full set of outputs.
8. process_shares.py's definitions of top, drainage density, dropped flux, and slope across a top.
