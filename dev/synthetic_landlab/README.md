# A synthetic landscape with known U, K, and D (Landlab)

A 1.2 km block of 2 m cells, uplifted at a uniform rate and eroded by stream-power incision and
linear hillslope diffusion with uniform K and D, run to steady state. It is ground on which
the channel-head and hillslope-to-channel methods of `dev/flowline_heads/` can be run with the
answers known beforehand: the crest Laplacian, the channel steepness, l_c, and the cross-over.

Six runs are here: the control (`uniform_dep0`), a second one with four times the diffusivity
(`uniform_dep0_D4`), the plain-equation run that the control departs from (`uniform_plain`), and
three with layered rock (`layered_a`, `layered_b`, `layered_c`). `REPORT.md` is the working log,
with every dead end and the command behind each number.

## The run to use: `runs/uniform_dep0/`

Finished, exported, and verified. 8.2 Myr of model time, 21000 steps, 91 minutes of wall time
(5464 s, with two other runs sharing the machine).

| file | what it is |
|---|---|
| `dem_2m.tif`, `dem_2m.npy` | elevation [m], 600 x 600 cells of 2 m, north up, float64, EPSG:26915 (only so that the units are meters; the origin is arbitrary). The south row is the open edge, z = 0. |
| `dem_10m.tif/.npy`, `dem_30m.tif/.npy` | the mean of each 10 m and 30 m block of those cells |
| `balance_ratio.tif` | K A^m a / D with a = A / dx: above 1 where the stream-power term of chi_D is the larger |
| `crossover_cells.tif` | 1 on the first cell down each D8 path where that ratio reaches 1 (the known cross-over), else 0 |
| `dzdt_over_U_2m.tif`, `dzdt_over_U.png`, `dzdt_summary.txt` | the mean rate of change of each cell over the last 100 kyr, over U: where the surface is not yet steady |
| `hillshade.png`, `verify.png`, `steady_state.png` | figures |
| `params.json` | every parameter, the schedule, versions, the command |
| `verify.txt`, `steady_state.txt`, `export.txt` | the printed checks |
| `z.npy`, `area.npy`, `receiver.npy` | all 601 x 602 model nodes, south row first, with Landlab's drainage area and receivers |
| `history.csv`, `checkpoint.npy/.json` | one row per step; the restart state |

## The equation, and the one departure from the brief

    dz/dt = U - K A^m S^n + min(D del^2 z, 0)

The diffusion term erodes and does not deposit (`LinearDiffuser(deposit=False)`, the default of
the GeomorphOnline model `lemdemo`). **This departs from the plain equation
dz/dt = U - K A^m S^n + D del^2 z that was asked for.** On every cell where the surface is convex
(del^2 z < 0: crests and hillslopes) the two are the same equation. They differ on concave cells,
which here are the valley floors: there diffusion adds nothing and the cell obeys U = K A^m S^n
exactly.

The reason, measured in the exploratory runs (`REPORT.md`): with deposition on, D8 routing, and
one-cell channels, the channel cells must also remove everything diffusion delivers to them. The
channels then sit 8 to 17 times steeper than (U/K)^(1/n), by a factor that depends on the cell
size, and part of the block drains as sheets of parallel flow down the grid columns. That is not
a surface with a known channel steepness. The plain-equation run exists (`runs/uniform_plain/`,
same parameters, seed, and start) so that this can be seen; see "The other two runs".

Nothing else acts: no incision threshold, no nonlinear diffusion, no sediment deposition by the
streams; U, K, D uniform.

## Parameters (each one a proposal)

| quantity | value | source or reason |
|---|---|---|
| U | 1e-4 m/yr | 0.1 mm/yr; sets the time scale only (the surface depends on U/K and U/D) |
| K | 1e-5 m^(1-2m)/yr | with D gives l_c = 53.2 m; chosen over 4e-5 in 1 km trials: hillslopes a median 18 cells long against 10, relief about 60 m against 17 m |
| D | 0.02 m^2/yr | U/D = 0.005 1/m, so a 40 m hillslope ends at a gradient of about 0.2 |
| m, n | 0.525, 1 | the brief; m/n is dreich's default, as in `dev/flowline_heads` |
| dx | 2 m | the brief (1 or 2 m); 1 m would cost 16 times the steps |
| grid | 601 x 602 nodes: 600 x 600 cells, 1.2 km | what the compute allowed; divides into 10 m and 30 m blocks |
| edges | south row open at z = 0; west, east, north closed | lemdemo's default |
| seed | 0 | |
| start | `make_initial.py 601 602 2 0`: a self-affine random surface (Hurst 0.5, standard deviation 2 m) on a tilt of 0.01 towards the open edge, depressions filled with a 1e-4 m step | MINE, after two dead ends: lemdemo's flat start with a millimeter of noise grew a network locked to the grid, and a tilted plane with 0.1 m of noise gave parallel flow with no valleys |
| A_0 | 1000 m^2 | reference area of chi and l_c, as in `dev/flowline_heads` (not a model parameter) |

Derived: U/D = 0.005 1/m; U/K = 10; (U/(K A_0^m))^(1/n) = 0.266073 (the slope of z on chi);
l_c = D/(K A_0^m) = 53.2145 m; L_c = (D/K)^(1/(2m+1)) = 40.762 m; the cross-over
a (A/A_0)^m = l_c with a = A/dx falls at A_x = (D dx/K)^(1/(1+m)) = 230.15 m^2
(printed by `verify_dem.py`).

## Components, time stepping, routing

Followed `~/models/landscape-evolution-demo/src/lemdemo/model.py` (class `Landscape`, the code
behind the GeomorphOnline `lem_panel` app); the same components are in
`Courses/Geomorphology/2026/assignments/probes/L13_lem_scaling.py` and
`Courses/Geomorphology/2026/SanGabriel-Uplift-Hill-Fluvial/sgm_lecture.py` (`run_model`).
Landlab 2.11.0 (the version those run on), in a venv made for this in the session scratchpad;
the conda env `landlab-dev` does not import landlab (`REPORT.md`).

- `FlowAccumulator(flow_director="D8", depression_finder="DepressionFinderAndRouter")`
- `FastscapeEroder(K_sp, m_sp, n_sp)`: implicit in elevation, no threshold
- `LinearDiffuser(linear_diffusivity, deposit=False)`: explicit, five-point Laplacian, sub-stepped
  inside each step at 0.15 dx^2 / D = 30 yr
- loop, lemdemo's: `z[core] += U dt; diffuse(dt); route; erode(dt)` (first-order splitting)

Two things differ from lemdemo, both in how the run gets to its steady state and neither in the
equation:

1. **Depression finder off while the network grows.** `DepressionFinderAndRouter` cost about 10 s
   per step on 250000 nodes of a pitted surface. The long first stretch runs without it (a pit is
   a sink until it spills), the pit count is logged every step, and the final stretches run
   lemdemo's rule. With no pits the two are the same stepper.
2. **The time step shrinks at the end.** The loop diffuses before it erodes, so at dt = 500 yr
   the stepper's own fixed point misses the equation by a quarter of U at the crests. At
   dt = 25 yr (below the diffuser's sub-step) the miss is 3e-4 U in the median, and dt = 5 yr is no
   better. Schedule: 8 Myr at dt = 500 yr with no
   finder, 100 kyr at 100 yr, 100 kyr at 25 yr, the last two with lemdemo's finder rule. No step
   of the run had a pit.

## Steady state

Per step, over the 359400 core nodes, last 100 steps at dt = 25 yr (`steady_state.txt`):

| statistic over core nodes of \|dz/dt\| / U | largest of the 100 steps | median of the 100 steps |
|---|---|---|
| max | 2.677e-01 | 5.826e-02 |
| 99th percentile | 8.557e-03 | 8.399e-03 |
| median | 2.757e-04 | 2.724e-04 |

Mean elevation: 24.3927 m at 2.1 Myr, 24.3214 m at 4.2 Myr, 24.2679 m at 6.3 Myr, 24.2435 m at
8.2 Myr; over the last 100 steps d(mean z)/dt = -3.394e-04 U (`steady_state.png`).

It is steady to better than 0.01 U on 99 % of the block and **not** everywhere: a few divides are
still migrating. Over the last 100 kyr the mean rate of change of a cell is 4.530e-04 U in the
median and 7.993e-03 U at the 99th percentile, with a maximum of 9.448e-02 U, and 0.74 % of the
cells exceed 0.01 U (`dzdt_summary.txt`). `dzdt_over_U_2m.tif` and `dzdt_over_U.png` show where,
so that those spots can be masked. The 99th percentile was 0.17 U at 1.8 Myr and the run was
lengthened from 2.7 to 8.2 Myr for that reason; the last divides move slowly.

## Checks from the DEM alone (`verify_dem.py`, output in `runs/uniform_dep0/verify.txt`)

`verify_dem.py` reads only `dem_2m.tif` and the parameters, routes the flow with its own D8
(which reproduces Landlab's drainage area on every cell), and defines every quantity in its
header.

| check | statistic | measured | known |
|---|---|---|---|
| 0, the equation itself | residual (U - K A^m S^n + min(D del^2 z, 0)) / U over all 359400 core cells | median of the absolute value 2.707e-04; 90th percentile 1.135e-03; 99th 9.441e-03; max 2.072e-01 | 0 |
| 1, crest Laplacian | -D del^2 z / U on the 15704 cells that no cell drains to (five-point Laplacian) | quartiles 0.9680, 0.9781, 0.9879 | 1 - K A^m S^n / U there: quartiles 0.9679, 0.9780, 0.9874 (ratio of the two: 1.0000, 1.0002, 1.0005) |
| 1, summits | the same on the 22 local maxima; median Laplacian | -4.997170e-03 1/m | -U/D = -5.000000e-03 1/m |
| 2, channels | least-squares slope of z on chi (A_0 = 1000 m^2, m/n = 0.525) over the 3614 cells with A >= 1e4 m^2 | 0.266046, RMS misfit 0.004 m | (U/(K A_0^m))^(1/n) = 0.266073; ratio 0.9999 |
| 2, channels | K A^m S^n / U over the same cells | quartiles 0.9999, 1.0000, 1.0001 | 1 |
| 3, cross-over | first cell down each crest path where the incision term is at least U/2 (15356 of 15704 paths): path length from the crest | quartiles 23.8, 50.9, 79.2 m | see below |
| 3, cross-over | drainage area of that cell, and of the cell above it | quartiles 2518, 15672, 109495 m^2; above it 40, 92, 148 m^2 | A_x = 230.15 m^2 (a (A/A_0)^m = l_c with a = A/dx) |

**The crest Laplacian is not exactly -U/D, and the difference is known**: the incision term acts
on every cell, crest cells included (A = one cell, S > 0), and takes 1 to 3 % of U there. On true
summits it takes 0.1 %.

**The cross-over is a jump, not a gradual hand-over.** By drainage-area bin the incision term rises
to about a third of U on the hillslopes (median 0.3647 U for 169 to 300 m^2) and is U on every
channel cell; a path goes from one to the other in a single step, where it drops into a channel
one cell wide and its drainage area jumps from about 100 m^2 to thousands. The surface has no
concave hollows (that is what min(D del^2 z, 0) removes). So on this DEM the first cell with
K A^m >= D/a (`crossover_cells.tif`, 904 cells) is in most valleys the channel's own first cell,
and the distance to it from the crest is the hillslope length: quartiles 9, 20, 32 cells
(22.6, 50.5, 79.3 m). The table of medians by drainage area in `verify.txt` also gives S against
chi_D's blend slope U / (K A^m + D/a): the ratio is 10.7 at one cell of area, 1.0 near 130 m^2, and
0.52 at 300 to 533 m^2, because on a D8 hillslope a = A/dx overstates the distance from the crest
wherever flow lines converge or run diagonally.

## Grid lock and hillslope length

Channel cells (A >= 1e4 m^2) and their D8 directions, against the 1 m lidar DEM of Mid Bailey
Run (`gridlock_real_mbr.txt`):

| | this DEM | Mid Bailey Run |
|---|---|---|
| share along rows or columns / diagonals | 0.632 / 0.368 | 0.480 / 0.520 |
| straight single-direction runs: 99th percentile, longest [cells] | 23, 64 | 10, 35 |
| share of channel cells in straight runs of 10 or more cells | 0.349 | 0.077 |

The network is dendritic and irregular in plan (`hillshade.png`), and it drains south, so 0.40 of
those cells point south. It is straighter than real ground: a third of the channel length is in
straight runs of 20 m or more, against 8 % at Mid Bailey Run, and one diagonal reach is visible in
the hillshade. That is moderate grid lock, not the total lock of the first two starts.
Hillslopes are 9, 20, 32 cells long at the quartiles (5th percentile 1 cell, 95th 54);
16.8 % of crest paths reach a channel in 5 steps or fewer (crest cells beside a channel).
What I would change to reduce the lock further, none of it done: a rougher start (standard
deviation of 5 to 10 m rather than 2 m), or all four edges open so that no direction is favored.
The routing stays D8 either way, since FastscapeEroder needs one receiver per cell.

## The other two runs

**`runs/uniform_dep0_D4/`: the second known case.** The same run with D = 0.08 m^2/yr (D x 4;
D / 4 would have made U/D = 0.02 1/m and hillslopes steeper than 0.6), same seed and start, so
l_c = 212.858 m, L_c = 80.158 m, A_x = 571.22 m^2, U/D = 0.00125 1/m. 5.1 Myr (5 Myr at dt = 500 yr,
then 100, 25, and 6.25 yr), 26100 steps, 10790 s of wall time. Same files as `uniform_dep0`.

| | measured | known |
|---|---|---|
| per-step \|dz/dt\| / U over core nodes, last 100 steps: max, 99th percentile, median (medians of the steps) | 4.446e-02, 4.284e-03, 8.135e-04 | 0 |
| residual of the equation over core cells: median, 99th percentile of the absolute value | 8.143e-04, 4.552e-03 | 0 |
| crest cells (8423): -D del^2 z / U quartiles | 0.9837, 0.9892, 0.9958 | 1 - K A^m S^n / U: 0.9837, 0.9892, 0.9952 |
| summits: median Laplacian | -1.250197e-03 1/m | -U/D = -1.250000e-03 1/m |
| slope of z on chi, 2446 cells with A >= 1e4 m^2 | 0.265917 (RMS 0.005 m) | 0.266073; ratio 0.9994 |
| hillslope length to the first cell with K A^m >= D/a: quartiles | 16, 37, 60 cells (40.9, 97.3, 148.5 m) | |
| relief; slope median, 99th percentile | 52.379 m; 0.0855, 0.1796 | |
| share of channel cells (A >= 1e4) in straight runs of 10 or more cells; longest run | 0.396; 46 cells | Mid Bailey Run 0.077; 35 |

With A_0 = 1000 m^2 and this D, cells of 1000 m^2 are still hillslope (A_x = 571 m^2 is where the
two terms of chi_D cross, and the incision term is well under U there), so a chi-z fit that
starts at A >= 1000 m^2 gives 0.8897 of the known slope with an RMS of 2.444 m.

**`runs/uniform_plain/`: the plain equation, kept as the record of what it does.** Same
parameters, seed, and start as `uniform_dep0` with `deposit=True`; 4.1 Myr. The valleys that the
rough start seeded were filled, and the block became one ramp: every column of cells drains
straight to the south edge (600 straight runs, median 350 cells long), no cell reaches
A = 1e4 m^2, relief 330.473 m, median slope 0.2430 and maximum 0.4521, and the top is still
rising (max \|dz/dt\| / U 0.12 over the last 100 steps). Not steady and not a control. The
exploratory 1 km runs with larger K did keep some valleys under the plain equation, with
channels 8 to 17 times steeper than (U/K)^(1/n) (`REPORT.md`).

## Layered-bedrock runs (`runs/layered_a`, `layered_b`, `layered_c`)

Horizontal strata rising through `uniform_dep0`'s surface (`run_layered.py`): same grid, U, m, n,
loop, and dt = 25 yr. The exposed layer is L = floor((z - U t) / H), odd L the contrast layer;
K and D at a node are its layer's. There is no steady state.

| case | odd layers | even layers |
|---|---|---|
| a | K_base / 3, D_base | K_base, D_base |
| b | K_base, 3 D_base | K_base, D_base |
| c | K_base / 3, D_base | K_base, 3 D_base |

Proposals: the contrast factors of 3 (from the brief); H = 15 m (the uniform relief is 63.3 m, so
about four layers are exposed, and a layer's outcrop band is about 75 m, 37 cells, wide on a 0.2
slope); 600 kyr = two layer pairs through the surface (4 H / U); snapshots at 375, 450, 525, and
600 kyr (the last pair's passage); erosion rate E = U - dz/dt over the 500 yr before a snapshot.
Landlab's LithoLayers was not used: for flat layers under uniform uplift the exposed layer is the
closed form above, with no state to carry (`run_layered.py` header). LinearDiffuser puts a node
array of D on a link as the larger of its two nodes. In cases b and c the 3 D_base layers are
stepped at D dt / dx^2 = 0.375 (three diffuser sub-steps per step), so the splitting error there
is larger than in the uniform run; the residual line below measures it.

Each `snap_<t>yr/` holds `dem_2m.tif/.npy`, `dem_10m`, `dem_30m`, `K_2m.tif`, `D_2m.tif`,
`layer_2m.tif`, `E_2m.tif`, `balance_ratio.tif` (K A^m a / D with each cell's own K and D),
`crossover_cells.tif`, `hillshade.png`, `verify_layered.png`, `verify_layered.txt`,
`by_layer.csv`, and the full-node `z, area, receiver, K, D, layer, E .npy` with `params.json`.
`by_layer_all_snapshots.csv` in each run directory gathers the by-layer rows.

What the snapshots show (`verify_layered.py`, from the saved rasters alone; ratios only on cells
at least 10 m from another layer and eroding at 0.01 U or more; all numbers in `REPORT.md`):

| | a (K) | b (D) | c (both) |
|---|---|---|---|
| mean elevation of core cells at 375 / 450 / 525 / 600 kyr [m] | 32.240 / 33.388 / 34.439 / 35.103 | 22.340 / 22.294 / 22.244 / 22.441 | 27.182 / 27.575 / 27.987 / 28.035 |
| max elevation at the same times [m] | 69.333 / 70.684 / 70.915 / 71.560 | 52.626 / 56.494 / 49.935 / 49.797 | 59.678 / 52.490 / 55.216 / 60.611 |
| E/U over core nodes at 600 kyr: median (5th to 95th percentile) | 0.8891 (0.0107 to 2.2905) | 0.9472 (0.4288 to 1.6604) | 0.8747 (0.0091 to 3.0342) |
| median E/U by layer, range over layers and snapshots | 0.13 to 1.25 | 0.19 to 2.08 | 0.12 to 2.64 |
| crest -D del^2 z / E against 1 - K A^m S^n / E (medians by layer) | agree to 0.005 | agree to 0.02 | agree to 0.035 |
| channel steepness over (E / (K A_0^m))^(1/n), A >= 1e4 m^2 (medians by layer) | 0.99 to 1.01 in about half of the layers; 0.34 to 0.96 in the others (knickzones) | 0.998 to 1.000 | 0.96 to 1.00 in most layers; 0.40 to 0.41 in the resistant layer's knickzones |
| residual (E - K A^m S^n + diffusion term) / U away from contacts at 600 kyr: median, 99th percentile of the absolute value | 1.3e-3, 0.079 | 3.9e-3, 0.16 | 5.0e-3, 0.31 |

- Erosion is far from uniform in all three, most in (c).
- The crest Laplacian tracks the local erosion rate, -E/D, once the incision term on the crest
  cell is counted.
- Channel steepness tracks local E/K except in knickzones on the resistant layer, where the
  channel cells are convex and the diffusion term erodes them too (1 + diffusion term / E is the
  same 0.4 there). In the weak layer above a resistant one the channels lie flat on the contact
  with E at rounding level; those cells are left out of the ratios and counted.
- In case (a) the mean elevation is still climbing at 600 kyr: two layer pairs do not bring the
  surface to a repeating cycle.

## Scripts

| script | does |
|---|---|
| `make_initial.py` | the rough, drained starting surface |
| `run_lem.py` | the model: schedule of time steps, checkpoints, `history.csv` |
| `launch_uniform.sh`, `resume_dep0_long.sh`, `resume_D4_long.sh` | the commands that started the uniform runs and resumed two of them with longer schedules |
| `launch_layered.sh` | the command that started the three layered cases |
| `steady_state.py` | steady-state numbers and figure from `history.csv` |
| `export_dem.py` | GeoTIFF and .npy at 2 m, and 10 m and 30 m block means |
| `verify_dem.py` | the checks, the cross-over rasters, the hillshade |
| `gridlock_real.py` | the grid-lock numbers on the Mid Bailey Run lidar DEM (`gridlock_real_mbr.txt`) |
| `postprocess.sh` | the three above, in order, for one run |
| `run_layered.py`, `verify_layered.py`, `postprocess_layered.sh` | the layered runs, their checks, and the wrapper |
| `launch_explore.sh` | the last set of exploratory runs (their output is deleted; numbers in `REPORT.md`) |

`runs/` holds the large arrays (444 MB) and is meant to be ignored by git. `runs/test150_*` are
the small tests that `REPORT.md` refers to. The three PNGs beside this file are from the
exploratory runs and from `uniform_dep0` on its way to steady state (`REPORT.md`).
