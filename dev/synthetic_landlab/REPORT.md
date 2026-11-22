# REPORT: synthetic steady-state landscape (Landlab) -- COMPLETE

Working log. Every number below is pasted from the command shown with it.
Started 2026-11-22.

## Environment

- `~/anaconda3/envs/landlab-dev` does NOT import landlab (`ModuleNotFoundError`): its editable
  finder maps `landlab` to `/home/awickert/models/landlab/landlab`, and the checkout now keeps the
  package in `src/landlab`. Not touched.
- Created a venv at
  `/tmp/claude-1000/-home-awickert-dataanalysis-r-fluvial/46e3c6bf-73e4-406b-bffa-96204fdc9d5e/scratchpad/landlab_venv`
  (`python3 -m venv`, then `pip install landlab==2.11.0 matplotlib`). 2.11.0 is the version in
  `Courses/Geomorphology/2026/SanGabriel-Uplift-Hill-Fluvial/.venv`, which the existing probes run on.
  `python -c "import landlab,numpy,scipy,matplotlib,sys;print(...)"` printed
  `3.12.3 2.11.0 2.5.5 1.18.1 3.11.2` (python, landlab, numpy, scipy, matplotlib).
- GeoTIFFs are written with the system python3 (GDAL 3.8.4), which has no landlab.

## Existing code followed (read only)

- `/home/awickert/models/landscape-evolution-demo/src/lemdemo/model.py` (class `Landscape`): the
  code behind the GeomorphOnline `lem_panel` app. Components, loop order (uplift, diffuse, route,
  erode), initial surface (RandomState(seed).rand / 1000), south edge open and the rest closed, and
  the rule for skipping the depression finder when there are no pits.
- `/home/awickert/Dropbox/Courses/Geomorphology/2026/assignments/probes/L13_lem_scaling.py` and
  `L13_lem_app.py`: the same components; the docstrings record that the app runs
  `LinearDiffuser(deposit=False)`, i.e. `min(D del^2 z, 0)`.
- `/home/awickert/Dropbox/Courses/Geomorphology/2026/SanGabriel-Uplift-Hill-Fluvial/sgm_lecture.py`
  (`run_model`, `zoom_grid`): FlowAccumulator(D8, DepressionFinderAndRouter), FastscapeEroder,
  LinearDiffuser.
- Session transcripts: `~/.claude/projects/-home-awickert-models-landlab` holds only a memory
  directory (gFlex work, no run to follow).

## Small test, 150 x 150 nodes of 2 m (22 November)

Scripts: `run_lem.py` (model), `export_dem.py` (GeoTIFF), `verify_dem.py` (checks from the DEM alone).
Commands (PY = the scratchpad venv's python; both runs to 4 Myr at dt = 500 yr):

    $PY run_lem.py --name test150_dep{1,0} --nrows 150 --ncols 150 --dx 2 --U 1e-4 --K 1e-5 --D 0.02 \
        --m 0.525 --n 1 --seed 0 --deposit {1,0} --schedule 4e6:500 --checkpoint-every 1000
    python3 export_dem.py runs/test150_dep{1,0};  python3 verify_dem.py runs/test150_dep{1,0}

Pasted from the run logs (last line of each) and from `runs/test150_dep*/verify.txt`:

- deposit=1 (the plain equation): `step 8000 t 4000000 yr dt 500 mean z 60.218 max z 103.727 max|dz/dt|/U 4.563e-03 median 2.141e-03 wall 81 s`.
  The surface is ONE ramp with no valleys: `A >= 1000: 0 cells`, `S over core cells: median 0.4083`,
  crest cells `-D lap/U : quartiles 0.9990 0.9990 0.9990` against `1 - K A^m S^n/U : 0.9979`.
  (300 m is too short for valleys at L_c = 41 m: the Peclet number K L^(2m+1) / D is about 60.)
- deposit=0 (lemdemo's default): `step 8000 ... mean z 17.375 max z 34.777 max|dz/dt|/U 4.594e-10 median 2.203e-12 wall 95 s`.
  Channels: `A >= 10000 n 183 slope of z on chi 0.266273 (ratio to predicted 1.0008)`.
  Crests: `-D lap/U : quartiles 1.0381 1.2269 1.6692` (no-donor cells), summits `1.0027 1.0032 1.0033`.
  Residual of the continuous equation at one-cell-area cells: `median R/U -2.543e-01`.
- The routing in `verify_dem.py` reproduces Landlab's: `drainage_area differs ... on 0 of 21904 core cells`, both runs.

Two things learned, both of which shape the big run:

1. **The time step, not the stepper's own dz/dt, limits how well the surface obeys the equation.**
   The loop diffuses first and erodes second, so the Laplacian is taken on a surface whose cells
   have not yet had this step's incision. At dt = 500 yr with D dt / dx^2 = 2.5 the stepper sits at
   a fixed point (|dz/dt|/U ~ 1e-10) that misses the equation by 25 % of U at the crests. The final
   stretch of every run therefore uses a much smaller dt, and steady state is judged by the residual
   of the equation computed from the DEM (check 0), not only by dz/dt.
2. **`deposit` decides what the channels do.** With deposition (the plain equation) diffusion
   fills the valley floors and the streams must also remove that, so they are steeper than
   S A^m = U/K (lemdemo's README says the same); without it the channels sit on U/K exactly but
   the equation is min(D del^2 z, 0). The brief asks for the plain equation: that is the primary
   run. A deposit=0 sibling is run beside it, labeled as a departure.

## Addition to the brief (received from the coordinator during the exploratory runs)

After the uniform primary run is finished, exported, and verified: layered-bedrock runs with
horizontal strata, started from the uniform steady surface. (a) layered K (K_base and K_base/3),
(b) layered D (D_base and 3 D_base), (c) both, resistant K with low D. Snapshots in the last layer
cycle, erosion-rate statistics by layer, GeoTIFFs of z, K, D, layer index, the cross-over raster
(K A^m against D/a) for layered and uniform runs. Order if compute is tight: (a), (b), (c).
Status: PENDING until the uniform run is verified.

## Dead end: lemdemo's flat start on a 1 km grid

Four exploratory runs of 501 x 502 nodes from the flat, millimeter-rough start were killed after
about 10 minutes: `wc -l explore_K1e-4_dep1/history.csv` gave 112 lines flushed and the other three
had flushed none (the buffer holds about 110 rows), so each was taking seconds per step against
about 0.2 s expected from the 150 x 150 timing. Not profiled; the plateau of a flat start has pits
until the incision crosses it, and lemdemo's own comment says the finder is the cost. `run_lem.py`
now starts by default from `0.01 * y + 0.1 * random` (sg_grid's start in `sgm_lecture.py`), which
has a way out everywhere once the first steps of diffusion have smoothed the noise.

## Layered runner tested on the small grid

`run_layered.py` (exposed layer from the closed form L = floor((z - U t) / H); LithoLayers not used,
reason in the script header). Command:
`$PY run_layered.py --name test150_layered_c --base runs/test150_dep0 --case c --H 8 --schedule 1.6e5:100 --snap-times 80000,160000`
(46 s). The exposed-layer map at 160 kyr, printed by an inline check of the saved arrays:

    layer -2: z 0.06 to 8.00 m; K [1.e-05]; D [0.06]; E/U median 1.004
    layer -1: z 8.00 to 16.00 m; K [3.33333333e-06]; D [0.02]; E/U median 2.191
    layer 0: z 16.00 to 24.00 m; K [1.e-05]; D [0.06]; E/U median 0.591
    layer 1: z 24.01 to 31.18 m; K [3.33333333e-06]; D [0.02]; E/U median 1.648
    expected contacts at z = U t + k H = [0.0, 8.0, 16.0, 24.0, 32.0, 40.0]

Contacts sit where the formula puts them and each layer carries one K and one D. The script
asserts that the eroder and the diffuser share memory with the fields it rewrites each step.

## Added checks (coordinator, second message) and the real-DEM reference

`verify_dem.py` now also prints check 4 (grid lock: D8 directions of channel cells and straight-run
lengths) and check 5 (hillslope length in cells from each crest cell to the first cell with
K A^m >= D/a), and writes `hillshade.png`, `balance_ratio.tif`, `crossover_cells.tif`.
Reference on real ground, `python3 gridlock_real.py ../flowline_heads/mbr/rasters.npz`
(the pit-filled 1 m lidar DEM of Mid Bailey Run; output kept in `gridlock_real_mbr.txt`):

    A >= 1000     n   67256  along rows or columns 0.523, diagonal 0.477; ...
         straight runs: n 29419; length [cells] median 1, 90th percentile 5, 99th 13, longest 146; share of channel cells in runs of 10 or more cells 0.157
    A >= 10000    n   23327  along rows or columns 0.480, diagonal 0.520; ...
         straight runs: n 11733; length [cells] median 1, 90th percentile 4, 99th 10, longest 35; share of channel cells in runs of 10 or more cells 0.077
    A >= 100000   n    8632  along rows or columns 0.423, diagonal 0.577; ...
         straight runs: n 4570; length [cells] median 1, 90th percentile 4, 99th 9, longest 27; share of channel cells in runs of 10 or more cells 0.053

## Dead end: the tilted start (0.01 * y + 0.1 m noise) gives a sheet of parallel flow, total grid lock

Four 501 x 502 runs from the tilted start (`launch_explore.sh`: K = 1e-5, 4e-5, 1e-4 with deposit=1,
K = 1e-5 with deposit=0; dt = 500 yr) were checked at their checkpoints with `verify_dem.py` and
killed. All had exactly one crest cell per column (`crest cells (no donors) n 500`) and, where any
cell reached A >= 1000 m^2:

    A >= 1000 n 125000 along rows or columns 1.000, diagonal 0.000; by direction: ... S 1.000 ...
    straight runs: n 500; length [cells] median 250 ... longest 250

Every column drains straight south: a one-dimensional solution, no valleys. Under D8 a column
captures its neighbor only when the cross slope beats the down slope, so the tilted plane is stable
to the smoothed noise. The K = 1e-4, deposit=1 run reached the stepper's fixed point this way
(`max|dz/dt|/U 8.245e-03 median 0.000e+00` at 500 kyr). The tilted start is abandoned; the network
has to grow headward into a flat, rough plateau as in lemdemo, and the cost of pits on that plateau
has to be dealt with instead (next section).

## Cost of the depression finder on the flat start, and what is done about it

Timing of one step (uplift, diffuse, route, erode; dt = 500 yr) on 501 x 502 nodes from lemdemo's
flat start, scratchpad script `time_finder.py`, output pasted:

    none per step [s]: first 0.18, median 0.12, last 0.12; max A 62820; pits 1
    barnes per step [s]: first 6.48, median 2.48, last 2.01; max A 580300; pits 0
    dfr per step [s]: first 5.31, median 10.77, last 9.87; max A 626812; pits 0

(`none` = FlowAccumulator(D8) alone; `barnes` = LakeMapperBarnes as its finder; `dfr` =
DepressionFinderAndRouter, the existing code's.) The plateau keeps its pits until the incision has
crossed it, which is thousands of steps, so `dfr` is out of reach at this grid size.
**Departure, reported:** the network-growth stretch of each run uses no depression finder (a pit
is a sink, not incised, and rises until it spills); the pit count is logged every step; the final
stretch runs lemdemo's rule (finder whenever there are pits). Once the surface has no pits the two
are the same stepper, so the steady state delivered is a fixed point of the existing code's loop.

## The final time step: dt = 25 yr (one diffuser sub-step) removes the splitting error

From the dt = 500 yr fixed point of `test150_dep0`, 100 kyr more at dt = 100, 25, and 5 yr
(`run_lem.py ... --start-from runs/test150_dep0/z.npy --schedule 1e5:$dt:lemdemo`), then
`verify_dem.py`; check 0 (residual of the equation over core cells) and check 1 (no-donor cells):

    dt 500: |R/U|: median 1.610e-02, 90th percentile 5.732e-01, 99th 2.305e+00;  -D lap/U quartiles 1.0381 1.2269 1.6692
    dt 100: |R/U|: median 2.053e-03, 90th percentile 9.389e-02, 99th 3.926e-01;  -D lap/U quartiles 0.9957 1.0029 1.0453
    dt  25: |R/U|: median 3.064e-04, 90th percentile 7.332e-04, 99th 1.405e-03;  -D lap/U quartiles 0.9679 0.9762 0.9893
    dt   5: |R/U|: median 3.221e-04, 90th percentile 7.501e-04, 99th 1.456e-03;  -D lap/U quartiles 0.9680 0.9762 0.9894

(the equation predicts `1 - K A^m S^n/U : quartiles 0.9677 0.9754 0.9880` at those cells). dt = 25 yr
is below LinearDiffuser's sub-step (0.15 dx^2 / D = 30 yr at dx = 2 m, D = 0.02 m^2/yr), and
dt = 5 yr is no better. Every run ends on a stretch at dt <= 0.125 dx^2 / D.

## Dead end: lemdemo's flat start without a finder is grid locked; and what the plain equation does

Five 501 x 502 runs from the flat start, no finder, dt = 500 yr, checked at checkpoints (300 to
500 kyr, not yet steady) with `verify_dem.py` and killed:

- K = 4e-5, deposit=0 at 300 kyr: valleys run down the columns and along D8 diagonals between
  planar facets (hillshade looked at). `A >= 10000 n 3390 along rows or columns 0.819 ... S 0.815`,
  `straight runs: ... 99th 44, longest 197; share of channel cells in runs of 10 or more cells 0.443`
  (Mid Bailey Run: 99th 10, longest 35, share 0.077). The millimeter of white noise is diffused away
  in the first steps, and the network then grows headward along grid directions.
- K = 1e-4, deposit=1 at 500 kyr: valleys exist; `A >= 10000 ... slope of z on chi 0.275788 (ratio
  to predicted 10.3652)`, `K A^m S^n / U over the same cells: quartiles 6.5144 9.6055 13.9577`,
  longest straight run 337 cells. **Under the plain equation the channel cells also remove what
  diffusion delivers to them, and sit about ten times steeper than (U/K)^(1/n).**
- K = 4e-5, deposit=1 at 500 kyr: no valleys at all, the parallel sheet again
  (`crest cells 502`, `straight runs: n 500; length [cells] median 250`).

So the start is changed (`make_initial.py`: a self-affine random surface of 2 m standard deviation
on a 0.01 tilt, depressions filled; every number in it is a proposal), and the two equations are
both run.

## Exploratory 1 km runs from the rough start: the choice of equation and of K

`launch_explore.sh` (501 x 502 nodes of 2 m, U = 1e-4, D = 0.02, m = 0.525, n = 1, seed 0, start
`make_initial.py 501 502 2 0`, no finder, dt = 500 yr). Checked at checkpoints 600 to 700 kyr
(not steady) with `verify_dem.py`, then killed and deleted; two hillshades kept here
(`explore_rough_K1e-5_dep0_600kyr_hillshade.png`, `explore_rough_K1e-5_dep1_700kyr_hillshade.png`).
Pasted:

    K 1e-5 deposit=0: relief 61.692 m; S median 0.1757, 99th 0.3600
        A >= 10000 n 2560 slope of z on chi 0.264353 (ratio to predicted 0.9935); K A^m S^n / U quartiles 0.9948 0.9993 1.0009
        A >= 10000 straight runs: 99th 26.54, longest 265; share of channel cells in runs of 10 or more cells 0.466
        hillslope length [cells]: 5th 1, quartiles 7 18 31, 95th 54; share of paths of 5 or fewer steps 0.209
    K 4e-5 deposit=0 (at 200 kyr): relief 16.591 m; S median 0.0851; hillslope length [cells] quartiles 4 10 16
        A >= 10000 straight runs: 99th 29.72, longest 89; share ... 0.361
    K 1e-5 deposit=1: relief 85.428 m (still rising); A >= 1000 n 71027, straight runs median 125.5 cells, share 0.997 (sheets of parallel flow)
        A >= 100000 n 253 slope of z on chi ratio to predicted 8.0219; K A^m S^n / U quartiles 3.8962 8.5489 12.9656
    K 4e-5 deposit=1: A >= 100000 ratio to predicted 17.1070; straight runs longest 212, share 0.894
    K 1e-4 deposit=1: A >= 100000 ratio to predicted 12.8032; straight runs longest 308, share 0.627; hillslope length quartiles 1 6 12

What this decides (each a proposal for Andy):

- **The rough start works**: the deposit=0 networks are irregular and dendritic. They are still
  straighter than Mid Bailey Run (share of channel cells in straight runs of 10 or more cells
  0.36 to 0.47 against 0.08 at A >= 1e4), which is D8 on smooth ground.
- **The plain equation, on this grid with D8, is a poor control.** Part of the block drains as
  sheets of parallel flow down the columns, the channels that do form are 8 to 17 times steeper than
  (U/K)^(1/n) because they must also remove what diffusion delivers, and that factor depends on the
  cell size. It is run anyway, because the brief asks for it (`uniform_plain`), and reported as it
  comes out.
- **The control to use is the deposit=0 run** (`uniform_dep0`): lemdemo's own equation,
  min(D del^2 z, 0). Channels sit on U/K; convex ground obeys the plain equation exactly.
- K = 1e-5 (l_c = 53.2 m) rather than 4e-5: hillslopes a median 18 cells long against 10, relief
  about 60 m against 17 m, slopes mostly under 0.36.
- Second case: D x 4 (0.08 m^2/yr, l_c = 213 m), deposit=0, same seed and start (`uniform_dep0_D4`).
  D / 4 was not chosen: U/D would be 0.02 1/m and the hillslopes steeper than 0.6.
- Grid 601 x 602 nodes = 600 x 600 cells of 2 m, 1.2 km on a side (divides into 10 m and 30 m blocks).

wrote runs/initial_601x602_seed0.npy: 601 x 602 nodes of 2 m, seed 0, HURST 0.5, random field std 2 m, TILT 0.01; before filling: range 0.010 to 21.133 m; filled (raised) nodes 106672 of 359400 core nodes, largest raise 2.355 m; after: range 0.936 to 21.133 m
## Scope messages from the coordinator (while the uniform runs were going)

1. One landscape only (`uniform_dep0`); stop the other two; layered runs not to start.
2. Countermand of the stopping: all three uniform runs go to completion; `uniform_dep0` is finished,
   exported, verified, and reported FIRST; the layered runs stay held; no additional runs.

Neither run was stopped (the countermand arrived with the first message). Layered cases (a), (b),
(c): **NOT RUN (held)**. `run_layered.py`, `verify_layered.py`, `postprocess_layered.sh`, and the
small-grid test `runs/test150_layered_c` are kept; the command that would start a case is in the
header of `run_layered.py`.

## uniform_dep0 at 1.8 Myr: not steady, the divides are migrating; first stretch lengthened

History at dt = 500 yr (step, mean z, max z, 99th percentile and median of |dz/dt|/U; inline read of
`runs/uniform_dep0/history.csv`):

    1000 25.07005 58.426472 0.3378558 0.02117805
    1800 24.681081 61.296493 0.1701313 0.008371169
    2600 24.615386 59.94352 0.2050949 0.008532917
    3400 24.452588 59.803064 0.1759298 0.007757292

The 99th percentile has sat near 0.17 U since 0.9 Myr. Difference of the checkpoints at 1.7 and
1.8 Myr: `dz over 100 kyr / (U*100kyr): mean -3.402e-03 median|.| 7.430e-03 p99|.| 1.708e-01 max|.| 6.694e-01`.
The map (`uniform_dep0_dz_1.7to1.8Myr.png`) is paired lobes of rise and fall on either side of
divides: neighboring basins still trading area. The channels and hillslopes away from those divides
are steady. The run was stopped at its checkpoint and resumed with the first stretch extended from
2.5 to 8 Myr (`resume_dep0_long.sh`); nothing else changed.

3. (later) Layered runs un-held: to start from `uniform_dep0` once it is steady, exported, verified,
   and reported here, in the order (a), (b), (c). The other two uniform runs keep going.

## uniform_plain finished its schedule (4.1 Myr): one ramp of parallel flow, no valleys, not steady

`./postprocess.sh runs/uniform_plain` (outputs in `runs/uniform_plain/steady_state.txt`, `verify.txt`,
`export.txt`; wall `3081 s` from the log). Pasted:

    last 100 steps (t 4097525 to 4100000 yr, dt [25.0] yr):
      max over core nodes of |dz/dt|/U:  largest of the steps 1.285e-01, median of the steps 1.236e-01
      median over core nodes:            largest of the steps 7.686e-03, median of the steps 7.664e-03
    relief 330.473 m; mean elevation of core cells 140.766 m;  S over core cells: median 0.2430 ... max 0.4521
    crest cells (no donors) n 606;  -D lap/U : quartiles 0.9027 0.9117 0.9258
    A >= 1000 n 210000 along rows or columns 1.000 ... S 1.000;  straight runs: n 600; length [cells] median 350 ... longest 461
    A >= 10000: 0 cells

The valleys that the rough start seeded were filled: every column of cells drains straight to the
south edge, the largest drainage area is under 3000 m^2, and the top of the ramp is still rising
(max z 324.97 m at 3.675 Myr, 330.47 m at 4.1 Myr). With D8 the plain equation at these parameters
has this one-dimensional surface as its attractor on a 1.2 km block. It is kept as the record of
that, not as a control. Resume or extend: `launch_uniform.sh` line for `uniform_plain` with
`--resume 1` and a longer `--schedule`.

## uniform_dep0 at 6.4 Myr: steady but for a few divides

History at dt = 500 yr (step, mean z, max z, max, 99th percentile, median of |dz/dt|/U):

    9800 24.316817 62.327865 0.3160064 0.02186224 0.0009023293
    11400 24.308969 62.644234 0.2513678 0.03984032 0.001015012
    12600 24.267937 62.867705 0.6078621 0.02069045 0.0008819325

Checkpoints at 6.3 and 6.4 Myr: `dz over 100 kyr / (U*100kyr): mean 6.518e-05 median|.| 8.330e-04 p90 4.629e-03 p99|.| 1.999e-02 max|.| 1.220e-01; share of cells with |.|>0.01: 0.032`.
Map: `uniform_dep0_dz_6.3to6.4Myr.png`: about a dozen spots, each on a divide or a low saddle; the
rest of the block is within 0.005 U. The 99th percentile fell from 0.17 (1.8 Myr) to 0.02 to 0.04
and has sat there since 4.5 Myr: the last divides move slowly. The run goes on to 8 Myr as
scheduled, then the small-dt stretches. The finished run carries `dzdt_over_U_2m.tif` (the mean
rate of change of every cell over the last stretch) so that those spots can be masked.

## RESULT: `runs/uniform_dep0` finished, exported, verified

Schedule `8e6:500:none, 8.1e6:100:lemdemo, 8.2e6:25:lemdemo`; 21000 steps; wall 5464 s
(`done: ... t = 8200000 yr  21000 steps  wall 5464 s`, three runs sharing the machine).
`./postprocess.sh runs/uniform_dep0` wrote `steady_state.txt`, `export.txt`, `verify.txt` there;
everything below is pasted from those files or from `dzdt_summary.txt`.

Steady state (`steady_state.py`, last 100 steps, dt = 25 yr; statistics over the 359400 core nodes):

    steps with pits: 0
    max over core nodes of |dz/dt|/U:  largest of the steps 2.677e-01, median of the steps 5.826e-02
    99th percentile over core nodes:   largest of the steps 8.557e-03, median of the steps 8.399e-03
    median over core nodes:            largest of the steps 2.757e-04, median of the steps 2.724e-04
    mean elevation: 24.243615 m at the first of them, 24.243531 m at the last (... d(mean z)/dt = -3.394e-04 U)
    t 2100500 yr mean z 24.3927 m max z 60.2867 m
    t 4200500 yr mean z 24.3214 m max z 61.8777 m
    t 6300000 yr mean z 24.2679 m max z 62.8677 m
    t 8200000 yr mean z 24.2435 m max z 63.3230 m

Over the last 100 kyr (`dzdt_over_U.npy`): `mean -5.695e-04; |.|: median 4.530e-04, 90th percentile
1.392e-03, 99th 7.993e-03, max 9.448e-02; share of cells with |.| > 0.01: 0.0074`. The cells
above 0.01 U are a few spots on divides that are still moving (`dzdt_over_U.png`,
`dzdt_over_U_2m.tif`).

Checks from the DEM alone (`verify_dem.py`):

    relief 63.323 m; pits 0; S over core cells: median 0.1731, 90th percentile 0.2728, 99th 0.3582, max 0.5838
    CHECK 0 residual R/U over 359400 core cells: mean -1.303e-04; |R/U|: median 2.707e-04, 90th percentile 1.135e-03, 99th 9.441e-03, max 2.072e-01
    CHECK 1 crest cells (no donors) n 15704: -D lap/U quartiles 0.9680 0.9781 0.9879; 1 - K A^m S^n/U quartiles 0.9679 0.9780 0.9874; their ratio quartiles 1.0000 1.0002 1.0005
            summit cells n 22: -D lap/U quartiles 0.9990 0.9994 0.9998; lap median -4.997170e-03 against -U/D = -5.000000e-03
    CHECK 2 A >= 10000 n 3614 slope of z on chi 0.266046 (ratio to predicted 0.9999), intercept 0.001 m, RMS 0.004 m; K A^m S^n / U quartiles 0.9999 1.0000 1.0001
            A >= 100000 n 1494 slope 0.266065 (ratio 1.0000), RMS 0.001 m
    CHECK 3 predicted l_c = 53.2145 m; A_x = 230.15 m^2 (a = 115.07 m); L_c = 40.762 m
            first cell with incision term >= U/2 (15356 of 15704 paths): its A quartiles 2518.0 15672.0 109495.0; A of the cell above it 40.0 92.0 148.0; path length from the crest [m] 23.8 50.9 79.2
            bin with the greatest median S centered on A = 711.3 m^2 (S = 0.2826)
    CHECK 4 A >= 10000 n 3614 along rows or columns 0.632, diagonal 0.368; straight runs 99th 23, longest 64; share of channel cells in runs of 10 or more cells 0.349
            A >= 100000 n 1494: 0.543 / 0.457; 99th 23.77, longest 34; share 0.362
    CHECK 5 hillslope length [cells]: 5th 1, quartiles 9 20 32, 95th 54; share of paths of 5 or fewer steps 0.168; [m] quartiles 22.6 50.5 79.3
            cells with ratio >= 1: 14337 of 359400 core cells; first-crossing cells 904
    Landlab's drainage_area differs from this script's A on 0 of 359400 core cells

What the cross-over looks like here (a reading of check 3, for whoever runs chi_D on it): the
incision term reaches only about a third of U on the hillslopes (median 0.36 U in the bin
169 to 300 m^2) and then jumps to U at the first channel cell, where the drainage area jumps from
about 100 m^2 to thousands. The channels are one cell wide and V-shaped; there are no concave
hollows, because the diffusion term is cut off where the surface is concave.

## Layered runs started (09:23), from `runs/uniform_dep0`

`launch_layered.sh`: cases a, b, c; H = 15 m (relief 63.3 m: 4.2 layers); contrasts of 3; 600 kyr at
dt = 25 yr (24000 steps each); snapshots at 375, 450, 525, 600 kyr; E window 500 yr.

## uniform_dep0_D4 finished its schedule at 2.7 Myr: checks hold, divides still moving; extended

`./postprocess.sh runs/uniform_dep0_D4` at 2.7 Myr (copies kept as `at2.7Myr_steady_state.txt`,
`at2.7Myr_verify.txt` in the run directory; wall 5621 s). Pasted:

    last 100 steps (dt 6.25 yr): max |dz/dt|/U median of the steps 2.369e-01; 99th percentile 4.475e-02; median 1.512e-03
    relief 48.006 m; S over core cells: median 0.0853, 90th percentile 0.1354, 99th 0.1804, max 0.4039
    CHECK 0 |R/U|: median 1.519e-03, 90th percentile 9.464e-03, 99th 4.885e-02, max 2.357e-01
    crest cells n 8451: -D lap/U quartiles 0.9832 0.9896 0.9967; ratio to 1 - K A^m S^n/U quartiles 0.9992 1.0002 1.0016
    A >= 10000 n 2423 slope of z on chi 0.265958 (ratio to predicted 0.9996), RMS 0.043 m
    hillslope length [cells]: 5th 2, quartiles 16 38 62, 95th 101; [m] quartiles 39.6 94.7 149.9
    A >= 10000 straight runs: 99th 27, longest 46; share of channel cells in runs of 10 or more cells 0.399

As `uniform_dep0` at the same age, it is not yet steady. Resumed with `resume_D4_long.sh`: to
5 Myr at dt = 500 yr, then 50 kyr at 100 yr, 25 kyr at 25 yr, 25 kyr at 6.25 yr. (5 Myr and not
8 Myr only for the wall time: each 500 yr step has 67 diffuser sub-steps at this D.)

## Layered verification: a floor on E for the ratios

First snapshot of case (a) (375 kyr): in layer 0 (weak, above a resistant layer) the channel
steepness over its prediction from local E came out at a median 1.52 over 592 cells. An inline
check of those cells printed `z pct [37.5 37.5 37.5] S pct [3.9e-14 6.4e-14 9.8e-14]` and
`E/U pct [9.1e-13 ...]`: the channels have cut down to the contact (z = 37.5 m at that time) and
lie flat on it; both sides of the ratio are rounding. `verify_layered.py` now takes ratios only
where E >= 0.01 U (a stated choice of the script) and counts the cells left out.

## RESULT: layered case (a), K alternating K_base and K_base/3, D uniform (`runs/layered_a`)

24000 steps of 25 yr, wall 4161 s. Snapshots `snap_375000yr`, `snap_450000yr`, `snap_525000yr`,
`snap_600000yr`, each exported (`export.txt`) and verified (`verify_layered.txt`, `by_layer.csv`,
`balance_ratio.tif`, `crossover_cells.tif`, figures) by `./postprocess_layered.sh runs/layered_a`.
From the run log:

    SNAPSHOT t 375000 yr: mean z 32.240 m, max z 69.333 m; E/U over core nodes: median 0.7372, 5th-95th percentile 0.0037 to 1.9680
    SNAPSHOT t 450000 yr: mean z 33.388 m, max z 70.684 m; E/U over core nodes: median 0.7428, 5th-95th percentile 0.0032 to 2.0783
    SNAPSHOT t 525000 yr: mean z 34.439 m, max z 70.915 m; E/U over core nodes: median 0.7701, 5th-95th percentile 0.0039 to 2.1637
    SNAPSHOT t 600000 yr: mean z 35.103 m, max z 71.560 m; E/U over core nodes: median 0.8891, 5th-95th percentile 0.0107 to 2.2905

By layer (`runs/layered_a/by_layer_all_snapshots.csv`, columns t, layer, K, n cells, E/U median,
quartiles, 5th and 95th percentile, crest -D lap/E median, crest 1 - incision/E median, channel
cells (A >= 1e4, away from contacts, E >= 0.01 U), channel steepness over its prediction from
local E, median):

    t_yr,layer,K,n_cells,E_over_U_median,E_over_U_q25,E_over_U_q75,E_over_U_p05,E_over_U_p95,crest_minusDlap_over_E_median,crest_1_minus_incision_over_E_median,n_channel_away_A1e4,channel_steepness_over_predicted_median
    375000,-3,3.33333e-06,12365,0.9599,0.9135,0.9832,0.4939,0.9979,0.992491,0.991607,230,1
    375000,-2,1e-05,75926,0.9799,0.7318,1.2660,0.1774,2.2580,0.950849,0.955189,773,0.994062
    375000,-1,3.33333e-06,91458,0.9770,0.6062,1.4353,0.0675,3.2347,0.997791,0.995105,252,1.00712
    375000,0,1e-05,163615,0.2532,0.0652,0.6265,0.0005,1.2627,0.959402,0.961604,0,
    375000,1,3.33333e-06,15627,1.2463,1.0331,1.3883,0.8559,1.6747,0.996946,0.995196,0,
    375000,2,1e-05,409,0.7492,0.7350,0.7629,0.7238,0.7749,0.992297,0.991524,0,
    450000,-3,3.33333e-06,34539,0.9253,0.8088,0.9703,0.2691,0.9967,0.98928,0.989048,569,1.00003
    450000,-2,1e-05,112931,0.8623,0.4448,1.1085,0.0450,2.2204,0.946178,0.950077,311,0.955768
    450000,-1,3.33333e-06,90281,1.0943,0.7018,1.5070,0.1260,3.3317,0.998899,0.995749,155,0.508485
    450000,0,1e-05,118409,0.2100,0.0399,0.5162,0.0001,1.1121,0.961132,0.963298,0,
    450000,1,3.33333e-06,3240,1.0531,0.9910,1.2029,0.9468,1.4891,0.99694,0.996556,0,
    525000,-4,1e-05,13641,1.0271,1.0081,1.0872,0.9971,1.5405,0.969858,0.970817,291,0.999998
    525000,-3,3.33333e-06,53406,0.9221,0.6758,1.0471,0.1578,1.8477,0.990404,0.989583,600,1.00018
    525000,-2,1e-05,143887,0.7359,0.3190,1.0730,0.0103,1.9429,0.944668,0.948141,64,0.88149
    525000,-1,3.33333e-06,74501,1.1903,0.7905,1.6625,0.0842,3.6800,0.997692,0.995542,195,0.421358
    525000,0,1e-05,73385,0.1545,0.0326,0.3380,0.0001,0.7997,0.972124,0.974362,0,
    525000,1,3.33333e-06,580,0.9591,0.9475,0.9671,0.9316,0.9725,0.996102,0.996349,0,
    600000,-4,1e-05,41776,1.0457,1.0124,1.1903,0.9975,2.0124,0.962421,0.963539,948,0.999989
    600000,-3,3.33333e-06,68427,0.9909,0.7635,1.3158,0.0819,2.9976,0.993111,0.991635,437,1.00085
    600000,-2,1e-05,156317,0.6499,0.2287,0.9724,0.0035,1.6549,0.953404,0.955974,65,0.915778
    600000,-1,3.33333e-06,64316,1.1868,0.6759,1.5418,0.0735,3.2083,0.998097,0.995799,79,0.337861
    600000,0,1e-05,28564,0.1318,0.0492,0.2642,0.0009,0.5791,0.975903,0.977789,0,

Residual of the equation with the measured E, (E - K A^m S^n + diffusion term)/U, at 600 kyr:
      all core cells       n  359400  median +1.270e-04  |.|: median 1.416e-03, 90th 1.012e-02, 99th 1.079e-01
      away from contacts   n  270796  median +2.370e-04  |.|: median 1.376e-03, 90th 8.431e-03, 99th 6.328e-02

- Erosion is far from uniform: by layer the median E/U runs from 0.13 to 1.25, and within a layer
  the 5th to 95th percentile spans more than a factor of 10.
- Crest Laplacian against the local rate holds: the median of -D lap/E matches the median of
  1 - K A^m S^n/E to 0.005 or better in every layer and snapshot.
- Channel steepness against local E/K holds in some layers (1.000) and not in others (0.34 to
  0.96). Where it fails the channel cells are convex (knickzones on the resistant layer) and the
  diffusion term is also eroding them; the full equation still closes (residual above).
- The weak layer above a resistant one has channels lying flat on the contact (E at rounding).
- The mean elevation is still climbing (32.2 to 35.1 m over the four snapshots): two layer pairs
  are not enough for the surface to settle into a repeating cycle.

## RESULT: layered case (b), D alternating D_base and 3 D_base, K uniform (`runs/layered_b`)

24000 steps of 25 yr; `./postprocess_layered.sh runs/layered_b`. From the run log:

    SNAPSHOT t 375000 yr: mean z 22.340 m, max z 52.626 m; E/U over core nodes: median 0.9524, 5th-95th percentile 0.4214 to 1.9226
    SNAPSHOT t 450000 yr: mean z 22.294 m, max z 56.494 m; E/U over core nodes: median 0.9744, 5th-95th percentile 0.4583 to 1.9810
    SNAPSHOT t 525000 yr: mean z 22.244 m, max z 49.935 m; E/U over core nodes: median 0.9596, 5th-95th percentile 0.4345 to 1.8740
    SNAPSHOT t 600000 yr: mean z 22.441 m, max z 49.797 m; E/U over core nodes: median 0.9472, 5th-95th percentile 0.4288 to 1.6604
    done: /home/awickert/dataanalysis/r.fluvial/dev/synthetic_landlab/runs/layered_b  t = 600000 yr  24000 steps  wall 4863 s

By layer (`runs/layered_b/by_layer_all_snapshots.csv`; columns t, layer, K, D, E/U median, quartiles, 5th, 95th, crest -D lap/E median, crest 1 - incision/E median, channel cells (A >= 1e4, away from contacts, E >= 0.01 U), channel steepness over its prediction from local E (median), channel 1 + diffusion term/E (median)):

    t_yr,layer,K,D,E_over_U_median,E_over_U_q25,E_over_U_q75,E_over_U_p05,E_over_U_p95,crest_minusDlap_over_E_median,crest_1_minus_incision_over_E_median,n_channel_away_A1e4,channel_steepness_over_predicted_median,channel_1_plus_diffusion_over_E_median
    375000,-3,1e-05,0.06,0.9799,0.9317,1.0024,0.7850,1.0929,1.00593,0.985522,796,0.99998,1
    375000,-2,1e-05,0.02,1.0064,0.9335,1.2223,0.6620,2.2256,0.98892,0.975648,1447,0.999991,1
    375000,-1,1e-05,0.06,0.8056,0.5738,0.9488,0.3664,1.1186,0.996259,0.988859,408,1.0002,1
    375000,0,1e-05,0.02,1.3626,1.0183,1.9374,0.7049,3.0553,0.995337,0.988506,0,,
    375000,1,1e-05,0.06,0.1879,0.1671,0.2092,0.1404,0.2264,0.981526,0.99739,0,,
    450000,-3,1e-05,0.06,0.9881,0.9403,1.0109,0.7889,1.1056,0.997934,0.983528,1808,0.999993,1
    450000,-2,1e-05,0.02,1.0403,0.9346,1.4208,0.6377,2.4414,0.993026,0.98145,988,0.999947,1
    450000,-1,1e-05,0.06,0.7381,0.5342,0.9006,0.3466,1.1080,0.995584,0.990717,1,,
    450000,0,1e-05,0.02,2.0753,1.6756,2.5559,1.0499,3.4807,1.00028,0.99079,0,,
    525000,-4,1e-05,0.02,0.9924,0.9257,1.0148,0.5081,1.2319,0.990405,0.97778,582,1.00002,1
    525000,-3,1e-05,0.06,0.9375,0.7570,1.0018,0.4889,1.1481,0.995736,0.982931,1534,0.999985,1
    525000,-2,1e-05,0.02,1.1248,0.9690,1.6162,0.6915,2.6042,0.994313,0.98505,431,1.00005,1
    525000,-1,1e-05,0.06,0.6423,0.4427,0.8302,0.2965,0.9855,0.994206,0.99332,0,,
    600000,-4,1e-05,0.02,0.9886,0.9273,1.0118,0.6998,1.1606,0.985801,0.972239,1608,0.999997,1
    600000,-3,1e-05,0.06,0.8844,0.6712,0.9881,0.4206,1.1564,0.995147,0.986181,1080,1.00004,1
    600000,-2,1e-05,0.02,1.1816,0.9528,1.6950,0.7068,2.6486,0.994652,0.986583,20,0.997987,1
    600000,-1,1e-05,0.06,0.4556,0.3658,0.5390,0.2640,0.7209,0.992313,0.994382,0,,

Residual (E - K A^m S^n + diffusion term)/U at 600 kyr:
      all core cells       n  359400  median +2.133e-04  |.|: median 5.806e-03, 90th 8.716e-02, 99th 3.373e+00
      away from contacts   n  300995  median +2.033e-04  |.|: median 3.931e-03, 90th 4.735e-02, 99th 1.605e-01

## RESULT: layered case (c), resistant K (K_base/3) with D_base, weak K with 3 D_base (`runs/layered_c`)

24000 steps of 25 yr; `./postprocess_layered.sh runs/layered_c`. From the run log:

    SNAPSHOT t 375000 yr: mean z 27.182 m, max z 59.678 m; E/U over core nodes: median 0.6424, 5th-95th percentile 0.0111 to 2.8480
    SNAPSHOT t 450000 yr: mean z 27.575 m, max z 52.490 m; E/U over core nodes: median 0.6171, 5th-95th percentile 0.0216 to 2.8417
    SNAPSHOT t 525000 yr: mean z 27.987 m, max z 55.216 m; E/U over core nodes: median 0.6337, 5th-95th percentile 0.0229 to 2.9539
    SNAPSHOT t 600000 yr: mean z 28.035 m, max z 60.611 m; E/U over core nodes: median 0.8747, 5th-95th percentile 0.0091 to 3.0342
    done: /home/awickert/dataanalysis/r.fluvial/dev/synthetic_landlab/runs/layered_c  t = 600000 yr  24000 steps  wall 4859 s

By layer (`runs/layered_c/by_layer_all_snapshots.csv`; columns t, layer, K, D, E/U median, quartiles, 5th, 95th, crest -D lap/E median, crest 1 - incision/E median, channel cells (A >= 1e4, away from contacts, E >= 0.01 U), channel steepness over its prediction from local E (median), channel 1 + diffusion term/E (median)):

    t_yr,layer,K,D,E_over_U_median,E_over_U_q25,E_over_U_q75,E_over_U_p05,E_over_U_p95,crest_minusDlap_over_E_median,crest_1_minus_incision_over_E_median,n_channel_away_A1e4,channel_steepness_over_predicted_median,channel_1_plus_diffusion_over_E_median
    375000,-3,3.33333e-06,0.02,0.9499,0.8133,0.9948,0.2563,1.1305,0.997071,0.992129,194,1,1
    375000,-2,1e-05,0.06,0.8654,0.5361,1.1761,0.2062,1.7776,0.99503,0.974785,1056,0.99929,1
    375000,-1,3.33333e-06,0.02,1.6683,0.7772,2.7863,0.1307,6.5010,1.00382,0.99663,108,0.411342,0.403675
    375000,0,1e-05,0.06,0.1977,0.0659,0.4452,0.0008,1.1045,0.994916,0.982842,0,,
    375000,1,3.33333e-06,0.02,2.6389,2.2268,3.1301,1.9463,3.7374,1.00399,0.996668,0,,
    450000,-3,3.33333e-06,0.02,0.9189,0.8048,0.9782,0.2082,1.0147,0.995549,0.989596,557,1.00003,1
    450000,-2,1e-05,0.06,0.6495,0.3514,1.0666,0.0517,1.7938,0.994288,0.974615,745,0.988098,1
    450000,-1,3.33333e-06,0.02,1.8907,0.9570,3.0682,0.2130,7.3438,1.00446,0.996146,125,0.395156,0.366872
    450000,0,1e-05,0.06,0.1377,0.0649,0.2842,0.0007,0.5777,0.995809,0.987816,0,,
    525000,-4,1e-05,0.06,1.0124,0.9914,1.0810,0.8757,1.4422,1.01489,0.982098,439,0.999991,1
    525000,-3,3.33333e-06,0.02,1.0061,0.6168,2.0724,0.1153,4.1576,1.00102,0.99239,544,1.00041,1
    525000,-2,1e-05,0.06,0.5005,0.2125,0.8640,0.0109,1.5712,0.994978,0.974179,398,0.980201,1
    525000,-1,3.33333e-06,0.02,1.7714,0.8554,2.8832,0.2112,5.3944,1.00539,0.997501,0,,
    525000,0,1e-05,0.06,0.1169,0.0721,0.1627,0.0175,0.2870,0.994381,0.990452,0,,
    600000,-4,1e-05,0.06,1.0329,1.0014,1.1442,0.9452,1.8155,1.00903,0.978516,1164,0.999958,1
    600000,-3,3.33333e-06,0.02,1.7422,0.9183,2.7994,0.0764,6.5410,1.0031,0.99519,250,1.00294,1
    600000,-2,1e-05,0.06,0.3427,0.1303,0.7205,0.0017,1.4540,0.99487,0.976617,22,0.959351,1
    600000,-1,3.33333e-06,0.02,1.7101,0.9167,2.6049,0.2812,3.9314,1.00614,0.996841,0,,
    600000,0,1e-05,0.06,0.2129,0.1970,0.2202,0.1598,0.2251,0.993957,0.993369,0,,

Residual (E - K A^m S^n + diffusion term)/U at 600 kyr:
      all core cells       n  359400  median +8.677e-05  |.|: median 6.114e-03, 90th 1.445e-01, 99th 2.198e+00
      away from contacts   n  303245  median +1.542e-04  |.|: median 4.976e-03, 90th 7.430e-02, 99th 3.133e-01

Reading across the three cases:

- (b), D only: the channels do not feel it (steepness over prediction 1.000 in every layer with
  channel cells); erosion varies by layer on the hillslopes (median E/U 0.19 to 2.08). Crest
  -D lap/E is 0.98 to 1.01 against 0.97 to 0.99 from 1 - incision/E: within 2 %, not the 0.5 % of
  case (a).
- (c), both: the widest spread of erosion rate (median E/U by layer 0.12 to 2.64; 95th percentile
  to 7.3 U). Channel steepness against local E/K is 1.00 in most layers and 0.40 in the resistant
  layer's knickzones, where 1 + diffusion term/E is also 0.37 to 0.40: the channel cells there are
  convex and diffusion is eroding them, so the full equation closes and the stream-power term
  alone does not.
- The residual with the measured E is larger in (b) and (c) (median 4e-3 to 5e-3 U away from
  contacts, 99th percentile 0.16 to 0.31 U) than in (a) (1.3e-3, 0.08): the 3 D_base layers are
  stepped at three diffuser sub-steps per step, and E is a 500 yr mean.

## RESULT: `runs/uniform_dep0_D4` (D = 0.08 m^2/yr, l_c = 212.9 m), extended to 5.1 Myr

`./postprocess.sh runs/uniform_dep0_D4`; 26100 steps; wall 10790 s. Pasted from `steady_state.txt`,
`verify.txt`, `dzdt_summary.txt` in the run directory:

    last 100 steps (dt 6.25 yr): max |dz/dt|/U largest of the steps 4.570e-02, median 4.446e-02; 99th percentile 4.284e-03; median 8.135e-04
    d(mean z)/dt = -1.454e-04 U; steps with pits: 0
    last 25 kyr: |dz/dt|/U median 9.396e-04, 90th percentile 2.264e-03, 99th 4.435e-03, max 3.136e-02; share of cells above 0.01: 0.0011
    relief 52.379 m; S over core cells: median 0.0855, 90th percentile 0.1350, 99th 0.1796, max 0.4005
    CHECK 0 |R/U|: median 8.143e-04, 90th percentile 2.181e-03, 99th 4.552e-03, max 1.250e-01
    CHECK 1 crest cells n 8423: -D lap/U quartiles 0.9837 0.9892 0.9958; 1 - K A^m S^n/U quartiles 0.9837 0.9892 0.9952; ratio 0.9995 1.0001 1.0011
            summits: lap median -1.250197e-03 against -U/D = -1.250000e-03
    CHECK 2 A >= 10000 n 2446 slope of z on chi 0.265917 (ratio to predicted 0.9994), RMS 0.005 m; K A^m S^n / U quartiles 0.9995 1.0000 1.0002
            (A >= 1000: ratio 0.8897, RMS 2.444 m: at this D cells of 1000 m^2 are still hillslope; A_x = 571.22 m^2)
    CHECK 3 predicted l_c = 212.8580 m; A_x = 571.22 m^2 (a = 285.61 m); L_c = 80.158 m
    CHECK 4 A >= 10000: along rows or columns 0.585, diagonal 0.415; straight runs 99th 27, longest 46; share in runs of 10 or more cells 0.396
    CHECK 5 hillslope length [cells]: 5th 2, quartiles 16 37 60, 95th 102; [m] quartiles 40.9 97.3 148.5; first-crossing cells 178
    Landlab's drainage_area differs from this script's A on 0 of 359400 core cells

Steadier than at 2.7 Myr (99th percentile of |dz/dt|/U 4.3e-3 against 4.5e-2).

## Final state of this directory

- `runs/uniform_dep0`: the control. Finished, verified.
- `runs/uniform_dep0_D4`: the second l_c. Finished, verified.
- `runs/uniform_plain`: the plain equation. Ran its schedule; a ramp of parallel flow, not steady,
  not a control.
- `runs/layered_a`, `layered_b`, `layered_c`: finished, four snapshots each, verified.
- `runs/test150_*`: the small tests referred to above (kept; a few MB).
- Not done: 1 m cells; a domain above 1.2 km; a plain-equation surface with valleys; LithoLayers.
- Nothing was added to git, and nothing outside `dev/synthetic_landlab/` was written in the
  repository. The Landlab venv is in the session scratchpad and will not outlive it; `pip install
  landlab==2.11.0` in any venv reproduces it.

