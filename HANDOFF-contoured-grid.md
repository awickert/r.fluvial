# Handoff: the landscape-contoured grid

Written 21 November 2026 by the Claude session that had been working in
`~/Dropbox/Courses/Geomorphology/2026` (session `bc1f22d3`), for a new session
started here. Read this first, then verify what it says about files and git
against the repository before acting on it.

## What Andy asked for, in his words

- "Coordinates following the landscape have been part of my broader plan for
  a long time. Let's address them and then see if we can pull a
  simplification into the model."
- "Computational idea: 1 grid: the convergent drainage network. We can run
  solutions on this in O(N) time as a 1D problem. Second grid: the lines of
  steepest descent down hillsides to the river, and then up the next hill.
  These can all be solved in parallel. Not yet considering what to do with
  the ridgelines / where steepest descent becomes the ridgeline. I believe
  that ideally, the ridgeline should be gentlest descent."
- On the structure proposed back to him: "Fantastic. this works well, and is
  complete so long as the lines are truly steepest descent."
- "Let's not constrain ourselves to a rectangular grid."
- "Let's build a more generalized topology. No thoughts yet about the
  specific model grid, about the stream-power law: nothing. Just about the
  structure."
- "building the landscape-contoured grid seems a good first task."
- On the first figure of it: "Start all channels at an appropriate transition
  that is not arbitrary: your curvature = 0 transition along flow paths."
- On Trout Creek: "I believe that you primarily are finding the drainage
  pathways, though your purple lines are looking good. Shall I return to
  rivernetworkx in a new section and/or could you tell me where the
  valley-head finder is located so I may return to it?"
- Parked by him, do not raise: "Let's save my 'valley/terrace domains' for
  later."

## The next action

**Give the grid a network that starts at the valley heads.** On Trout Creek
the network starts at channel heads, and the lines above them run down the
unchanneled valleys: they are drainage pathways, not hillslope lines. His
valley-head work is in `dev/divide_heads/` here (`README.md`,
`NOTE_two_locations.md` of 3 July 2026, `probe_valley_head.py`); its README
says the curvature valley-head detector is the next build. This project's own
memory holds that history; I do not.

After that, in the order I would take them: widths along the lines (below);
the 1 m lidar; the 5008 stalled lines.

## What exists (local commits on master, NOT pushed)

Six commits of work, listed here, and after them the commits that hold this
note:

    cba68f9 rivernetworkx.contoured: the landscape-contoured grid, a network and its lines of steepest descent
    ca3dbd1 contoured.trace: a line follows the floor of a hollow instead of stopping on it
    f902a47 contoured.RasterSurface: cells cut along their lower diagonal, so a diagonal valley has no sill
    42b84e7 README and CHANGELOG: rivernetworkx.contoured, the landscape-contoured grid
    b66d204 contoured: a raster's gradient is its own triangles'; a line looks round it before it is called stalled
    faba3a7 dev: the landscape-contoured grid on Trout Creek's 5 m lidar DEM

Pushing is Andy's, on his word in the message that asks for it.
`r.fluvial.channelheads/r.fluvial.channelheads.py` shows as modified with no
content change; it was so before this work and I did not touch it.
`python3 -m pytest -q tests` prints `72 passed`.

**`rivernetworkx/contoured.py`** (tests: `tests/test_contoured.py`, 14):

- Surfaces: anything with `elevation(x, y)` and `gradient(x, y)`.
  `AnalyticSurface`, `RasterSurface` (each cell two triangles, cut along its
  lower diagonal; elevation and gradient both of those triangles),
  `TriangulatedSurface` (Delaunay of scattered points; needs SciPy).
- `NetworkIndex(G)`: every vertex of a `core.build_graph` network. A
  segment's vertices run from its upstream node's point down the edge; a
  junction is the first vertex of the segment below it and is counted once.
  `nearest` measures to the channel's straight pieces, not its vertices.
- `trace(surface, network, x, y, step, reach=None, divide=None)`: midpoint
  steps down -grad z. Where a step does not go lower: the direction between
  the descents either side of the crease, then the lowest of 32 points round
  the line, each with the step halved up to `shorter=6` times. Every seed
  returns a `SlopeLine` with `status` arrived / stalled / left / unfinished;
  an arrived line's last point is on the channel and `foot` is (segment cat,
  index along it); `bank` is +1 from the channel's left looking downstream.
  `width` is a slot that nothing fills yet.
- `seeds_beside(x, y, offset)`: two seeds either side of each divide vertex.
- `ContouredGrid(network, lines)`: `lines_at`, `mates`, and `as_tree`, which
  returns every point of both grids with the point it passes to, in an order
  in which each comes before that point. Lines are not joined across a
  divide: no flux crosses it, and joining them would close loops.

Parameters that are my choices and his to change: `reach` defaults to
`step`; `shorter=6`; the 32-point ring.

Not caught by any test: treating two exactly opposite descent directions as a
crease (a mutant of that passes).

**`dev/contoured_trout.py`** and **`dev/contoured_trout/`** (`README.md`,
`summary.txt`, two figures). Reproduce with
`python3 -W ignore dev/contoured_trout.py dev/contoured_trout` (about four
minutes). Its header names every input. Results of the committed run, from
`summary.txt`:

- 5 m DEM, basin 38, 45.29 km^2; 110 of the 311 DrEICH heads are in the
  basin; 219 segments, 14594 network vertices.
- 61404 lines (two beside each of 30702 divide pieces): 56371 arrived, 5008
  stalled (4445 on ground the pit-filling had raised), 12 left, 13
  unfinished. Arrived lengths: median 319 m, 90th percentile 686 m.
- Of 27180 divide pieces whose two lines both arrived, the two feet are on
  different segments for 3561: D8 divides between segment basins are mostly
  not where true slope lines part.
- The tree has 10105481 points, in valid order.
- Stalled lines as the tracer was corrected on this DEM: 36391, 22249, 5008.

## Data on this laptop

- `~/Dropbox/Papers/Completed/TroutCreek_Erosion_Shanti_AGeS2/LongProfiles_5m/`:
  `TroutCreek_DEM_5m.tif`; `chi/TroutCreek_5m_AllBasins.bil` (basin 38);
  `trout5m_channel_extraction_Dsources.csv` (DrEICH heads) and
  `..._Wsources.csv` (Wiener); the LSDTopoTools parameter files.
- `~/grassdata/Whitewater`, mapset PERMANENT: `Whitewater_1m_LiDAR_2008`,
  `Whitewater_3DEP_2021`, `troutcreek_basin`, and 5 m routing rasters. Not
  used yet. The whole catchment at 1 m is about 45 million cells.

## The design, and where it came from

- **The topology** (agreed): grid 1 is the network; grid 2 is lines of true
  steepest descent, each ending on one network vertex. "Down one hill and up
  the next" is two lines with one foot, from opposite banks. A tree with
  strings hanging off it is a tree: eliminate each line onto its foot (in
  parallel), solve the network in one pass, back-substitute (in parallel).
- **His gridding brief**, pasted from an online Claude session about an idea
  of Ciaran Harman's, verbatim:

  > The mesh is a contour-flowline curvilinear discretization of the hillslopes. Contours and steepest-descent lines are orthogonal by construction, since grad h is normal to its own level sets, so the system is orthogonal for free with no off-diagonal metric terms. Parameterizing by arc length makes one metric coefficient unity, leaving two scalars per tube: arc length s and flowtube width w(s). That is all the geometry the operator (1/w) d/ds (w dh/ds) requires. Work in map view with the planform Laplacian; the true 3D surface metric with its sqrt(1 + |grad h|^2) factors is unnecessary and is what makes the problem genuinely differential-geometric.
  >
  > Width is obtained by integrating Gallant and Hutchinson's (2011) ODE along the path, dw/ds = -w times the divergence of the unit flow-direction field, equivalently width growing with plan curvature. This is local to the path, so each tube is built without reference to its neighbors and mesh construction is itself embarrassingly parallel. Seed flowlines on the divide network, integrate downslope, bin arrivals by receiving channel link.
  >
  > Tubes terminate at channel heads. Use Litwin and Harman's exact criterion rather than a threshold extraction, so the delivered sediment flux does not inherit an arbitrary channel-initiation threshold.
  >
  > Because ODE-integrated widths will not tile the landscape exactly, apply one global correction per link: normalize the areas of tubes draining to link i so they sum to that link's contributing area from ordinary flow accumulation.
  >
  > With divides and channel planform both held fixed, the mesh is extracted once from a DEM and never rebuilt, which eliminates remapping entirely.
  >
  > Known degeneracies: isolated peaks and saddles where the flow direction is undefined, w approaching zero at convergence, and robustness of flowline integration on real DEMs with pits, flats, terraces and roads.

  I have read neither Gallant and Hutchinson (2011) nor Litwin and Harman.
- **His 2019 figure of it:**
  `~/Dropbox/Funding/CAREER2019/Overleaf/figures/NetworkGridSchematic.pdf`,
  in the section "Landscape-contoured grids" of `backup.tex` there.
- **Where it began:** the browser landscape-evolution model for his
  Geomorphology course, `~/models/landscape-evolution-demo` (local, no
  remote). The first demo of this grid ran on that model's steady surface;
  the script and figures are in
  `~/Dropbox/Courses/Geomorphology/2026/assignments/notes/L13-lem-speed-contour/coordinates/`,
  with the full record of the discussion in `gridding-brief-from-andy.md`
  there.

## Measured on the way, so as not to re-walk

- **S = U A / (D w) with D8 quantities fails.** On the model's steady
  hillslopes, with the D8 slope, the D8 area, and w = one node spacing, the
  ratio S D w / (U A) has medians 1.89, 1.22, 0.96, 0.73, 0.46, 0.26 at 1, 2,
  3, 4-5, 6-9, 10+ cells. The width has to come from the flow lines
  (`hill_slope_area.py` and `.txt` in that `coordinates/` folder).
- **Diffusion works in two orientations.** At ridgeline nodes of the model,
  -D times the curvature along the fall line and across it: 0.25 and 0.70
  mm/yr where the node is a crest, 0.13 and 0.54 where the divide lies on a
  slope (U = 1 mm/yr). `two_curvatures.txt` in `.../strahler/` there.
- **A second flow routing after erosion** in a raster model breaks
  S A^m = U/K on the streams; the receivers the erosion used are the ones to
  keep for the network.
- **Bilinear raster elevations** make every node of a diagonal valley a pit.
- **A gradient that is not the gradient of the elevation surface** stalls
  most lines on a lidar DEM.

## Overlap to resolve

`rivernetworkx.core` already has `chi`, `strahler_order`, `slope_area`,
`fit_sa_break`, and `colluvial_fluvial_transition`. The landscape model
(`lemdemo`) gained its own Strahler order, chi, link-wise ksn, and a
reach-by-reach slope-area fit (`Landscape.reaches`) on 20 and 21 November,
written without knowing these were here. They have not been compared.

## Guardrails that hold here too

No push, tag, release, version bump, or closed issue without his word in the
current message. This repository is worked on master directly, in granular
local commits. Never open `~/Dropbox/ReviewingPapers`. American spelling; no
em-dashes. Numbers are pasted from commands that were run.
