COMPLETE

## Result
GeoNet (passaH2O/GeoNet, e7e1bdb, default parameters) reports 20 channel heads on the Mid Bailey Run 1 m DEM: out/geonet_heads.csv, converted from GeoOutputs/GIS/mbr/mbr_dem_1m_clip_channelHeads.shp. All 20 lie inside the DEM extent. The network (out/geonet_network.gpkg: 35 reaches, 6444.8 m, 16 junctions) comes from a Python 3 port of Old_Version/pygeonet_network_delineation.py, because the six current scripts write no network.
Data-derived thresholds: Perona-Malik edge threshold 0.576476128101349 (90th percentile of raw-DEM slope); curvature skeleton threshold mean + 1.5*std = -9.426023e-05 + 1.5*0.1109079 = 0.16626758580241585 per m (the 1.5 is hardcoded; this version computes NO quantile-quantile deviation); minimum skeleton-component size admitted to the head search 1253.4628099173553 cells (from the hardcoded 0.3 quantile), which admits 4 of 496 skeleton components. Fixed defaults: flow skeleton threshold 3000 cells, sub-basin threshold 1500, search box 30 cells.
One of the 20 heads sits on the last DEM column with NaN geodesic distance (an edge effect of the stock code); see Step 6.

# GeoNet on Mid Bailey Run 1 m DEM: run log

## Result, part 2 (parameter grid)
24 GeoNet runs on the same DEM are in out/grid/<name>/ with out/grid/runs.csv (flow threshold 200/1000/3000 x geometric/laplacian x mean + 1.5 std / q-q z = 1 x stock component cut / no cut). The stock cell reproduces the stock run byte for byte. Heads per run range from 16 to 130 with the stock cut and from 501 to 1814 with no cut. Q-q thresholds at z = 1: 0.032214214073126246 (geometric), 0.02327728271484375 (laplacian); the q-q curves leave the Gaussian core at z = 0.77 to 1.27 (out/grid/qq_curvature.png). Details in PART 2 below.

## Result, part 3 (sweep)
464 GeoNet runs without the component cut are in out/opt/<name>/heads_detail.csv with out/opt/runs.csv: stage 1, 336 runs (flow 50 to 3000 x 2 curvature methods x 6 q-q z values x 4 search boxes, 50 filter iterations); stage 2, 128 runs (10, 20, 100, 200 filter iterations). All 464 have status ok. Two sweep runs reproduce the matching part-2 grid runs exactly. Details in PART 3 below.

Environment: Python 3.12.3, numpy 1.26.4, scipy 1.11.4, numba 0.68.1, scikit-fmm 2025.06.23, rasterio 1.3.9, GDAL 3.8.4, statsmodels 0.15.0, GRASS 8.3 (GISBASE /usr/lib/grass83).
Reference: geonet_src/GeoNet at e7e1bdb. Working copy: geonet_run/GeoNet. Every step is run by geonet_run/run_step.sh (cd to the working copy, MPLBACKEND=Agg, venv python); full stdout/stderr in geonet_run/logs/<step>.log.

Reading notes on the stock code (before running anything):
- r.stream.basins IS already installed (~/.grass8/addons/bin/r.stream.basins, listed by `g.extension -a`), so it is used as is; nothing installed or removed.
- The six listed scripts end at channel heads. None of them writes a channel network: write_drainage_paths() in pygeonet_vectorio.py is never called, and the only network delineation code is Old_Version/pygeonet_network_delineation.py (Python 2).
- The skeleton step does NOT compute a quantile-quantile deviation. pygeonet_skeleton_definition.py hardcodes thresholdCurvatureQQxx = 1.5 and thresholds curvature at mean + 1.5*std. compute_quantile_quantile_curve() in pygeonet_slope_curvature.py is defined and never called; defaults.thresholdQqCurvature = 0 is never read.
- The channel-head "0.3" is np.quantile(skeletonNumElementsHistogramX, 0.3) in pygeonet_channel_head_definition.py (line 43), hardcoded, not in pygeonet_defaults.py.

## Step 0: configure + prepare
Commands: `run_step.sh 00_configure pygeonet_configure.py -dir $S/geonet_run/home -p mbr -n mbr_dem_1m_clip` ; `run_step.sh 01_prepare pygeonet_prepare.py` ; then `cp $S/mbr/mbr_dem_1m_clip.tif $S/geonet_run/home/GeoInputs/GIS/mbr/`
Both succeeded (0.17 s, 0.15 s), no edits. configure wrote project_pointer.cfg into the working copy (expected behavior).

## Step 1: pygeonet_nonlinear_filter.py
Command: `run_step.sh 02_nonlinear_filter pygeonet_nonlinear_filter.py`. Succeeded unmodified, 9.4 s wall.
Key output: `('dem smoothing Quantile', 0.9)`, `('edgeThresholdValue:', 0.576476128101349)` (Perona-Malik lambda = 90th percentile of |grad z| of the raw DEM, data-derived), 50 iterations PeronaMalik2. Wrote GeoOutputs/GIS/mbr/PM_filtered_grassgis.tif (2458 rows x 1799 cols).

## Step 2: pygeonet_slope_curvature.py
Command: `run_step.sh 03_slope_curvature pygeonet_slope_curvature.py`. Succeeded unmodified, 6.4 s wall (no plot call is reached; the q-q function is never called).
Key output: slope angle min 0.300 deg, max 47.68 deg, mean slope 0.28569826, stdev 0.179265; "using geometric curvature"; non-nan curvature cells 4421942; curvature mean -9.426023e-05, standard deviation 0.1109079. Wrote mbr_dem_1m_clip_slope.tif and mbr_dem_1m_clip_curvature.tif.

## Step 3: GRASS flow routing: REPLACEMENT pygeonet_grass_tmploc.py (stock pygeonet_grass_py3.py NOT run)
Command: `TMPDIR=$S/geonet_run/tmp run_step.sh 04_grass_tmploc pygeonet_grass_tmploc.py`, which re-executes itself as `grass --tmp-location <GeoOutputs/GIS/mbr/PM_filtered_grassgis.tif> --exec <venv python> pygeonet_grass_tmploc.py --in-grass`. Succeeded, 25.1 s wall. The tmp location lived in geonet_run/tmp and was removed by GRASS on exit (directory empty afterwards).
New file in the working copy: pygeonet_grass_tmploc.py (in CHANGES.diff). The GRASS command block is copied from pygeonet_grass_py3.py: r.in.gdal (filtered DEM) -> r.watershed -a threshold=1500 (defaults.thresholdAreaSubBasinIndexing) accumulation=acc1v23 drainage=dra1v23 (the non-"m" branch, since the DEM is under 4000 cells on each side) -> r.mapcalc 'outletmap = if(dra1v23 >= 0,null(),1)' -> r.to.vect type=point -> r.stream.basins direction=dra1v23 points=outletsmapvec basins=outletbasins -> r.out.gdal x4 (outlets Float32, fac Float64, fdr Int32, basins Int16; same file names).
What differs from stock:
- Location: `grass --tmp-location <filtered DEM tif>` in place of g.proj georef=<filtered DEM tif> location=geonet under ~/grassdata plus a mapset "geonetuser"; work is done in PERMANENT of the tmp location.
- No g.extension call. r.stream.basins was ALREADY installed (~/.grass8/addons/bin/r.stream.basins) and was used as is; r.stream.watersheds (which stock installs but never calls) is not involved.
- GRASS 8.3.2 in place of the GRASS 7.8 the script targets (r.watershed is MFD by default in both; not verified that 7.8 and 8.3.2 give identical accumulation).
- Diagnostics added after the stock commands (g.version, g.gisenv, g.region -p, r.info, v.info); they change nothing.
- The region was set by GRASS itself from the tif when the tmp location was created (rows 2458, cols 1799, res 1); the script does not call g.region.
Key output: "SECTION 3a: Accumulating Surface Flow with MFD"; "Delineating basins for 77 outlets"; acc min 1, max 2350920.34; drainage values -8..8.
r.out.gdal printed "ERROR 6: ... SetColorTable() only supported for Byte or UInt16 bands in TIFF format" for each export; this is the color table only, each file was created and reads back correctly.

Check (geonet_run/check_grass.py, output in logs/04b_check_grass.log):
- DEM: shape (2458, 1799), transform (1.0, 0.0, 400342.99997008, 0.0, -1.0, 4366784.00004325).
- fac, fdr, outlets, basins (and PM_filtered_grassgis, curvature): same shape, geotransform exactly equal (max abs difference 0.0).
- 77 outlets = exactly the cells with fdr < 0; no fdr == 0 cells; no NaN in fac; fac mean 1104.956.
- Basin label at the i-th outlet in row-major order (the order np.argwhere gives in pygeonet_fast_marching.py) equals i+1 for all 77, which is the correspondence Fast_Marching_Start_Point_Identification assumes. Every cell belongs to a basin (0 nodata cells).
- 30 basins hold more than 0.1 % of the DEM cells (thresholdPercentAreaForDelineation); the two largest hold 53.327 % and 24.712 %.

## Step 4: pygeonet_skeleton_definition.py
First run, unmodified: FAILED (2.4 s) with AttributeError at line 12, `np.warnings.filterwarnings('ignore')` (np.warnings was removed in numpy 1.24; numpy here is 1.26.4).
EDIT 1 (pygeonet_skeleton_definition.py line 12): `np.warnings.filterwarnings('ignore')` -> `import warnings; warnings.filterwarnings('ignore')`. Warning suppression only; no arithmetic touched.
Second run: `run_step.sh 05_skeleton pygeonet_skeleton_definition.py` succeeded, 3.2 s wall.
Key output: Curvature mean -9.426023e-05; Curvature standard deviation 0.1109079; Mean upstream flow 1104.956089477312.
THE CURVATURE THRESHOLD: this version does not derive it from a q-q plot. thresholdCurvatureQQxx = 1.5 is hardcoded at line 35 and the skeleton keeps curvature > mean + 1.5*std. GeoNet does not print the product; recomputed from the curvature raster it wrote: mean + 1.5*std = 0.16626758580241585 (1/m; geometric curvature of the filtered DEM). The flow threshold is defaults.flowThresholdForSkeleton = 3000 (cells, MFD accumulation), a fixed default.
Skeleton sizes (counted from the written rasters): curvature skeleton 148437 cells, flow skeleton 49594 cells, combined (curvature AND flow) skeleton 41189 cells, of 4421942.

## Step 5: pygeonet_fast_marching.py
Command: `run_step.sh 06_fast_marching pygeonet_fast_marching.py`. Succeeded UNMODIFIED, 24.5 s wall (dask and psutil import fine; np.Inf still exists in numpy 1.26.4).
Key output: 30 fast-marching start points (basins with more than thresholdPercentAreaForDelineation = 0.1 % of the DEM cells and more than numBasinsElements = 2 cells); "normalizing curvature" (min 0.0, max 1.0); 1/cost min 1.0, 1/cost max 2352843.825285013; cost function = defaults.reciprocalLocalCostFn = flowArray + flowMean*skeletonFromFlowAndCurvatureArray + flowMean*curvatureDemArray with flowMean = 1104.956; skfmm.travel_time(phi, speed, dx=.01). Wrote mbr_dem_1m_clip_costfunction.tif and mbr_dem_1m_clip_geodesicDistance.tif.
Check (geonet_run/check_fmm.py, logs/06b_check_fmm.log): the stock code appends to two Python lists inside a numba prange loop, which is not thread-safe, so the 30 printed start points were compared with a serial recomputation: identical sets. geodesicDistance is finite on 4372466 cells = exactly the cells of the 30 retained basins, NaN on the other 49476 (the 47 small edge basins, which GeoNet drops by design). 41175 of the 41189 skeleton cells have a finite geodesic distance.

## Step 6: pygeonet_channel_head_definition.py
First run, unmodified: FAILED (0.7 s), `ImportError: cannot import name 'clock' from 'time'` at line 4 (time.clock was removed in Python 3.8).
EDIT 2 (pygeonet_channel_head_definition.py line 4): `from time import clock` -> `from time import perf_counter as clock`. The name `clock` is never used in the file (grep: line 4 only). No arithmetic touched. (Dead end: a first sed with a `$` anchor did not match because the file has CRLF line endings; redone preserving the CRLF, so the diff is one line.)
Second run: `run_step.sh 07_channel_heads pygeonet_channel_head_definition.py` succeeded, 22.8 s wall. defaults.doPlot left at 1: under MPLBACKEND=Agg plt.show() only warns ("cannot show the figure") and returns, so no edit was needed.
Key output: `Max: 4153.0`, `Median: 2077.0`, `skeletonNumElementsThreshold: 1253.4628099173553`; "Writing ChannelHead shapefile"; wrote mbr_dem_1m_clip_channelHeads.shp/.shx/.dbf/.prj and mbr_dem_1m_clip_channelHeads.tif.
The "0.3" threshold: hardcoded at line 43, `test_thresh = np.where(skeletonNumElementsHistogramX > np.quantile(skeletonNumElementsHistogramX, 0.3))[0]`; value 0.3 as shipped. It is the 0.3 quantile of the BIN EDGES of an 'auto'-binned histogram of skeleton connected-component sizes; the first bin edge above it (1253.46 cells here) is the minimum component size admitted to the head search. Search box defaults.endPointSearchBoxSize = 30 cells.

RESULT: 20 channel heads.
Post-processing (geonet_run/export_heads.py, logs/07b_export_heads.log; reads GeoNet's outputs only):
- Source of the heads: GeoOutputs/GIS/mbr/mbr_dem_1m_clip_channelHeads.shp, 20 Point features, EPSG:26917, Type = ChannelHead. The 20 (row, col) cells implied by the shapefile are the same set as the 20 cells == 1 in mbr_dem_1m_clip_channelHeads.tif.
- All 20 fall inside the DEM extent: easting 400747.99997 to 402140.99997, northing 4364672.000043 to 4366385.000043 (DEM 400342.99997-402141.99997, 4364326.00004-4366784.00004).
- GeoNet writes x = gt[0] + col, y = gt[3] - row, i.e. the UPPER-LEFT CORNER of the head cell, not its center. out/geonet_heads.csv holds GeoNet's coordinates as written; out/geonet_heads_cellcenter.csv adds row, col and the cell-center coordinates (+0.5 m east, -0.5 m north).
- Why so few: the skeleton has 496 8-connected components (size min 1, median 4, max 4153; 195 with >= 10 cells, 79 with >= 100, 12 with >= 1000). Only 4 reach the 1253.46-cell threshold (sizes 1439, 4153, 1367, 1465; 8424 of the 41189 skeleton cells), and they carry 1, 8, 7 and 4 heads. Every other skeleton component is excluded from the head search by the stock threshold.
- One of the 20 heads (402141.000, 4365199.000; row 1585, col 1798, the last column of the DEM; MFD accumulation 16258 cells) has NaN geodesic distance: it lies in one of the 47 small edge basins that fast marching skips, where the stock comparison `v * dist > dist[i,j]` is always False against NaN, so the cell is reported as a head. It is reported here because GeoNet reports it.
- MFD accumulation at the other 19 heads: 3024 to 6224 cells, i.e. at or just above flowThresholdForSkeleton = 3000.

## Step 7 (NOT one of the six listed scripts): channel network from Old_Version/pygeonet_network_delineation.py
Why: the six current scripts write no channel network. The only network code in the repository at e7e1bdb is Old_Version/pygeonet_network_delineation.py (Python 2), which reads exactly the files the current scripts write (_basins.tif, _fdr.tif, _geodesicDistance.tif, _channelHeads.tif) and traces a discrete geodesic (steepest descent of the geodesic distance, defaults.doTrueGradientDescent = 1) from each head to its basin outlet. It was ported mechanically to Python 3 as a new top-level file pygeonet_network_delineation.py in the working copy. Whether the authors regard this old script as the network step of the 2020 Python 3 version could not be verified; treat the network as "GeoNet's old network code run on the current pipeline's outputs".
Port (geonet_run/port_network.py generates it; geonet_run/NETWORK_PORT.diff is the diff against the Old_Version original, also in out/):
- 29 `print x` statements -> `print(x)` (most are in compute_discrete_geodesic_v1, an r.drain variant that is never called);
- 3 `xrange` -> `range`;
- `from time import clock` -> `from time import perf_counter as clock` (timing print only);
- 4 `read_geotif_generic(...)` -> `read_geotif_generic(...)[0]`, because the current pygeonet_rasterio.read_geotif_generic returns (array, crs, dataset) where the old one returned the array;
- `pd.DataFrame(d.items(), ...)` -> `pd.DataFrame(list(d.items()), ...)`.
EDIT 3 (current pygeonet_vectorio.py, 3 lines): `xrange` -> `range` in write_drainage_paths, write_cross_sections, write_bank_lines (Python 2 leftover in the current file; only write_drainage_paths is used).
No arithmetic was touched. NOT verified: that Python 2 with the numpy of the time would give the same paths; the tracer leans on numpy details (np.amin/np.argmax with NaN, indexing with masked arrays, `[a > 0] and [b < n]`, which evaluates to the second list only), and those were left exactly as written.
Dead end: the first port closed the parenthesis on print statements that continue over several lines with a backslash (SyntaxError at line 238); port_network.py now closes those on the last continuation line.
Command: `run_step.sh 08_network pygeonet_network_delineation.py`. Succeeded, 15.7 s wall. The channel-head shapefile is byte-identical before and after (cmp against geonet_run/backup_before_network).
Key output: 20 end points traced; "equal NaN" printed 20 times (this is how the stock loop stops at an outlet on the last row or last column of the DEM, where the out-of-range neighbors are NaN placeholders; all three exits are on such edges). Wrote mbr_dem_1m_clip_channelNetwork.shp, mbr_dem_1m_clip_channelJunctions.shp, mbr_dem_1m_clip_streamcell.csv.
Check (geonet_run/check_network.py, logs/08b_check_network.log):
- channelNetwork.shp: 36 LineString features (reaches split at junctions). One has a single vertex, (402140.99997, 4365199.00004), the NaN-geodesic head on the DEM edge; geopandas/GEOS cannot read a one-vertex line, so it is dropped from out/geonet_network.gpkg and kept in the raw shapefile copy.
- The other 35 features: 4 to 915 vertices, 5397 vertices in all, 5365 distinct cells, total vertex-to-vertex length 6444.8 m; bounds inside the DEM. 19 of the 20 heads start a feature (the 20th is the one-vertex feature).
- The network leaves the DEM at three cells, each exactly the r.watershed outlet cell of its basin (distance 0 cells): (row 966, col 1798) basin 23, (1584, 1798) basin 36, (2457, 1332) basin 58.
- 4967 of the 5365 network cells lie on the skeleton; 5087 have MFD accumulation >= 3000; minimum accumulation on a network cell is 1.76, i.e. the geodesic paths leave the flow lines in places.
- 16 junctions (channelJunctions.shp).

## Guardrail checks at the end
- pygeonet_defaults.py is byte-identical to the reference (diff -q). No parameter was changed; defaults.doPlot stayed 1.
- ~/grassdata/geonet does not exist; ~/.grass8 and its addons directory have modification times from July 2026 (nothing written); g.extension was only called once, read-only, as `g.extension -a` to list installed addons.
- The reference clone geonet_src/GeoNet is untouched (git status clean).
- Everything written is under the scratchpad; the GRASS tmp location was placed in geonet_run/tmp via TMPDIR and removed by GRASS on exit.

## Every deviation from stock GeoNet (complete list)
1. pygeonet_grass_py3.py not run; replaced by pygeonet_grass_tmploc.py (same GRASS commands and parameters in a `grass --tmp-location` session; no ~/grassdata location, no "geonetuser" mapset, no g.extension; r.stream.basins used as already installed; GRASS 8.3.2 instead of 7.8).
2. pygeonet_skeleton_definition.py line 12: np.warnings -> warnings (numpy >= 1.24).
3. pygeonet_channel_head_definition.py line 4: time.clock import -> perf_counter alias (Python >= 3.8; name unused).
4. pygeonet_vectorio.py: xrange -> range, 3 lines (needed only for the network step).
5. Network step added: Python 3 port of Old_Version/pygeonet_network_delineation.py (not one of the six listed scripts).
6. Library versions far newer than GeoNetEnv.yml (numpy 1.26.4, scipy 1.11.4, numba 0.68.1, scikit-fmm 2025.06.23, GDAL 3.8.4). Not verified that these reproduce the 2020 environment's numbers bit for bit.
No parameter is off its default. Hardcoded values used as shipped: thresholdCurvatureQQxx = 1.5 (skeleton), quantile 0.3 (channel heads), dx = .01 (skfmm).

## Could not verify
- That GRASS 7.8 r.watershed / r.stream.basins would give the same accumulation, 77 outlets and basins as GRASS 8.3.2.
- That the ported Old_Version network tracer behaves under Python 3.12 / numpy 1.26 as it did under Python 2.
- That 20 heads is what the authors would obtain on this DEM in their own environment; no reference run exists here to compare against. No test DEM with published GeoNet output was run through this setup.

## Deliverables (geonet_run/out/)
- geonet_heads.csv: easting,northing of the 20 heads, exactly as GeoNet wrote them in GeoOutputs/GIS/mbr/mbr_dem_1m_clip_channelHeads.shp (upper-left cell corners).
- geonet_heads_cellcenter.csv: the same 20 with row, col and cell-center coordinates.
- geonet_network.gpkg: layers channelNetwork (35 lines; the one-vertex feature dropped) and channelJunctions (16 points). From the ported Old_Version script.
- geonet_raw/: GeoNet's own shapefiles, unaltered (channelHeads, channelNetwork with all 36 features, channelJunctions) and streamcell.csv.
- geonet_curvature.tif, geonet_skeleton.tif (curvature AND flow, the one the head search uses), geonet_curvatureskeleton.tif, geonet_flowskeleton.tif, geonet_channelHeads.tif: copies of GeoNet's rasters.
- CHANGES.diff (working copy vs reference, diff -ruN excluding .git, __pycache__, project_pointer.cfg), NETWORK_PORT.diff (ported network script vs its Old_Version original), REPORT.md.

# PART 2: parameter grid (24 runs), stock run kept untouched

Source of the choices: Passalacqua & Foufoula-Georgiou (2015), doi:10.1002/2014WR016412, text at $S/lit/Passalacqua-FoufoulaGeorgiou2015_comment.txt. Confirmed in that text: "the time of forward diffusion was fixed to 50 and the search box size to 30"; "skeleton thinning parameter equal to 200 m2"; 3000 m2 "only for Skunk Creek"; "The Laplacian performs better in the presence of roads"; the q-q transition "usually located at a value of the standard normal variate equal to 1". No field-head file was opened at any point.
Grid: A flowThresholdForSkeleton 200 / 1000 / 3000; B curvatureCalcMethod geometric / laplacian; C curvature threshold stock mean + 1.5 std / empirical quantile at Phi(1); D component-size cut stock 0.3 / none.

## Grid step 0: hooks in the working copy (geonet_run/patch_grid_params.py applied them; all in CHANGES.diff)
EDIT 4, pygeonet_prepare.py: environment variable GEONET_PROJECT_CFG, if set, names the project cfg (otherwise the stock project_pointer.cfg logic). Lets each run have its own home, so no two processes share an output path.
EDIT 5, pygeonet_defaults.py (appended at the end; the stock assignments above are unchanged): GEONET_FLOW_THRESHOLD overrides flowThresholdForSkeleton (A); GEONET_CURVATURE_METHOD overrides curvatureCalcMethod (B); one PARAM print line.
EDIT 6, pygeonet_skeleton_definition.py: the expression `curvatureDemMean + thresholdCurvatureQQxx * curvatureDemStdDevn`, which stock writes out twice, is computed once as curvatureThreshold (same operands, same order, float32); if GEONET_CURV_QQ_Z=z is set, curvatureThreshold = np.quantile(finite curvature cells, Phi(z)) instead (C); one PARAM print line.
EDIT 7, pygeonet_channel_head_definition.py: if GEONET_COMPONENT_CUT=none, skeletonNumElementsThreshold = 0 after the stock computation (D).
With no variable set, every script takes the stock path. Anchor check: grid run f3000_geometric_sd15_cut03 must reproduce the stock skeleton and the stock 20 heads (result below).
Runs use NUMBA_NUM_THREADS=1 (environment only): it removes the unsafe list append inside prange in the stock fast-marching start-point selection; the selection is still checked per run.

## Grid step 1: B, how the code handles the Laplacian
pygeonet_slope_curvature.compute_dem_curvature: the option is spelled 'laplacian' (lower case). 'geometric' divides the gradient by its magnitude before taking the divergence (curvature = div(grad z / |grad z|), NaN where the slope is 0, then set to 0); 'laplacian' takes the divergence of the raw gradient (d2z/dx2 + d2z/dy2). Any other string leaves gradXArrayT undefined and crashes. Both are positive in convergent terrain. The method changes the curvature raster only; the filtered DEM, slope and the GRASS outputs are shared.
Command: `GEONET_CURVATURE_METHOD=laplacian GEONET_PROJECT_CFG=grid_work/base_laplacian/GeoNet_mbr.cfg python pygeonet_slope_curvature.py` (2.0 s). Output: "using laplacian curvature"; mean -4.246686e-06; standard deviation 0.045511775. Stock output files verified untouched by md5 (geonet_run/stock_outputs.md5).
Interaction with doNormalizeCurvature (= 1, stock): pygeonet_fast_marching.Curvature_Preparation rescales whichever curvature raster it is given to [0, 1] by its own min and max before the cost function flowArray + flowMean*skeleton + flowMean*curvature. Geometric: min -1.97698, max 1.99697. Laplacian: min -2.20308, max 2.24398. So the two methods enter the cost with nearly the same linear rescaling (range 3.97 against 4.45), and the min/max are set by single extreme cells in both. Nothing in the normalization is specific to either method.

## Grid step 2: C, the q-q curve (geonet_run/qq_analysis.py, logs/grid/qq_analysis.log, figure out/grid/qq_curvature.png)
Definitions: Q(p) = np.quantile over the finite cells of the curvature raster used for the skeleton; q-q curve = (z, Q(Phi(z))); quartile line = Gaussian line through the 25 % and 75 % quantiles (slope b); excess(z) = (Q(Phi(z)) - line(z)) / b; departure z = first z >= 0 on a 0.01 grid with excess > tolerance.
| | geometric | laplacian |
|---|---|---|
| C(ii) threshold Q(Phi(1)) = Q(0.841345) | 0.032214214073126246 | 0.02327728271484375 |
| cells above C(ii) | 701565 | 701465 |
| C(i) stock mean + 1.5 std | 0.16626759 | 0.068263424 |
| cells above C(i) | 148437 | 206213 |
| z at which the q-q curve reaches the stock threshold | 1.8308 | 1.6784 |
| quartile-line slope b (robust sigma); std / b | 0.0343923; 3.2248 | 0.0207677; 2.1915 |
| departure above the quartile line, tol 0.05 / 0.1 / 0.2 / 0.5 b | z = 0.87 / 0.96 / 1.07 / 1.27 | z = 0.77 / 0.84 / 0.94 / 1.16 |
| excess over the quartile line at z = 0.5, 1, 1.5, 2 | -0.009, 0.136, 1.170, 5.044 | -0.050, 0.277, 1.221, 3.221 |
| departure above the mean/std line, tol 0.05 / 0.1 / 0.2 / 0.5 b | z = 1.98 / 2.00 / 2.03 / 2.11 | z = 1.86 / 1.89 / 1.95 / 2.09 |
Reading: against the Gaussian line fitted to the central half of the distribution, the positive tail lifts off between z = 0.87 and 1.27 (geometric) and between z = 0.77 and 1.16 (laplacian), depending on the tolerance. z = 1 sits inside both ranges, so no option (iii) was added. The mean/std line gives z of about 2, but that line is not a fit to the Gaussian core: the standard deviation is 3.2 (geometric) and 2.2 (laplacian) times the robust sigma because of the tails. The stock mean + 1.5 std threshold corresponds to z = 1.83 / 1.68 on the q-q curve, i.e. well into the tail.

GeoNet's own unused q-q function (pygeonet_slope_curvature.compute_quantile_quantile_curve; geonet_run/repo_qq.py, logs/grid/repo_qq_*.log): it returns scipy.stats.probplot(x), i.e. ((theoretical quantiles, ordered values), (slope, intercept, r)) of a least-squares line through ALL points of the q-q plot. It computes no threshold and no deviation point. Values: geometric slope 0.08528617113487852, intercept -9.425806638318133e-05, r 0.7689809521325511; laplacian slope 0.039167692607453126, intercept -4.2345868678197746e-06, r 0.8606044771226589 (n = 4421942). The function also fits a t distribution with statsmodels ProbPlot and prints only the object; that fit took 259 s for the laplacian raster.
Dead end: the first repo_qq.py launch failed (ModuleNotFoundError; the working copy was not on sys.path); rerun with PYTHONPATH set.

## Grid step 3: the 24 runs
Scripts: geonet_run/grid_lib.sh (per-run homes, symlinked shared inputs), grid_fmm.sh (skeleton + fast marching for one A, B, C; 12 of them), grid_heads.sh (channel heads for one A, B, C, D; 24), grid_collect.py (out/grid/<name>/ and runs.csv), grid_detail.py (per-head detail and the cut identity). Logs: geonet_run/logs/grid/. Working rasters (cost function, geodesic distance, all skeletons, head rasters): geonet_run/grid_work/ (1.1 GB).
Shared across runs: PM_filtered_grassgis.tif and the four GRASS outputs of the stock run (symlinked, read only); curvature per method. Stage 1 ran 6 at a time (33 s wall for 11), stage 2 ran 8 at a time (108 s wall for 23); no two processes share an output path.
ANCHOR: f3000_geometric_sd15_cut03 (the stock cell, run through the hooks) is byte-identical to the stock run in skeleton, curvatureskeleton, flowskeleton, costfunction, geodesicDistance and in channelHeads .shp/.dbf/.shx/.tif (cmp). The stock outputs still match their md5 sums after all runs.
Each run directory out/grid/<name>/ holds heads.csv (easting,northing at CELL CENTERS), heads_detail.csv (adds row, col, component_size, geodesic_nan, outer2, fac_cells), GeoNet's own geonet_channelHeads shapefile (cell corners, as GeoNet writes them), skeleton.tif (lossless DEFLATE copy), and the three logs.
Name: f<A>_<B>_<C>_<D>; sd15 = stock mean + 1.5 std, qq1 = quantile at Phi(1); cut03 = stock component cut, nocut = all components searched.

Column definitions (printed by grid_collect.py):
 curvature_threshold_value: the PARAM curvatureThreshold line printed by pygeonet_skeleton_definition.py (sd15 = mean + 1.5 std; qq1 = np.quantile at Phi(1))
 n_skeleton_cells: cells == 1 in <dem>_skeleton.tif (curvature > threshold AND MFD accumulation > flow threshold)
 n_components: 8-connected components of that skeleton (scipy.ndimage.label, 3x3 structure, as in GeoNet)
 component_size_threshold: skeletonNumElementsThreshold printed by pygeonet_channel_head_definition.py (cut03 = stock 0.3 quantile of histogram bin edges; nocut = 0)
 n_components_searched / n_skeleton_cells_searched: components with size >= that threshold, and the cells in them
 n_heads: Point features in GeoNet's <dem>_channelHeads.shp; n_heads_outer2: heads with row < 2 or row >= nrows-2 or col < 2 or col >= ncols-2
 n_heads_nan_geodesic: heads whose cell has NaN geodesic distance (cells in the 47 small edge basins that fast marching skips)
 wall_s_*: wall time of each script from its log; skeleton and fast marching are shared by the cut03/nocut pair; runs were executed 6 to 8 at a time, so times are under load; total = sum of the three

| name | flow_threshold_cells | curvature_method | curvature_threshold_rule | component_cut | curvature_threshold_value | n_skeleton_cells | n_components | component_size_threshold | n_components_searched | n_skeleton_cells_searched | n_heads | n_heads_outer2 | n_heads_nan_geodesic | wall_s_total | wall_s_skeleton | wall_s_fast_marching | wall_s_channel_heads |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| f200_geometric_sd15_cut03 | 200 | geometric | sd15 | cut03 | 0.16626758580241585 | 95293 | 718 | 2990.1104734576757 | 1 | 9922 | 28 | 5 | 5 | 43.6 | 1.6 | 13.5 | 28.6 |
| f200_geometric_sd15_nocut | 200 | geometric | sd15 | nocut | 0.16626758580241585 | 95293 | 718 | 0.0 | 718 | 95293 | 1080 | 91 | 274 | 53.3 | 1.6 | 13.5 | 38.3 |
| f200_geometric_qq1_cut03 | 200 | geometric | qq1 | cut03 | 0.032214214073126246 | 162172 | 711 | 10722.293995859212 | 2 | 49201 | 130 | 10 | 12 | 48.3 | 2.1 | 13.8 | 32.4 |
| f200_geometric_qq1_nocut | 200 | geometric | qq1 | nocut | 0.032214214073126246 | 162172 | 711 | 0.0 | 711 | 162172 | 1814 | 156 | 879 | 66.0 | 2.1 | 13.8 | 50.1 |
| f200_laplacian_sd15_cut03 | 200 | laplacian | sd15 | cut03 | 0.06826341539226632 | 48581 | 782 | 497.86826347305384 | 15 | 10616 | 35 | 0 | 0 | 42.9 | 1.6 | 13.4 | 27.9 |
| f200_laplacian_sd15_nocut | 200 | laplacian | sd15 | nocut | 0.06826341539226632 | 48581 | 782 | 0.0 | 782 | 48581 | 1020 | 28 | 212 | 47.8 | 1.6 | 13.4 | 32.8 |
| f200_laplacian_qq1_cut03 | 200 | laplacian | qq1 | cut03 | 0.02327728271484375 | 105277 | 1051 | 1093.6119402985075 | 19 | 39936 | 109 | 1 | 1 | 46.5 | 2.1 | 13.4 | 31.1 |
| f200_laplacian_qq1_nocut | 200 | laplacian | qq1 | nocut | 0.02327728271484375 | 105277 | 1051 | 0.0 | 1051 | 105277 | 1732 | 119 | 583 | 56.0 | 2.1 | 13.4 | 40.6 |
| f1000_geometric_sd15_cut03 | 1000 | geometric | sd15 | cut03 | 0.16626758580241585 | 60597 | 498 | 1492.1278195488721 | 7 | 15868 | 38 | 1 | 1 | 44.7 | 1.6 | 13.4 | 29.6 |
| f1000_geometric_sd15_nocut | 1000 | geometric | sd15 | nocut | 0.16626758580241585 | 60597 | 498 | 0.0 | 498 | 60597 | 650 | 31 | 87 | 52.1 | 1.6 | 13.4 | 37.0 |
| f1000_geometric_qq1_cut03 | 1000 | geometric | qq1 | cut03 | 0.032214214073126246 | 71848 | 378 | 5426.480158730159 | 2 | 24918 | 71 | 2 | 2 | 47.5 | 2.1 | 13.5 | 32.0 |
| f1000_geometric_qq1_nocut | 1000 | geometric | qq1 | nocut | 0.032214214073126246 | 71848 | 378 | 0.0 | 378 | 71848 | 609 | 35 | 104 | 55.9 | 2.1 | 13.5 | 40.3 |
| f1000_laplacian_sd15_cut03 | 1000 | laplacian | sd15 | cut03 | 0.06826341539226632 | 28273 | 561 | 338.8666666666667 | 11 | 5572 | 24 | 0 | 0 | 44.6 | 1.5 | 14.5 | 28.5 |
| f1000_laplacian_sd15_nocut | 1000 | laplacian | sd15 | nocut | 0.06826341539226632 | 28273 | 561 | 0.0 | 561 | 28273 | 637 | 9 | 55 | 49.6 | 1.5 | 14.5 | 33.5 |
| f1000_laplacian_qq1_cut03 | 1000 | laplacian | qq1 | cut03 | 0.02327728271484375 | 51994 | 557 | 576.9448275862069 | 25 | 25913 | 93 | 2 | 2 | 50.0 | 2.1 | 14.3 | 33.6 |
| f1000_laplacian_qq1_nocut | 1000 | laplacian | qq1 | nocut | 0.02327728271484375 | 51994 | 557 | 0.0 | 557 | 51994 | 714 | 30 | 83 | 58.8 | 2.1 | 14.3 | 42.3 |
| f3000_geometric_sd15_cut03 | 3000 | geometric | sd15 | cut03 | 0.16626758580241585 | 41189 | 496 | 1253.4628099173553 | 4 | 8424 | 20 | 1 | 1 | 17.9 | 1.2 | 9.0 | 7.7 |
| f3000_geometric_sd15_nocut | 3000 | geometric | sd15 | nocut | 0.16626758580241585 | 41189 | 496 | 0.0 | 496 | 41189 | 554 | 16 | 14 | 50.4 | 1.2 | 9.0 | 40.2 |
| f3000_geometric_qq1_cut03 | 3000 | geometric | qq1 | cut03 | 0.032214214073126246 | 45934 | 411 | 3539.1929084001686 | 2 | 16916 | 38 | 1 | 1 | 52.1 | 2.0 | 15.2 | 34.9 |
| f3000_geometric_qq1_nocut | 3000 | geometric | qq1 | nocut | 0.032214214073126246 | 45934 | 411 | 0.0 | 411 | 45934 | 501 | 18 | 17 | 56.4 | 2.0 | 15.2 | 39.2 |
| f3000_laplacian_sd15_cut03 | 3000 | laplacian | sd15 | cut03 | 0.06826341539226632 | 17073 | 571 | 265.8026315789474 | 8 | 3010 | 16 | 0 | 0 | 47.6 | 1.5 | 14.6 | 31.6 |
| f3000_laplacian_sd15_nocut | 3000 | laplacian | sd15 | nocut | 0.06826341539226632 | 17073 | 571 | 0.0 | 571 | 17073 | 586 | 3 | 3 | 49.5 | 1.5 | 14.6 | 33.5 |
| f3000_laplacian_qq1_cut03 | 3000 | laplacian | qq1 | cut03 | 0.02327728271484375 | 32933 | 556 | 415.18604651162786 | 25 | 17819 | 65 | 2 | 2 | 50.1 | 2.0 | 15.5 | 32.6 |
| f3000_laplacian_qq1_nocut | 3000 | laplacian | qq1 | nocut | 0.02327728271484375 | 32933 | 556 | 0.0 | 556 | 32933 | 617 | 18 | 16 | 51.1 | 2.0 | 15.5 | 33.6 |

D, "no cut": feasible (33 to 50 s per head search under load) and not replaced by another cut, but read these before using it (logs/grid/grid_detail.log):
- Identity, verified for all 12 pairs: the cut03 heads are exactly the nocut heads whose skeleton component has at least component_size_threshold cells. The head test on a cell does not depend on the cut, so ANY component-size cut can be applied afterwards by filtering heads_detail.csv of the nocut run on component_size; no rerun is needed.
- With no cut every component yields at least one head, single cells included, so n_heads >= n_components.
- Every skeleton cell with NaN geodesic distance is reported as a head (the stock comparison is always False against NaN). These cells lie in the 47 small edge basins that fast marching skips (49476 cells, 1.1 % of the DEM). At flow threshold 200 they are 274 to 879 of the nocut heads; column n_heads_nan_geodesic counts them and geodesic_nan flags them per head.
- The stock cut is erratic across the grid: component_size_threshold ranges from 265.8 to 10722.3 cells and admits between 1 and 25 components.
nocut heads by size of their skeleton component, and with NaN-geodesic heads set aside:
| run (nocut) | heads | NaN geodesic | finite: comp 1 cell | 2-9 | 10-99 | 100-999 | >= 1000 | identity with cut03 |
|---|---|---|---|---|---|---|---|---|
| f200_geometric_sd15_nocut | 1080 | 274 | 67 | 167 | 326 | 142 | 104 | True |
| f200_geometric_qq1_nocut | 1814 | 879 | 83 | 134 | 313 | 156 | 249 | True |
| f200_laplacian_sd15_nocut | 1020 | 212 | 110 | 252 | 279 | 162 | 5 | True |
| f200_laplacian_qq1_nocut | 1732 | 583 | 134 | 257 | 477 | 166 | 115 | True |
| f1000_geometric_sd15_nocut | 650 | 87 | 86 | 146 | 150 | 114 | 67 | True |
| f1000_geometric_qq1_nocut | 609 | 104 | 67 | 111 | 109 | 92 | 126 | True |
| f1000_laplacian_sd15_nocut | 637 | 55 | 124 | 179 | 167 | 107 | 5 | True |
| f1000_laplacian_qq1_nocut | 714 | 83 | 109 | 163 | 171 | 124 | 64 | True |
| f3000_geometric_sd15_nocut | 554 | 14 | 140 | 161 | 116 | 85 | 38 | True |
| f3000_geometric_qq1_nocut | 501 | 17 | 129 | 150 | 69 | 68 | 68 | True |
| f3000_laplacian_sd15_nocut | 586 | 3 | 168 | 199 | 146 | 70 | 0 | True |
| f3000_laplacian_qq1_nocut | 617 | 16 | 165 | 183 | 131 | 112 | 10 | True |

## Grid: failed or unverified
- Wall times were measured with 6 to 8 runs in parallel; the anchor cell alone took 17.9 s.
- compute_quantile_quantile_curve finished on both rasters (geometric 278 s, laplacian 259 s, nearly all of it the unreturned t-distribution fit); its returned slope, intercept and r equal the directly computed probplot values above.
- Not verified: that the authors' own q-q reading on this DEM would be z = 1; the departure table above is this report's construction (quartile line, stated tolerances), not a GeoNet output.
- No comparison against field heads was made and no field-head file was read.

# PART 3: larger sweep (out/opt/), all runs without the component cut

## Sweep step 0: hooks
EDIT 8, pygeonet_defaults.py (appended to the grid-hook block): GEONET_SEARCH_BOX overrides endPointSearchBoxSize; GEONET_FILTER_ITERATIONS overrides nFilterIterations; one PARAM print line. Unset = stock 30 and 50.
Where they act (grep): endPointSearchBoxSize is read only in pygeonet_channel_head_definition.py (line `search_box = defaults.endPointSearchBoxSize`), so the skeleton and the fast-marching result are computed once per (flow, method, z) and reused for all box sizes. nFilterIterations is read only in pygeonet_nonlinear_filter.py.

## Sweep step 1: scripts and pilot
geonet_run/opt_cell.sh <flow> <method> <z> <iterations> <box...>: one skeleton + fast-marching computation, then the head search per box size (GEONET_COMPONENT_CUT=none throughout, NUMBA_NUM_THREADS=1, 1 h timeout per script), then geonet_run/opt_finalize.py per run (heads_detail.csv, a row fragment in out/opt/rows/, checks that the logs show the settings the run is named for and that GeoNet's head shapefile and head raster hold the same cells), then the working rasters are deleted. Logs in geonet_run/logs/opt/.
Pilot on the heaviest cell (f50_geometric_z0.5, 4 boxes, run alone): 2 min 29 s wall, peak resident memory 682360 kB for the largest process. Parallelism chosen from that: 12 cells at a time (about 8 GB at the pilot's peak).
Dead end in the pilot: opt_finalize.py crashed reading the shapefile (the OGR dataset was garbage-collected before its layer was read); the cell script recorded finalize_failed and kept the rasters as designed; fixed by holding the dataset reference, and the four pilot runs were finalized from the kept rasters.

## Sweep step 2: stage-2 bases (nFilterIterations 10, 20, 100, 200)
geonet_run/opt_base.sh <n>: pygeonet_nonlinear_filter.py with GEONET_FILTER_ITERATIONS=n, pygeonet_slope_curvature.py (geometric), pygeonet_grass_tmploc.py (tmp location under geonet_run/tmp, removed on exit; r.stream.basins as installed; no g.extension), then pygeonet_slope_curvature.py (laplacian) in a second home that symlinks the filtered DEM and GRASS outputs. All 16 scripts exit 0 (filter 11.5 to 20 s, GRASS about 18 to 20 s, curvature 4 to 5 s). ~/grassdata/geonet still absent.
Check and statistics (geonet_run/opt_base_check.py, logs/opt/base_check.log; n = 50 is the stock base, for reference):
columns: n = nFilterIterations; edge = edgeThresholdValue printed by pygeonet_nonlinear_filter.py; curvature mean/std = as printed by pygeonet_slope_curvature.py (float32); outlets = non-NaN cells in _outlets.tif; start basins = basins holding > 0.1 % of the DEM cells; grid_ok = fac, fdr, basins, outlets, curvature all have the DEM shape and exactly the DEM geotransform; labels_ok = basin label at the i-th outlet (row-major) is i+1; fac_max = max MFD accumulation
| n | edge threshold | geometric mean | geometric std | laplacian mean | laplacian std | outlets | start basins | fac_max | grid_ok | labels_ok |
|---|---|---|---|---|---|---|---|---|---|---|
| 10 | 0.576476128101349 | -9.368191e-05 | 0.17223492 | -1.4427157e-05 | 0.061881453 | 98 | 33 | 2504510.1 | True | True |
| 20 | 0.576476128101349 | -9.59283e-05 | 0.14370237 | -7.927644e-06 | 0.053398717 | 93 | 33 | 2503371.0 | True | True |
| 50 | 0.576476128101349 | -9.426023e-05 | 0.1109079 | -4.246686e-06 | 0.045511775 | 77 | 30 | 2350920.3 | True | True |
| 100 | 0.576476128101349 | -9.055243e-05 | 0.09228776 | -3.1683064e-06 | 0.051353272 | 64 | 29 | 2350858.6 | True | True |
| 200 | 0.576476128101349 | -7.746674e-05 | 0.079343095 | -1.8286883e-06 | 0.084905826 | 51 | 28 | 2351210.8 | True | True |
The edge threshold is the same for every n because GeoNet computes it from the slope of the RAW DEM before filtering.
Unexpected, reported bare: the laplacian standard deviation falls from n = 10 to 50 and then RISES (0.0514 at n = 100, 0.0849 at n = 200), while the geometric one falls monotonically. Extremes per n (logs/opt/base_curvature_extremes.log):
n 10: min -1.2813 max 1.5072 robust sigma 0.03039 std 0.06188 cells |c|>0.5: 2479; max |filtered-raw| 0.628
n 20: min -1.5878 max 1.6650 robust sigma 0.02577 std 0.05340 cells |c|>0.5: 1319; max |filtered-raw| 1.035
n 50: min -2.2031 max 2.2440 robust sigma 0.02077 std 0.04551 cells |c|>0.5: 1963; max |filtered-raw| 1.722
n 100: min -2.5436 max 2.5354 robust sigma 0.01794 std 0.05135 cells |c|>0.5: 6168; max |filtered-raw| 2.453
n 200: min -2.9492 max 2.9528 robust sigma 0.01557 std 0.08491 cells |c|>0.5: 25072; max |filtered-raw| 3.252
Hypothesis only, not tested: Perona-Malik diffusion is backward (edge-sharpening) where the gradient exceeds the edge threshold, which by construction is 10 % of the cells, so long runs steepen breaks in slope and grow extreme Laplacian values there. The z-quantile thresholds used in the sweep do not depend on the standard deviation.

## Sweep step 3: STAGE 1 (336 runs, nFilterIterations 50)
Command: geonet_run/opt_stage1.sh (84 cells of (flow, method, z) x 4 box sizes, 12 cells at a time; the pilot cell was already done). Wall 1320 s plus the 149 s pilot. out/opt/runs.csv: 336 rows, all status ok; no crash, no zero-skeleton, no zero-head, no timeout.
Verified: every row's heads_detail.csv exists and its line count equals n_heads; all runs used 30 fast-marching start points; n_heads ranges from 445 to 11593 and n_skeleton_cells from 9431 to 720365; slowest head search 115.6 s (f50_laplacian_z0.5_b50_n50, under load). Anchors: heads_detail.csv of f3000_geometric_z1.0_b30_n50 and of f200_laplacian_z1.0_b30_n50 are identical to the part-2 grid runs f3000_geometric_qq1_nocut and f200_laplacian_qq1_nocut. Stock outputs still match their md5 sums. Working rasters deleted (opt_work holds only the stage-2 bases).

## Sweep step 4: STAGE 2 (128 runs, nFilterIterations 10, 20, 100, 200)
Command: geonet_run/opt_stage2.sh (128 cells of (iterations, flow, method, z) with box 30, 12 at a time). Wall 845 s. All 128 status ok. out/opt/runs.csv now has 464 rows (336 + 128), all ok; every heads_detail.csv line count equals n_heads.
Per iteration value (from runs.csv): n = 10: n_heads 1269 to 7886, 33 fast-marching start points; n = 20: 935 to 5790, 33; n = 100: 416 to 3521, 29; n = 200: 258 to 2920, 28. (n = 50: 30 start points.) The number of outlets, basins and start points changes with n because the GRASS step was rerun on each filtered DEM; fac_cells in heads_detail.csv comes from that n's own accumulation raster.
Curvature threshold at z = 1 by n (10, 20, 50, 100, 200): geometric 0.05212596423031779, 0.041860115941987616, 0.032214214073126246, 0.027829259634017944, 0.025409936904907227; laplacian 0.03256988525390625, 0.028232574462890625, 0.02327728271484375, 0.02020263671875, 0.01735687255859375. The full set per run is the curvature_threshold_value column.

## Sweep: totals, guardrails, unverified
- Runs: stage 1 336 completed / 0 failed; stage 2 128 completed / 0 failed. No setting crashed, timed out, or gave zero skeleton cells or zero heads.
- Parallelism: 12 cells at a time (each cell runs its scripts in sequence; peak about 0.7 GB per process in the pilot). Wall: pilot 149 s + stage 1 1320 s + stage-2 bases about 150 s + stage 2 845 s.
- Disk: out/opt 45 MB (CSVs), logs/opt 7.2 MB; per-run working rasters deleted. Kept: the stage-2 base rasters (filtered DEMs, curvature, GRASS outputs for n = 10, 20, 100, 200) in geonet_run/opt_work, 643 MB, so that any run can be reproduced.
- Stock outputs match their md5 sums; reference clone clean; ~/grassdata/geonet absent; no g.extension call; no field-head file read.
- New code edit in this part: EDIT 8 only (two environment overrides and a print line in pygeonet_defaults.py).
- Unverified: the cause of the rising laplacian standard deviation at n = 100 and 200 (hypothesis stated above, not tested); GRASS 8.3.2 against 7.8 and the newer library versions, as in parts 1 and 2; wall times are under load.
- Reminder for scoring: heads with geodesic_nan = 1 are skeleton cells in small edge basins that fast marching skipped, all of which the stock code reports as heads; n_heads_nan_geodesic counts them per run.
