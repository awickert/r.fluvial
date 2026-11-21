# Design – contour-crenulation profile: valley heads read along the contour

*Thinking-piece, 21 November 2026, from the SW Wisconsin drainage-density project
(`~/Dropbox/Papers/InProgress/SW-Wisconsin_Drainage_Density`). Untested. Not a spec.
A candidate for `rivernetworkx` (e.g. `rivernetworkx.crenulation`) and, if it works,
for an r.fluvial module.*

## Why

Every valley-head method tried here so far either takes its scale from a threshold or
cannot refuse a valley:

- `method=divides` (divides + chi-z) keeps adding heads as the valley scale T falls,
  close to T^-1 from 10000 to 100 m^2 at Mid Bailey Run, with no plateau where T
  crosses the field heads' median D8 area (1369 m^2)
  (`dev/divide_heads/low_t_sweep.py`, `dev/divide_heads/results/low_t_sweep_mbr.csv`).
- Tangential curvature in `valleyheads` has a threshold in 1/length, so it does not
  transfer across resolution (README; `dev/valleyheads_trout/`).
- Perron's spectral method finds no ridge-valley peak on SW Wisconsin SRTM
  (`notes/spectral_wavelength_report.md` in the Wisconsin project).

A person looking at two 5 km windows of SW Wisconsin (Prairie du Chien-capped vs.
sandstone) sees the difference at once. Asked what it used, the description came down
to three features read off contours, none of which our methods measure:

1. **Crenulations per unit contour length, read along the contour** – how often each
   contour bends upslope into a valley.
2. **How far up the relief the crenulations reach** – on capped terrain, dissection
   stops partway up and the top tens of meters are smooth uplands; on sandstone, the
   crenulations continue to the crests. This is vertical structure, and it was the
   strongest cue.
3. **The form of the upper slope** – a tight stack of contours (a cliff) under a flat top
   vs. slopes graded to their crests.

Basin-averaged drainage density, threshold networks, and window spectra average over all
elevations; flow-path methods read down one line at a time. The eye reads across many
valleys at one elevation.

## The proposal

**Crenulation profile:** for each contour level (or each band of height above local base
level), measure the number of crenulations per kilometer of contour, where a crenulation
is an upslope-pointing V, counted by sign changes of contour curvature or by a V-angle
criterion (the classical method: Strahler; Morisawa 1957; Oguchi 1997 used < 53 degrees).
Plot it against elevation or normalized height.

- **No drainage-area threshold.** The criterion is a shape along the contour.
- **The valley-head level** is the elevation where crenulation density falls off: above
  it, contours no longer bend into valleys. Per valley, the uppermost crenulated contour
  is the classical crenulation valley head, which is a candidate valley head that can
  *refuse* a valley (no V, no valley), the property `method=divides` lacks.
- **A lithologic contact detector.** On flat-lying strata, a sharp drop in crenulation
  density at a consistent elevation should mark a caprock base.

## Open choices (each is a decision for Andy, not a default)

- How to count a crenulation: curvature sign changes vs. V-angle; any angle is a
  dimensionless threshold, but it still needs a value or a break-finding rule.
- Contour interval and smoothing relative to DEM resolution (the classical methods'
  known weakness: results depend on map scale and contour interval).
- Height datum: absolute elevation (for contacts on flat strata) vs. height above local
  base level (for valley heads).

## First test

Two 5 km type windows in Trempealeau County, WI (`figures/type_sites_pdc_vs_sandstone.png`
in the Wisconsin project; site B is being replaced by a site C because B's central ridge
may be capped). Prediction: the capped window loses crenulations near the top; the
sandstone window does not. Then the 1 m lidar sites here (Mid Bailey Run, Indian Creek,
Trout Creek, Trempealeau Hills) for resolution transfer, and a blind sort of unlabeled
windows as a check on expectation bias in the visual reading.

Related: `dev/divide_heads/literature/CRENULATION_AND_DD_REVIEWS.md`.
