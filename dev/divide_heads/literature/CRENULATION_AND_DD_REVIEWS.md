# Contour crenulation, drainage-density reviews, and the valley-scale problem

Added 21 November 2026 from the SW Wisconsin drainage-density project
(`~/Dropbox/Papers/InProgress/SW-Wisconsin_Drainage_Density/notes/`). The full reviews live
there; this note says why they matter here.

- `lit_drainage_density_thresholds.md`: how DEM studies handle the channel-initiation
  threshold (fixed A_C, slope-area break, A S^alpha, curvature, chi-z, hillslope length,
  spectra), DOI-checked.
- `lit_dd_classical_methods.md`: pre-DEM methods. Blue lines (USGS rules; first-order
  streams per mi^2 fell from 3.2 to 1.4 after the 1954 standards, Piedmont, Schneider and
  Goodlett 1962), contour crenulation (uppermost V-contour sharper than an angle, e.g.
  < 53 degrees, Oguchi 1997), field mapping, transect crossings
  (Dd = (pi/2) x crossings per unit line length).
- `lit_dd_lithology_caprock.md`: Dd vs. lithology, Dd ~ (K/D)^(1/(2m+1)), layered-lithology
  models, K-ratio inversions.
- `SYNTHESIS_dd_valley_heads.md`: synthesis and ways forward for both projects.

## Why crenulation matters for valley heads here

Contour crenulation is a valley-head finder read from map-view contour shape, the same
object as the divide arcs and tangential curvature. Its criterion is a dimensionless
angle, applied valley by valley from below, not a global area. Its failures are the
ones met here: dependence on contour interval and resolution, and it marks the valley
head, not the channel head.

## Threshold sensitivity of method=divides (from this repo's own sweep)

`dev/divides_heads_findings.md`, Mid Bailey Run 1 m, in Clubb's hull: T = 10000, 8000,
5000, 3000 m^2 gives 25, 33, 45, 68 heads (log-log slope -0.80), with precision flat near
0.51. Head count, and so any drainage density, follows T about as strongly as an
area-threshold network follows A_C (Dd ~ A_C^-0.45, Yang et al. 2024). The divides supply
structure, not scale.

## Proposals (untested)

1. Dimensionless crenulation angle along each flow path, measured over a window scaled
   to a local landscape length; head at the uppermost abrupt change, not at a fixed angle.
2. Tangential curvature normalized by a local length scale (C L_h, or C L_h^2 / R), with
   one threshold tested for transfer across the four sites and across 1-20 m.
3. Local valley scale from the spectral ridge-valley wavelength (Perron et al. 2008),
   T ~ c lambda^2, checked against the field-free T estimator and the
   first-tributary-junction stability idea.
