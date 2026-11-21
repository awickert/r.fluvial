# GeoNet on Mid Bailey Run

GeoNet (github.com/passaH2O/GeoNet at e7e1bdb, 12 September 2020; Passalacqua
et al., 2010; Sangireddy et al., 2016) run on the same 1 m DEM clip as
`../flowline_convergence.py`, as an independent channel-head finder. It was
run by a subagent of the Claude session of 21 November 2026; `REPORT.md` is
that agent's log, `CHANGES.diff` every edit to GeoNet's code (three
library-compatibility fixes, parameter hooks that leave the stock path
untouched, and the GRASS step moved to a temporary location with the same
commands), and `runs.csv` the 24 runs. `grid/<run>.csv` are the heads of each
run at cell centers; `../mbr/geonet_compare.txt` scores them against the
field heads (`../geonet_compare.py`).

## Where the parameters came from

Not from the field heads. Passalacqua and Foufoula-Georgiou (2015,
doi:10.1002/2014WR016412) reran GeoNet on Clubb's landscapes with the
skeleton-thinning area at "200 m2 for all landscapes", the diffusion time
"fixed to 50", and the search box "to 30"; they give the curvature threshold
as the departure from Gaussian on the quantile-quantile plot, "usually located
at a value of the standard normal variate equal to 1", and say the Laplacian
"performs better in the presence of roads". The shipped code instead has a
thinning area of 3000 cells and a hardcoded threshold of mean + 1.5 standard
deviations. The grid crosses thinning area (200, 1000, 3000 m^2), curvature
(geometric, Laplacian), threshold (shipped, quantile-quantile at z = 1), and
the shipped cut on skeleton-component size (kept, removed).

## What it found

- **As shipped:** 20 heads, 6 in the field survey; recall 0.06 at 30 m.
- **At the authors' settings, Laplacian, component cut kept:** 109 heads, 47 in
  the survey (the survey has 53); recall 0.49 at 30 m and 0.62 at 50 m,
  precision 0.47 and 0.64. Geometric curvature: 130 heads, 36 in the survey,
  recall 0.30 and 0.43.
- **Across the 24 runs** recall at 30 m runs from 0.06 to 0.94 and the heads
  in the survey from 6 to 207. The runs with recall above 0.75 are all
  without the component cut and put 94 to 207 heads in a survey of 53.

**The weakness this shows, and that this project is trying to get past:**
GeoNet's answer at this site is set by parameters that a user has to choose.
The thinning area has, on the authors' own account, to be smaller than the
smallest channel-initiation area, which is the quantity being sought; and the
component cut, which the README of the code calls preliminary, moves the
count by an order of magnitude. Its quantile-quantile curvature threshold is
the part that the landscape supplies (0.0322 per m geometric, 0.0233
Laplacian; `qq_curvature.png`).
