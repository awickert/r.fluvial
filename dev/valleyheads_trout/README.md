# Valley heads on Trout Creek: the 1 m marker on a 5 m DEM

`../valleyheads_trout.py` runs `rivernetworkx.valleyheads` on the Trout Creek
catchment (southeastern Minnesota, 45.29 km^2) from its lidar-derived 5 m DEM
and writes `summary.txt` and `sweep.csv` here. The script's header names every
input and what it is for. Run of 21 November 2026.

## The port is exact

`rivernetworkx.valleyheads` is the tangential-curvature marker of
`../divide_heads/transition_zone.py`, the one that sat on the slope-area
rollover at four 1 m lidar sites (`../divide_heads/results/PROCESS_DOMAINS.md`).
On a 700 x 700 cell window of this DEM, at the prototype's parameters counted
in cells, the two give the same tangential curvature at every node (largest
difference 0), the same profile for all 648 valleys, and the same head for all
648 at each of three thresholds (0.10, 0.03, and 0.01 per m; the prototype
finds 0, 3, and 108 heads).

## What the sweep found

**The threshold of 0.10 per m does not carry over.** With the prototype's
lengths in meters it finds a head on 42 of 2233 valleys; with them in cells of
this DEM, on none. The reason is in the curvature itself: over the basin's
cells its 99.9th percentile is 0.092 per m (smoothing 1.5 m), and its median
at the 110 DrEICH channel heads is 0.0225 per m.

**No threshold marks a scale.** As the threshold falls from 0.10 to 0 per m
(T = 5000 m^2, lengths in meters), the median drainage area of the heads falls
from 35350 to 175 m^2 without a plateau, and it moves with the valley scale T
and with both lengths as well. The curvature's median rises steadily with
drainage area, so a threshold on it is a threshold on area by another name.

**The two checks pull apart.** On 19 of the 72 rows every DrEICH head has a
valley head upstream and no valley head lies below a DrEICH head; all 19 have
a threshold of 0.003 per m or under, and on them the share of heads in the
four-site band of 1e3 to 4e3 m^2 is at most 0.45. The largest share in the band in the whole table is 0.75, on
a row that puts a valley head above 0.30 of the DrEICH heads.

Read `summary.txt` for all 72 rows and the definitions of its columns.

## What it means for the grid

`../contoured_trout_valleyheads/` is the contoured grid rebuilt from one row
(threshold 0.003 per m; 2204 heads). That row was picked because it passes
the first check, so it illustrates what valley-head starts do to the grid and
is not a result: the arrived lines' median length is 68 m against 319 m from
the DrEICH heads, and 1311 of 362512 lines stall against 5008 of 61404.

A valley head for this grid needs a criterion that carries its own scale.
`../flowline_heads/` tries one: where lines of steepest descent gather into a
single thread.
