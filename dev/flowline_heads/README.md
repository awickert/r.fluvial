# Do lines of steepest descent mark channel heads?

Andy's question (21 November 2026): the landscape-contoured grid shows
convergent flow paths by tracing them; could that be an independent way to
find channel or valley heads, and does it reproduce the field-mapped heads of
Clubb et al. (2014)?

## What is measured

`flowline_convergence.py` traces a line of steepest descent
(`rivernetworkx.contoured`) from every second cell center of a pit-filled DEM
and counts the lines through each cell. `head_profiles.py` then reads, along
the D8 flow path through each field head,

    R = (area whose lines pass through the cell) / (D8 drainage area of the cell)

D8 puts a whole upslope area through one cell whether or not the ground
gathers it; R is the share that true descent puts there too. Each script's
header defines every quantity and names every choice.

## Mid Bailey Run, Ohio (`mbr/`)

Inputs: the USGS 3DEP 1 m DEM (project OH_Statewide_Phase2_2020_B20, tile
x40y437; 2020 lidar, not the DEM of Clubb et al.), cut to 1799 x 2458 cells
around the 53 field heads of `Channel_head_coords.xlsx` (Edinburgh DataShare
10283/524). 1101931 lines: 929439 arrived on the stop network, 75004 stalled
(in the pilot, all on pit-filled ground), 97488 left the clip.

**Along the field heads' paths R dips above the head and returns to 1 at
it** (`mbr/head_profiles.png`; heads put on their paths within 10 m). Median R
by distance from the head: 0.37 at 30 to 50 m above, 0.43 at 10 to 30 m
above, 0.88 within 10 m, 0.98 at 10 to 30 m below, and 0.99 to 1.00 from
there down. Cells of the same D8 area drawn at random give 0.57, 0.65, 0.76,
0.89: the same direction, less than half the step.

**Head by head it is weaker.** Take the thread to start at the first cell
below which R (largest of the cell and its neighbors) stays at 0.5 or more
down to the stop network. That start is within 10 m of the field head on 0.30
of the 53 paths and within 30 m on 0.55, against 0.15 and 0.38 for same-area
cells; its median is 8 m above the head, and on a quarter of the paths it is
31 m or more above. The rank correlation between the drainage area at the
start and at the field head is 0.07 (0.32 with the share at 0.7).

`mbr/head_profiles.txt` has every row, for both ways of putting the heads on
their paths (10 and 20 m) and three shares (0.3, 0.5, 0.7).

## Reading it (hypotheses, not results)

- Near a crest the lines run side by side and D8 agrees with them (R near 1);
  in a hollow D8 funnels a sheet into one path while the lines stay spread
  (the dip); where the ground has a channel the lines become one thread
  (R = 1). If so, the top of the dip is a valley head and its bottom a
  channel head, both read from one profile without an area threshold.
- The share that defines a thread (0.5 here) is dimensionless but is still a
  choice, and the start it gives does not track the field heads' drainage
  areas from valley to valley. Whether that is noise in the start (one low
  cell far downstream moves it) or in the field positions is not settled.

## Not in the repository

`mbr/rasters.npz` (the four rasters; ignored by git, regenerate with
`flowline_convergence.py`, about 35 minutes) and the field-head coordinates.

## Trout Creek, Minnesota, 5 m (`trout/`)

The same trace on the basin-38 clip of the 5 m DEM (799850 lines; 741177
arrived, 27193 stalled, 31480 left), read along the flow paths through the 110
DrEICH channel heads. Two things limit it. The stop network (D8 area of 5e4
m^2 or more) already holds 100 of the 110 DrEICH heads, so nothing is read
below them. And at 5 m the dip is mostly not there: R stays near 1 for the
150 m above the heads, and on half the paths it is at 0.5 or more from the
head to the crest. With the share at 0.7 the thread starts a median of 425 m
above the DrEICH head, at a median D8 area of 1938 m^2 (quartiles 25 and
16006 m^2). `trout/head_profiles.txt` has every row.
