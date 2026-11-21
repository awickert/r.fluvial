# The landscape-contoured grid on Trout Creek

`../contoured_trout.py` builds `rivernetworkx.contoured`'s two grids on the
Trout Creek catchment (southeastern Minnesota, 45.29 km^2) from its
lidar-derived 5 m DEM, and writes `summary.txt` and the two figures here. The
script's header names every input and what it is for. Run of 21 November 2026.

## What was built

- **Grid 1, the network:** D8 flow paths on the pit-filled DEM from the 110
  DrEICH channel heads that LSDTopoTools had found in the basin, cut at heads
  and confluences: 219 segments, 14594 vertices.
- **Grid 2, the lines:** 61404 seeds, two beside each of 30702 divide pieces
  between the segments' basins, traced down the filled surface in 2 m steps.
  56371 arrived on the network, 5008 stalled, 12 left the surface, and 13 ran
  out of steps. Of the stalled, 4445 stopped on ground that the pit-filling
  had raised (flat to 1e-4).
- **The tree:** 10105481 points, in an order in which each comes before the
  one it passes to; one point passes off the map.

## What it shows

**The lines are mostly drainage pathways** (Andy, on seeing the figures: "I
believe that you primarily are finding the drainage pathways"). The arrived
lines' median length is 319 m and their 90th percentile 686 m; they come down
a hillside, gather along the foot of the slope or in an unchanneled valley,
and follow it to the network. The network here starts at channel heads, well
below where the valleys begin. For the lines to be hillslope lines, the
network has to reach up to the valley heads: see `../divide_heads/`
(`README.md`, `NOTE_two_locations.md`, `probe_valley_head.py`), where the
valley-head detector is the next build.

Of the divide pieces whose two lines both arrived, the two feet are on
different segments for 3561 of 27180: D8 divides between segment basins are
mostly not where true slope lines part.

## What the build changed in the library

Stalled lines on this DEM, as the tracer was corrected: 36391 (gradient
interpolated from the nodes, elevation on triangles), 22249 (gradient of the
triangles), 5008 (and a look round the point before stalling).

## Not done

The 1 m lidar (`Whitewater_1m_LiDAR_2008` in the `Whitewater` GRASS
location); widths along the lines; anything about the valley floor.
