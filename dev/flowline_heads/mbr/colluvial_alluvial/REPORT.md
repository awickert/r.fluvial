STATUS: COMPLETE

# Colluvial-to-alluvial transition below the 50/50 heads, Mid Bailey Run, 2 m smoothing

Started 22 November 2026. Scripts: `dev/flowline_heads/ca_*.py`. Outputs: this directory;
the negative control on the synthetic landscape in `synthetic/`. Every number below is
pasted from a script's output (the `.txt` files beside this report hold the whole output).

## What now exists

- `heads.csv`: all 18615 heads of the 50/50 line on the 2 m smoothing, each with its
  attributes; nothing removed. A proposed working subset of 2488 (`tip8 = 1` and
  `stays3 = 1`).
- `profiles.npz`: the long profile through every head, crest to the first cell of
  A >= 5e4 m^2 (2620277 cells in all), with distance, elevation on the smoothed pit-filled
  DEM and on the raw DEM, D8 area, a_line, slope, chi, chi_D and F.
- `transition.csv`, `slope_area_stack_*.csv`, `field_heads_*.csv`, `astar_*.csv`,
  `arch_*.npy`: the per-profile and stacked measurements; `transition.txt` is the whole
  printed output with every definition.
- `synthetic/`: the same files from the same code on `uniform_dep0`, the landscape with no
  colluvial process.
- Figures: `heads_map.png`, `profiles_examples.png`, `slope_area_stack.png`,
  `chi_elevation.png`, here and in `synthetic/`.

What they show, in one paragraph: the stacked slope-area relation of the reaches below
the heads has a break at A* = 9976 to 11247 m^2 on Mid Bailey Run, with theta 0.03 to
0.15 at smaller areas and 0.55 to 0.71 at larger ones, at every choice tried and in both
sets of heads; the control returns theta 0.46 to 0.52 on the large-area side and an A*
that follows the edge of the search (1778, 1991 to 2233, 5024 m^2 as A_LO goes 1000, 500,
2000 at the default slope window; 889 to 5024 m^2 over all choices). The per-profile split of elevation against chi or chi_D does not find a
transition: it sits at the least allowed distance below the head in the control and
moves with that distance in both landscapes. All 51 field heads that lie on a reach are
upstream of the A* cell (median 66.1 m along the path); they sit a median of 7.07 m below
the 50/50 head.

## Log (appended as the work goes)

- Read `chi_diffusion.py`, `chi_diffusion_smoothed.py`, `head_profiles.py`,
  `hillslope_channel_split.py`, `flowline_convergence.py` (docstring),
  `dev/synthetic_landlab/chi_diffusion_map.py`, `chi_diffusion_known.py`; looked at
  `zero_curvature/chi_diffusion_contours.png` (panel "smoothing 2 m": a dense feathery
  network, many short spurs on the valley sides, reaching above the field heads).
- `ca_heads_profiles.py` written and run on the 2 m smoothing (8 s). Whole output:
  `heads_profiles.txt`; per-head table `heads.csv`; profiles `profiles.npz`.
- Anomaly followed: under the D8 donor rule the median head has a D8 area of 75 m^2 but an
  a_line of 784 m^2. The thread of traced lines and the D8 path are different cells, so
  the side cells of a thread (large a_line, small D8 area, no fluvial D8 donor) all count
  as heads. Two attributes added to tell them apart without removing anything: `tip8`
  (no higher fluvial 8-neighbor) and `stays3` (the path stays fluvial when a_line is the
  3 x 3 largest). Pasted from `heads_profiles.txt`:

```
MASKS (cells of 4421942)
  fluvial, F >= 1/2: 118771 (0.0269 of the DEM)
  fluvial with no fluvial D8 donor: 20336
    of these, their own receiver (edge or pit): 5
    of these, with a receiver and >= 50 m inside the DEM = HEADS: 18615
  for comparison only, the largest-donor rule (fluvial; donor of largest area not fluvial or absent; with a receiver; inside): 19761

PROFILES: 18615; cells in all 2620277 (unique cells 840762). Length in cells: min 2, median 132, max 426
HEADS: 18615. Percentiles over heads: 10th, 25th, median, 75th, 90th.
  A_d8           10.0       29.0       75.0      212.0      527.0
  a_line        176.0      330.0      784.0     2640.0     7592.0
  F               0.5        0.5        0.6        0.8        0.9
  z             220.5      227.9      243.6      261.1      271.7
  L_crest         8.8       22.4       55.7       85.6      112.2
  L_down         14.5       41.9       95.8      160.6      220.8
  L_fluv          2.8        7.1       25.6       87.6      151.7
  n_gap           0.0        0.0        2.0       10.0       23.0
  reaches A_STOP: 17680; leaves the DEM first: 935
  stays = 1 (fluvial all the way to A_STOP): 7838; stays = 0: 10777
  the head is the only fluvial cell of its run (the receiver has F < 1/2): 953
  L_fluv [m] at least 5, 10, 20, 50, 100: 15305 12597 10155 6958 3995
  reaches and L_gap [m] at most 0, 2, 5, 10, 20: 7838 9263 11006 13003 15259
  tip8 = 1: 3805 (of which with no fluvial neighbor at all: 471); tip8 = 0: 14810
  stays3 = 1: 14061
  cross-table, heads: tip8 & stays 1009; tip8 & stays3 2488; tip8 & reaches 3560; tip8 & stays3 & L_down >= 50 m: 1558
  tip8 & stays3 (2488): A_d8 [m^2] 46.4 153 358 637 1.04e+03; a_line / A_d8 0.109 0.239 0.609 2.28 17.4; L_down [m] 7.78 25.3 83.5 163 220
  tip8 = 0 (14810): A_d8 [m^2] 9 23 61 125 284; a_line / A_d8 1.18 5.24 24.3 127 532; L_down [m] 15.1 42.4 94.1 155 214
  profile cells raised by pit filling by more than 1 mm: 0.0301 of all profile cells; 0.0456 of those below a head
wrote dev/flowline_heads/mbr/colluvial_alluvial/heads.csv and profiles.npz
```
- `ca_transition.py` written; run on Mid Bailey Run (`transition.txt`, about 5 min) and on
  the control (`synthetic/transition.txt`). `ca_figures.py` written; figures made and
  looked at.
- Dead end: the strict `stays` (every D8-path cell F >= 1/2) keeps 7838 heads but drops
  line tips whose D8 path runs one cell beside the thread; `stays3` replaces it in the
  proposed set. `stays` is still in `heads.csv`.
- Dead end: taking the stack break's smallest area from the data (the bin of largest
  median slope) picked the hump of thread-side cells at A = 44 m^2 (all set) and 75 m^2
  (proposed set) on Mid Bailey Run. Replaced by a stated A_LO = 1000 m^2, run at 500 and
  2000 too.
- Dead end, and the main negative result: the two-line split of elevation against chi or
  chi_D per profile. It returns a split on every profile of the control as well, and in
  both landscapes the split sits near the least allowed distance below the head (see
  below).

## Measurements

All pasted from `heads_profiles.txt`, `transition.txt` and `synthetic/transition.txt`.
Percentile lists are 10th, 25th, median, 75th, 90th over the profiles (or field heads)
named on the line.

### 1. Heads (Mid Bailey Run, 2 m smoothing, l_c = 100 m)

Rule: a cell with F >= 1/2 and a D8 receiver, none of whose D8 donors (all of them) has
F >= 1/2, at least 50 m inside the DEM. Counts are in the block pasted in the log above:
18615 heads. PROPOSAL for the working subset: `tip8 = 1 and stays3 = 1`, 2488 heads (no
higher fluvial 8-neighbor, so an upper end of the line as drawn; path fluvial to
A >= 5e4 m^2 when a_line is the 3 x 3 largest). Everything below is run on both.

### 2. Stacked slope against area, proposed set, Mid Bailey Run

```
    columns: bin of D8 area [m^2]; cells; median area [m^2]; slope 25th, median, 75th; theta to the next bin; median k_sn
           1-2             14         1  0.0007 0.0016 0.0172   -3.18  0.0000
           2-3             26         3  0.0173 0.0517 0.0986   -0.67  0.0022
           3-6             42         5  0.0396 0.0727 0.1824   -0.92  0.0044
           6-10            90         7  0.0352 0.0992 0.2147    0.16  0.0073
          10-18           149        13  0.0392 0.0897 0.1688   -0.60  0.0088
          18-32           180        26  0.0430 0.1363 0.2246   -1.05  0.0191
          32-56           550        44  0.0703 0.2370 0.3384   -0.07  0.0432
          56-100         1356        75  0.1423 0.2463 0.3465    1.10  0.0637
         100-178         1326       132  0.0479 0.1332 0.2547    0.69  0.0454
         178-316         2157       248  0.0312 0.0861 0.2467   -1.00  0.0416
         316-562         5173       445  0.0439 0.1543 0.2710   -0.46  0.0997
         562-1000        7559       761  0.0642 0.1976 0.3009   -0.20  0.1705
        1000-1778        7674      1310  0.0783 0.2206 0.3187    0.03  0.2535
        1778-3162        5674      2300  0.0636 0.2169 0.3192    0.18  0.3356
        3162-5623        3790      4222  0.0595 0.1950 0.2803    0.07  0.4237
        5623-10000       4026      7452  0.1228 0.1875 0.2583    0.43  0.5466
       10000-17783       3663     13488  0.0877 0.1454 0.1891    0.57  0.5638
       17783-31623       3156     24448  0.0595 0.1034 0.1309    0.78  0.5592
       31623-56234       1982     38742  0.0508 0.0721 0.0898    0.62  0.4954
       56234-100000       152     76206  0.0389 0.0474 0.0618    0.85  0.4621
      100000-177828       171    124234  0.0184 0.0313 0.0417    2.23  0.3944
      177828-316228        59    218663  0.0044 0.0089 0.0134    0.11  0.1478
      316228-562341        59    415134  0.0021 0.0082 0.0148   -0.01  0.2089
      562341-1000000       51    662123  0.0039 0.0083 0.0114   -0.00  0.2507
     1000000-1778279       39   1152410  0.0035 0.0083 0.0108    0.58  0.3310
     1778279-3162278       24   2289820  0.0022 0.0056 0.0072     nan  0.3393
    STACK BREAK: A_LO = 1000 m^2; cells from there to A_STOP: 29942; one line: theta 0.24, RMS 0.565 (log10 slope); two joined lines: A* = 11220 m^2, theta 0.10 for A < A*, 0.63 for A > A*, RMS 0.562
    STACK BREAK: A_LO = 500 m^2; cells from there to A_STOP: 38857; one line: theta 0.17, RMS 0.561 (log10 slope); two joined lines: A* = 9976 m^2, theta 0.04 for A < A*, 0.63 for A > A*, RMS 0.558
    STACK BREAK: A_LO = 2000 m^2; cells from there to A_STOP: 21016; one line: theta 0.29, RMS 0.579 (log10 slope); two joined lines: A* = 10024 m^2, theta 0.03 for A < A*, 0.62 for A > A*, RMS 0.576
```

The same for the all set (break lines only):

```
    STACK BREAK: A_LO = 1000 m^2; cells from there to A_STOP: 42653; one line: theta 0.26, RMS 0.592 (log10 slope); two joined lines: A* = 11220 m^2, theta 0.14 for A < A*, 0.65 for A > A*, RMS 0.590
    STACK BREAK: A_LO = 500 m^2; cells from there to A_STOP: 62196; one line: theta 0.21, RMS 0.571 (log10 slope); two joined lines: A* = 11194 m^2, theta 0.12 for A < A*, 0.68 for A > A*, RMS 0.569
    STACK BREAK: A_LO = 2000 m^2; cells from there to A_STOP: 27772; one line: theta 0.30, RMS 0.613 (log10 slope); two joined lines: A* = 11247 m^2, theta 0.09 for A < A*, 0.68 for A > A*, RMS 0.610
```

Control (stream power and diffusion only; known k_s = 0.266073, from
`dev/synthetic_landlab/runs/uniform_dep0/chi_diffusion_known.txt`), proposed set:

```
    columns: bin of D8 area [m^2]; cells; median area [m^2]; slope 25th, median, 75th; theta to the next bin; median k_sn
           3-6             13         4  0.0585 0.0754 0.0995   -0.17  0.0042
           6-10             5         8  0.0778 0.0847 0.0956    0.99  0.0067
          10-18             8        12  0.0461 0.0567 0.0703   -0.35  0.0056
          18-32            17        24  0.0575 0.0722 0.0859   -0.27  0.0102
          32-56            66        48  0.0752 0.0870 0.1029   -0.34  0.0177
          56-100          151        72  0.0854 0.0996 0.1168   -0.34  0.0252
         100-178          276       156  0.0879 0.1299 0.2484   -1.08  0.0466
         178-316          909       228  0.1286 0.1958 0.2648   -0.14  0.0901
         316-562          241       416  0.1294 0.2130 0.2958   -0.29  0.1300
         562-1000         280       768  0.2288 0.2543 0.2752    0.49  0.2265
        1000-1778         244      1330  0.1807 0.1940 0.2101    0.40  0.2346
        1778-3162         291      2484  0.1407 0.1511 0.1625    0.49  0.2449
        3162-5623         384      4386  0.1073 0.1142 0.1228    0.48  0.2521
        5623-10000        581      7688  0.0815 0.0872 0.0949    0.50  0.2578
       10000-17783        723     13624  0.0614 0.0656 0.0706    0.51  0.2613
       17783-31623        524     23310  0.0456 0.0498 0.0540    0.51  0.2632
       31623-56234        444     40202  0.0357 0.0377 0.0400    0.51  0.2642
       56234-100000        47     78652  0.0243 0.0268 0.0283    0.57  0.2648
      100000-177828        29    108880  0.0209 0.0222 0.0231    0.50  0.2652
      177828-316228        58    238588  0.0140 0.0150 0.0162    0.53  0.2657
      316228-562341        34    412156  0.0108 0.0112 0.0124    0.52  0.2659
      562341-1000000        3    787976  0.0080 0.0080 0.0081     nan  0.2660
    STACK BREAK: A_LO = 1000 m^2; cells from there to A_STOP: 3187; one line: theta 0.48, RMS 0.060 (log10 slope); two joined lines: A* = 1778 m^2, theta 0.19 for A < A*, 0.49 for A > A*, RMS 0.060
    STACK BREAK: A_LO = 500 m^2; cells from there to A_STOP: 3517; one line: theta 0.46, RMS 0.074 (log10 slope); two joined lines: A* = 1991 m^2, theta 0.32 for A < A*, 0.49 for A > A*, RMS 0.072
    STACK BREAK: A_LO = 2000 m^2; cells from there to A_STOP: 2896; one line: theta 0.49, RMS 0.054 (log10 slope); two joined lines: A* = 5024 m^2, theta 0.45 for A < A*, 0.50 for A > A*, RMS 0.054
```

### 3. Per profile: chi-elevation two-line split, EXCESS, ARCH, log slope-log area, slope thresholds

Mid Bailey Run, proposed set:

```
 (a) per profile, (b), (c)
  proposed, z against chi: 1603 of 2488 profiles have a reach long enough for two lines
    split below the head [m] (10th 25th median 75th 90th): 22.5 25 33.2 53.4 77.1; as a share of the reach: 0.142 0.195 0.291 0.45 0.616
    D8 area at the split [m^2]: 1.33e+03 2.54e+03 6.48e+03 1.58e+04 2.84e+04
    RATIO upper / lower slope: 0.17 0.286 0.473 0.779 1.48; share of profiles with RATIO > 1: 0.17; > 1.5: 0.10; > 2: 0.08; < 1/1.5: 0.68; < 1/2: 0.54
    GAIN: 0.546 0.695 0.847 0.938 0.974
    RMS misfit [m], one line: 0.168 0.361 0.914 1.7 2.62; two lines: 0.0726 0.16 0.304 0.506 0.77; one line over the drop: 0.0218 0.0354 0.0564 0.0852 0.127
    EXCESS at the head over the drop (1603 profiles): -1.4 -0.693 -0.28 -0.0319 0.215; share > 0: 0.22; > 0.1: 0.14; < -0.1: 0.67
  proposed, z against chi_D: 1603 of 2488 profiles have a reach long enough for two lines
    split below the head [m] (10th 25th median 75th 90th): 23.2 25.8 38.8 61.8 87.3; as a share of the reach: 0.165 0.222 0.333 0.482 0.628
    D8 area at the split [m^2]: 1.3e+03 2.86e+03 7.48e+03 1.77e+04 2.96e+04
    RATIO upper / lower slope: 0.242 0.416 0.66 1.06 2.08; share of profiles with RATIO > 1: 0.28; > 1.5: 0.14; > 2: 0.10; < 1/1.5: 0.50; < 1/2: 0.33
    GAIN: 0.517 0.645 0.784 0.892 0.951
    RMS misfit [m], one line: 0.159 0.332 0.699 1.28 2.06; two lines: 0.0734 0.162 0.292 0.492 0.727; one line over the drop: 0.0178 0.0285 0.0445 0.0746 0.111
    EXCESS at the head over the drop (1603 profiles): -0.9 -0.403 -0.0896 0.0887 0.297; share > 0: 0.38; > 0.1: 0.23; < -0.1: 0.49
  proposed, log slope_w against log A per profile: 1603 of 2488 profiles (reach long enough, and at least 4 distinct areas)
    theta, one line: 0.0419 0.177 0.314 0.438 0.643; above the split: -0.296 -0.0563 0.0969 0.262 0.575; below: -0.298 0.179 0.493 0.81 1.28; split below the head [m]: 25.8 33.7 53.8 83.1 139; D8 area there [m^2]: 1.82e+03 4.89e+03 1.17e+04 2.44e+04 3.23e+04
  proposed, slope_w stays below 0.20: 2488 of 2488 profiles have such a cell; at the head already: 1164; distance below the head [m]: 0 0 5.66 57 96.2; D8 area there [m^2]: 77 259 896 8.05e+03 1.52e+04
  proposed, slope_w stays below 0.10: 2429 of 2488 profiles have such a cell; at the head already: 841; distance below the head [m]: 0 0 27.4 121 178; D8 area there [m^2]: 114 337 2.72e+03 2.77e+04 3.57e+04
  proposed, slope_w stays below 0.05: 1663 of 2488 profiles have such a cell; at the head already: 445; distance below the head [m]: 0 0 24.8 102 195; D8 area there [m^2]: 150 385 2.29e+03 2.04e+04 4.18e+04
  proposed, slope_w stays below 0.03: 1104 of 2488 profiles have such a cell; at the head already: 213; distance below the head [m]: 0 4.41 29.3 84.8 182; D8 area there [m^2]: 197 495 3.41e+03 1.84e+04 3.16e+04
  proposed, ARCH in chi (1603 profiles), bins from the last cell (left) to the head (right): -0.024 -0.006 +0.008 +0.029 +0.042 +0.038 +0.016 -0.013 -0.059 -0.131
  proposed, ARCH in chi_D (1603 profiles), bins from the last cell (left) to the head (right): -0.007 -0.004 -0.001 +0.008 +0.017 +0.024 +0.017 -0.000 -0.026 -0.073
```

Mid Bailey Run, all set:

```
 (a) per profile, (b), (c)
  all, z against chi: 13532 of 18615 profiles have a reach long enough for two lines
    split below the head [m] (10th 25th median 75th 90th): 22.5 25 31.1 56 92; as a share of the reach: 0.151 0.21 0.317 0.467 0.621
    D8 area at the split [m^2]: 1.52e+03 4.48e+03 1.06e+04 2.31e+04 3.4e+04
    RATIO upper / lower slope: 0.126 0.249 0.495 0.879 1.96; share of profiles with RATIO > 1: 0.21; > 1.5: 0.12; > 2: 0.10; < 1/1.5: 0.63; < 1/2: 0.51
    GAIN: 0.459 0.628 0.807 0.925 0.972
    RMS misfit [m], one line: 0.204 0.366 0.772 1.63 2.84; two lines: 0.0884 0.183 0.322 0.53 0.825; one line over the drop: 0.023 0.0352 0.0601 0.0983 0.141
    EXCESS at the head over the drop (13532 profiles): -1.9 -0.86 -0.318 -0.0399 0.309; share > 0: 0.22; > 0.1: 0.16; < -0.1: 0.70
  all, z against chi_D: 13532 of 18615 profiles have a reach long enough for two lines
    split below the head [m] (10th 25th median 75th 90th): 22.9 25.4 34.8 61.5 97.1; as a share of the reach: 0.162 0.227 0.339 0.489 0.641
    D8 area at the split [m^2]: 1.43e+03 4.66e+03 1.13e+04 2.35e+04 3.41e+04
    RATIO upper / lower slope: 0.167 0.342 0.628 1.04 2.44; share of profiles with RATIO > 1: 0.27; > 1.5: 0.15; > 2: 0.12; < 1/1.5: 0.53; < 1/2: 0.39
    GAIN: 0.434 0.608 0.766 0.887 0.951
    RMS misfit [m], one line: 0.202 0.352 0.711 1.43 2.39; two lines: 0.0927 0.185 0.326 0.549 0.9; one line over the drop: 0.0212 0.0317 0.0535 0.0912 0.133
    EXCESS at the head over the drop (13532 profiles): -1.33 -0.567 -0.195 0.0597 0.378; share > 0: 0.30; > 0.1: 0.22; < -0.1: 0.59
  all, log slope_w against log A per profile: 13532 of 18615 profiles (reach long enough, and at least 4 distinct areas)
    theta, one line: 0.015 0.118 0.258 0.424 0.648; above the split: -0.124 -0.0135 0.0477 0.164 0.353; below: -0.421 0.0871 0.478 0.842 1.45; split below the head [m]: 25.4 32.9 52.6 89.5 146; D8 area there [m^2]: 2.32e+03 6.66e+03 1.46e+04 2.71e+04 3.58e+04
  all, slope_w stays below 0.20: 18573 of 18615 profiles have such a cell; at the head already: 9114; distance below the head [m]: 0 0 2.41 50.7 91.7; D8 area there [m^2]: 13 64 444 8.44e+03 1.56e+04
  all, slope_w stays below 0.10: 18081 of 18615 profiles have such a cell; at the head already: 4974; distance below the head [m]: 0 0 47.8 112 168; D8 area there [m^2]: 27 212 1.04e+04 2.83e+04 3.57e+04
  all, slope_w stays below 0.05: 12066 of 18615 profiles have such a cell; at the head already: 2431; distance below the head [m]: 0 7.66 54.8 120 187; D8 area there [m^2]: 34 472 1.06e+04 2.86e+04 4.43e+04
  all, slope_w stays below 0.03: 7928 of 18615 profiles have such a cell; at the head already: 1162; distance below the head [m]: 0 14.4 57.7 126 196; D8 area there [m^2]: 46.7 1.12e+03 1.1e+04 2.68e+04 3.49e+04
  all, ARCH in chi (13532 profiles), bins from the last cell (left) to the head (right): -0.018 -0.004 +0.005 +0.020 +0.028 +0.023 +0.009 -0.008 -0.053 -0.191
  all, ARCH in chi_D (13532 profiles), bins from the last cell (left) to the head (right): -0.010 -0.002 +0.000 +0.008 +0.017 +0.018 +0.012 +0.001 -0.025 -0.145
```

Control, proposed set:

```
 (a) per profile, (b), (c)
  proposed, z against chi: 568 of 835 profiles have a reach long enough for two lines
    split below the head [m] (10th 25th median 75th 90th): 20.8 21.7 22.5 23.3 26.6; as a share of the reach: 0.0935 0.122 0.18 0.284 0.404
    D8 area at the split [m^2]: 3.8e+03 8.16e+03 1.4e+04 2.27e+04 3.38e+04
    RATIO upper / lower slope: 0.407 0.503 0.614 0.771 0.973; share of profiles with RATIO > 1: 0.02; > 1.5: 0.00; > 2: 0.00; < 1/1.5: 0.61; < 1/2: 0.25
    GAIN: 0.515 0.691 0.792 0.875 0.972
    RMS misfit [m], one line: 0.0244 0.0875 0.15 0.237 0.345; two lines: 0.0154 0.0336 0.0584 0.0888 0.113; one line over the drop: 0.00164 0.00815 0.0191 0.0394 0.0639
    EXCESS at the head over the drop (568 profiles): -0.535 -0.315 -0.158 -0.0762 -0.0142; share > 0: 0.02; > 0.1: 0.00; < -0.1: 0.69
  proposed, z against chi_D: 568 of 835 profiles have a reach long enough for two lines
    split below the head [m] (10th 25th median 75th 90th): 20.8 21.7 22.5 23.3 25; as a share of the reach: 0.0934 0.12 0.174 0.272 0.393
    D8 area at the split [m^2]: 2.91e+03 7.67e+03 1.35e+04 2.17e+04 3.37e+04
    RATIO upper / lower slope: 0.469 0.599 0.78 1.07 1.2; share of profiles with RATIO > 1: 0.33; > 1.5: 0.00; > 2: 0.00; < 1/1.5: 0.35; < 1/2: 0.12
    GAIN: 0.548 0.643 0.752 0.84 0.906
    RMS misfit [m], one line: 0.0269 0.0668 0.113 0.163 0.227; two lines: 0.013 0.0339 0.0516 0.0773 0.101; one line over the drop: 0.00267 0.00638 0.0107 0.0251 0.0503
    EXCESS at the head over the drop (568 profiles): -0.356 -0.19 -0.0765 0.025 0.0634; share > 0: 0.34; > 0.1: 0.01; < -0.1: 0.43
  proposed, log slope_w against log A per profile: 568 of 835 profiles (reach long enough, and at least 4 distinct areas)
    theta, one line: 0.14 0.2 0.288 0.373 0.474; above the split: 0.0691 0.0843 0.121 0.251 0.445; below: 0.434 0.441 0.465 0.535 0.561; split below the head [m]: 20.8 22.5 28.5 63.5 92.8; D8 area there [m^2]: 6.83e+03 9.82e+03 1.71e+04 2.43e+04 3.65e+04
  proposed, slope_w stays below 0.20: 835 of 835 profiles have such a cell; at the head already: 588; distance below the head [m]: 0 0 0 2.83 12; D8 area there [m^2]: 49.6 80 172 272 902
  proposed, slope_w stays below 0.10: 835 of 835 profiles have such a cell; at the head already: 314; distance below the head [m]: 0 0 2 10 34.1; D8 area there [m^2]: 56 144 388 6.32e+03 1.1e+04
  proposed, slope_w stays below 0.05: 835 of 835 profiles have such a cell; at the head already: 7; distance below the head [m]: 2 6 35.8 84.1 122; D8 area there [m^2]: 1.36e+04 1.82e+04 2.37e+04 3.64e+04 1.26e+05
  proposed, slope_w stays below 0.03: 722 of 835 profiles have such a cell; at the head already: 1; distance below the head [m]: 5.69 20.5 78.9 146 203; D8 area there [m^2]: 1.49e+04 2.12e+04 4.66e+04 7.08e+04 2.14e+05
  proposed, ARCH in chi (568 profiles), bins from the last cell (left) to the head (right): -0.007 -0.003 -0.000 +0.002 +0.005 +0.008 +0.007 +0.006 +0.002 -0.117
  proposed, ARCH in chi_D (568 profiles), bins from the last cell (left) to the head (right): -0.002 -0.001 -0.000 +0.001 +0.002 +0.003 +0.004 +0.003 +0.003 -0.063
```

Control, all set:

```
 (a) per profile, (b), (c)
  all, z against chi: 1702 of 2385 profiles have a reach long enough for two lines
    split below the head [m] (10th 25th median 75th 90th): 20.8 21.7 22.5 25 26.6; as a share of the reach: 0.0959 0.13 0.195 0.294 0.417
    D8 area at the split [m^2]: 4.58e+03 7.23e+03 1.32e+04 2.35e+04 3.73e+04
    RATIO upper / lower slope: 0.271 0.452 0.597 0.731 0.864; share of profiles with RATIO > 1: 0.01; > 1.5: 0.00; > 2: 0.00; < 1/1.5: 0.63; < 1/2: 0.33
    GAIN: 0.526 0.66 0.773 0.875 0.966
    RMS misfit [m], one line: 0.0671 0.114 0.175 0.282 0.501; two lines: 0.0275 0.0524 0.0791 0.107 0.142; one line over the drop: 0.00585 0.0115 0.0246 0.0488 0.0907
    EXCESS at the head over the drop (1702 profiles): -0.81 -0.391 -0.191 -0.106 -0.0548; share > 0: 0.01; > 0.1: 0.00; < -0.1: 0.76
  all, z against chi_D: 1702 of 2385 profiles have a reach long enough for two lines
    split below the head [m] (10th 25th median 75th 90th): 20.8 21.7 22.5 25 26.6; as a share of the reach: 0.0964 0.13 0.193 0.291 0.409
    D8 area at the split [m^2]: 4.19e+03 6.9e+03 1.28e+04 2.3e+04 3.72e+04
    RATIO upper / lower slope: 0.32 0.527 0.71 0.908 1.08; share of profiles with RATIO > 1: 0.17; > 1.5: 0.00; > 2: 0.00; < 1/1.5: 0.43; < 1/2: 0.22
    GAIN: 0.446 0.602 0.727 0.831 0.914
    RMS misfit [m], one line: 0.0361 0.0759 0.127 0.207 0.356; two lines: 0.0217 0.0423 0.0665 0.0949 0.124; one line over the drop: 0.0031 0.00712 0.0153 0.0365 0.0737
    EXCESS at the head over the drop (1702 profiles): -0.55 -0.26 -0.118 -0.0372 0.0309; share > 0: 0.17; > 0.1: 0.01; < -0.1: 0.55
  all, log slope_w against log A per profile: 1702 of 2385 profiles (reach long enough, and at least 4 distinct areas)
    theta, one line: 0.109 0.175 0.268 0.36 0.431; above the split: 0.0532 0.0724 0.099 0.162 0.312; below: 0.434 0.442 0.495 0.546 0.568; split below the head [m]: 21.7 22.5 26.6 50 77.5; D8 area there [m^2]: 5.52e+03 8.55e+03 1.56e+04 2.42e+04 3.86e+04
  all, slope_w stays below 0.20: 2384 of 2385 profiles have such a cell; at the head already: 1938; distance below the head [m]: 0 0 0 0 5.9; D8 area there [m^2]: 20 60 128 212 395
  all, slope_w stays below 0.10: 2384 of 2385 profiles have such a cell; at the head already: 1026; distance below the head [m]: 0 0 2 12 32; D8 area there [m^2]: 24 96 368 6.25e+03 9.41e+03
  all, slope_w stays below 0.05: 2384 of 2385 profiles have such a cell; at the head already: 79; distance below the head [m]: 2 4.83 39.5 84.8 121; D8 area there [m^2]: 7.5e+03 1.55e+04 2.34e+04 2.93e+04 4.79e+04
  all, slope_w stays below 0.03: 2004 of 2385 profiles have such a cell; at the head already: 16; distance below the head [m]: 6.83 30.4 83.1 144 206; D8 area there [m^2]: 1.36e+04 1.98e+04 4.02e+04 6.42e+04 1.09e+05
  all, ARCH in chi (1702 profiles), bins from the last cell (left) to the head (right): -0.010 -0.004 -0.000 +0.003 +0.007 +0.010 +0.010 +0.008 +0.005 -0.140
  all, ARCH in chi_D (1702 profiles), bins from the last cell (left) to the head (right): -0.005 -0.003 -0.000 +0.001 +0.003 +0.005 +0.006 +0.006 +0.005 -0.101
```

### 4. Field heads, and where A* is

```
 (d) field heads
  all: field heads 53; put on a reach (a reach cell within 10 m): 51; above every 50/50 head near them (only a crest-to-head cell within 10 m): 2; not used: 0
    for the 51 on a reach: distance moved [m]: 0.707 0.707 1.58 4.05 6.04; profiles through the snapped cell: 1 1 2 3 6
    D8 area at the field head [m^2]: 53 141 495 1.02e+03 1.77e+03; at the 50/50 head of the LONGEST profile: 52 92 314 493 830; ratio of the two: 1 1.03 1.42 2.28 4.35
    LONGEST profile: field head below the 50/50 head [m]: 0 1.41 7.07 19.7 30; within 10, 20, 30 m of it: 0.57 0.75 0.90
      chi_D split minus field head along the path [m] (51 with a split; + is downstream of the field head): 11.7 18.5 26 63.9 91.6; |.| within 10, 20, 30 m: 0.08 0.31 0.59
    SHORTEST profile: field head below the 50/50 head [m]: -46.4 -16.1 1.41 4.33 9.9; within 10, 20, 30 m of it: 0.90 1.00 1.00
      chi_D split minus field head along the path [m] (47 with a split; + is downstream of the field head): 17.4 21.2 43.1 82.6 107; |.| within 10, 20, 30 m: 0.00 0.21 0.40
      LONGEST: a split placed at random among the allowed cells would be within 20 m of the field head with mean probability 0.08 (over the same 51)
  all, WHERE A* = 11220 m^2 IS: profiles whose reach has a cell with A >= A*: 18528 of 18615; whose head already has: 34; distance below the head [m]: 1 4.24 28.3 61.6 95.1; A there over A one cell above: 1.04 2.22 23 256 1.06e+03; share of those ratios above 2: 0.76
    field heads on a reach (51), LONGEST profile: A* cell below the field head [m] (negative: the field head is below it): 26.5 44.8 66.1 83.5 97.4; share with the field head above the A* cell: 1.00; A at the field head over A*: 0.00472 0.0126 0.0441 0.0912 0.158
 (d) field heads
  proposed: field heads 53; put on a reach (a reach cell within 10 m): 40; above every 50/50 head near them (only a crest-to-head cell within 10 m): 5; not used: 8
    for the 40 on a reach: distance moved [m]: 0.707 1.47 2.12 4.58 6.58; profiles through the snapped cell: 1 1 1 2 3
    D8 area at the field head [m^2]: 166 379 755 1.63e+03 2.17e+03; at the 50/50 head of the LONGEST profile: 62.5 180 386 646 844; ratio of the two: 1 1.13 1.97 3.48 6.54
    LONGEST profile: field head below the 50/50 head [m]: 0 3.31 13.2 28.3 34.1; within 10, 20, 30 m of it: 0.40 0.65 0.78
      chi_D split minus field head along the path [m] (40 with a split; + is downstream of the field head): 8.94 12.5 20.6 42.9 83.8; |.| within 10, 20, 30 m: 0.15 0.42 0.68
    SHORTEST profile: field head below the 50/50 head [m]: -1.44 1.85 10.4 16.9 22.6; within 10, 20, 30 m of it: 0.50 0.85 0.95
      chi_D split minus field head along the path [m] (39 with a split; + is downstream of the field head): 9.57 15.3 22.4 43.7 88.3; |.| within 10, 20, 30 m: 0.13 0.38 0.64
      LONGEST: a split placed at random among the allowed cells would be within 20 m of the field head with mean probability 0.13 (over the same 40)
  proposed, WHERE A* = 11220 m^2 IS: profiles whose reach has a cell with A >= A*: 2488 of 2488; whose head already has: 11; distance below the head [m]: 3 11.6 33.3 64 92.9; A there over A one cell above: 1.07 2.21 21.3 145 680; share of those ratios above 2: 0.77
    field heads on a reach (40), LONGEST profile: A* cell below the field head [m] (negative: the field head is below it): 26.4 42.4 63.5 84.2 98.6; share with the field head above the A* cell: 1.00; A at the field head over A*: 0.0148 0.0338 0.0673 0.146 0.193
```

Control, where its A* is:

```
  all, WHERE A* = 1778 m^2 IS: profiles whose reach has a cell with A >= A*: 2384 of 2385; whose head already has: 0; distance below the head [m]: 2 2 2 2.83 11.7; A there over A one cell above: 14 50.5 132 403 1.3e+03; share of those ratios above 2: 0.95
  proposed, WHERE A* = 1778 m^2 IS: profiles whose reach has a cell with A >= A*: 835 of 835; whose head already has: 0; distance below the head [m]: 2 2 2 8 17.3; A there over A one cell above: 6.46 55.2 150 336 1.07e+03; share of those ratios above 2: 0.93
```

### 5. Each choice halved and doubled

Mid Bailey Run (split lines: first ordinary chi, then chi_D; W and BINS rows: the stack
break at A_LO = 1000 m^2):

```
--- set all, MIN_SEG = 10 m ---
    split below the head [m] (10th 25th median 75th 90th): 11.7 13.3 24.2 49.1 85.2; as a share of the reach: 0.105 0.158 0.275 0.467 0.646
    RATIO upper / lower slope: 0.084 0.165 0.348 0.752 1.86; share of profiles with RATIO > 1: 0.18; > 1.5: 0.12; > 2: 0.09; < 1/1.5: 0.72; < 1/2: 0.64
    split below the head [m] (10th 25th median 75th 90th): 12.1 13.7 27.1 54.3 91.1; as a share of the reach: 0.115 0.176 0.301 0.491 0.667
    RATIO upper / lower slope: 0.102 0.213 0.464 0.932 2.26; share of profiles with RATIO > 1: 0.23; > 1.5: 0.14; > 2: 0.11; < 1/1.5: 0.64; < 1/2: 0.53
      chi_D split minus field head along the path [m] (51 with a split; + is downstream of the field head): 7.83 16.6 22.6 53.2 91.6; |.| within 10, 20, 30 m: 0.16 0.43 0.61
      chi_D split minus field head along the path [m] (50 with a split; + is downstream of the field head): 12.3 17.6 43.7 82.7 108; |.| within 10, 20, 30 m: 0.08 0.32 0.42
--- set all, MIN_SEG = 40 m ---
    split below the head [m] (10th 25th median 75th 90th): 44.1 47.5 51.9 71.4 107; as a share of the reach: 0.225 0.284 0.382 0.487 0.591
    RATIO upper / lower slope: 0.198 0.402 0.711 1.08 2.45; share of profiles with RATIO > 1: 0.29; > 1.5: 0.15; > 2: 0.11; < 1/1.5: 0.47; < 1/2: 0.33
    split below the head [m] (10th 25th median 75th 90th): 44.6 48.2 53.5 76.8 111; as a share of the reach: 0.233 0.301 0.399 0.498 0.599
    RATIO upper / lower slope: 0.31 0.553 0.843 1.25 3.01; share of profiles with RATIO > 1: 0.38; > 1.5: 0.19; > 2: 0.13; < 1/1.5: 0.34; < 1/2: 0.21
      chi_D split minus field head along the path [m] (44 with a split; + is downstream of the field head): 24.7 34.7 45.4 76 92.3; |.| within 10, 20, 30 m: 0.02 0.05 0.20
      chi_D split minus field head along the path [m] (41 with a split; + is downstream of the field head): 37.8 44.5 62.9 87.1 107; |.| within 10, 20, 30 m: 0.00 0.00 0.00
--- set all, LOW_FRAC = 0.25 --- EXCESS over the drop, chi: -2.44 -0.953 -0.3 0.0386 0.554; chi_D: -1.73 -0.644 -0.173 0.129 0.603; share > 0 in chi_D: 0.36
--- set all, LOW_FRAC = 1 --- EXCESS over the drop, chi: -0.532 -0.362 -0.21 -0.105 -0.0118; chi_D: -0.473 -0.299 -0.167 -0.0677 0.0262; share > 0 in chi_D: 0.13
--- set all, W = 5 m ---
    STACK BREAK: A_LO = 1000 m^2; cells from there to A_STOP: 42768; one line: theta 0.27, RMS 0.648 (log10 slope); two joined lines: A* = 11220 m^2, theta 0.14 for A < A*, 0.68 for A > A*, RMS 0.645
--- set all, W = 20 m ---
    STACK BREAK: A_LO = 1000 m^2; cells from there to A_STOP: 42396; one line: theta 0.25, RMS 0.534 (log10 slope); two joined lines: A* = 11220 m^2, theta 0.15 for A < A*, 0.61 for A > A*, RMS 0.532
--- set all, BINS = 2 per decade ---
    STACK BREAK: A_LO = 1000 m^2; cells from there to A_STOP: 42653; one line: theta 0.26, RMS 0.592 (log10 slope); two joined lines: A* = 11220 m^2, theta 0.14 for A < A*, 0.65 for A > A*, RMS 0.590
--- set all, BINS = 8 per decade ---
    STACK BREAK: A_LO = 1000 m^2; cells from there to A_STOP: 42653; one line: theta 0.26, RMS 0.592 (log10 slope); two joined lines: A* = 11220 m^2, theta 0.14 for A < A*, 0.65 for A > A*, RMS 0.590
--- set proposed, MIN_SEG = 10 m ---
    split below the head [m] (10th 25th median 75th 90th): 12.5 16.8 28 48.8 73.4; as a share of the reach: 0.115 0.177 0.296 0.495 0.676
    RATIO upper / lower slope: 0.106 0.232 0.425 0.772 1.8; share of profiles with RATIO > 1: 0.18; > 1.5: 0.12; > 2: 0.09; < 1/1.5: 0.70; < 1/2: 0.59
    split below the head [m] (10th 25th median 75th 90th): 12.5 18.1 32.5 57.3 82.2; as a share of the reach: 0.137 0.206 0.338 0.533 0.686
    RATIO upper / lower slope: 0.146 0.318 0.601 1.07 2.52; share of profiles with RATIO > 1: 0.27; > 1.5: 0.16; > 2: 0.12; < 1/1.5: 0.54; < 1/2: 0.41
      chi_D split minus field head along the path [m] (40 with a split; + is downstream of the field head): 6.81 11.9 19.7 42.9 83.8; |.| within 10, 20, 30 m: 0.20 0.50 0.68
      chi_D split minus field head along the path [m] (40 with a split; + is downstream of the field head): 7.57 12.4 20.6 45.5 88; |.| within 10, 20, 30 m: 0.20 0.47 0.68
--- set proposed, MIN_SEG = 40 m ---
    split below the head [m] (10th 25th median 75th 90th): 43.7 46.6 50.8 63.7 90.9; as a share of the reach: 0.214 0.259 0.337 0.444 0.551
    RATIO upper / lower slope: 0.271 0.417 0.623 0.904 1.34; share of profiles with RATIO > 1: 0.20; > 1.5: 0.08; > 2: 0.07; < 1/1.5: 0.55; < 1/2: 0.35
    split below the head [m] (10th 25th median 75th 90th): 44.6 48.3 53.7 74.4 104; as a share of the reach: 0.23 0.287 0.371 0.475 0.578
    RATIO upper / lower slope: 0.406 0.565 0.815 1.13 1.59; share of profiles with RATIO > 1: 0.34; > 1.5: 0.12; > 2: 0.08; < 1/1.5: 0.35; < 1/2: 0.17
      chi_D split minus field head along the path [m] (36 with a split; + is downstream of the field head): 17.8 24.7 40.8 58.9 88.9; |.| within 10, 20, 30 m: 0.03 0.17 0.33
      chi_D split minus field head along the path [m] (34 with a split; + is downstream of the field head): 21.8 32.1 44.2 61.9 91.3; |.| within 10, 20, 30 m: 0.00 0.09 0.21
--- set proposed, LOW_FRAC = 0.25 --- EXCESS over the drop, chi: -1.8 -0.806 -0.251 0.0371 0.46; chi_D: -1.29 -0.447 -0.0744 0.141 0.533; share > 0 in chi_D: 0.41
--- set proposed, LOW_FRAC = 1 --- EXCESS over the drop, chi: -0.385 -0.255 -0.161 -0.0831 0.0272; chi_D: -0.27 -0.176 -0.0931 -0.0175 0.0732; share > 0 in chi_D: 0.21
--- set proposed, W = 5 m ---
    STACK BREAK: A_LO = 1000 m^2; cells from there to A_STOP: 29947; one line: theta 0.24, RMS 0.624 (log10 slope); two joined lines: A* = 11220 m^2, theta 0.10 for A < A*, 0.66 for A > A*, RMS 0.621
--- set proposed, W = 20 m ---
    STACK BREAK: A_LO = 1000 m^2; cells from there to A_STOP: 29925; one line: theta 0.23, RMS 0.514 (log10 slope); two joined lines: A* = 10000 m^2, theta 0.09 for A < A*, 0.55 for A > A*, RMS 0.512
--- set proposed, BINS = 2 per decade ---
    STACK BREAK: A_LO = 1000 m^2; cells from there to A_STOP: 29942; one line: theta 0.24, RMS 0.565 (log10 slope); two joined lines: A* = 11220 m^2, theta 0.10 for A < A*, 0.63 for A > A*, RMS 0.562
--- set proposed, BINS = 8 per decade ---
    STACK BREAK: A_LO = 1000 m^2; cells from there to A_STOP: 29942; one line: theta 0.24, RMS 0.565 (log10 slope); two joined lines: A* = 11220 m^2, theta 0.10 for A < A*, 0.63 for A > A*, RMS 0.562
```

Control:

```
--- set all, MIN_SEG = 10 m ---
    split below the head [m] (10th 25th median 75th 90th): 10 10.8 11.7 12.5 13.3; as a share of the reach: 0.051 0.0701 0.114 0.2 0.347
    RATIO upper / lower slope: 0.141 0.27 0.405 0.547 0.738; share of profiles with RATIO > 1: 0.01; > 1.5: 0.00; > 2: 0.00; < 1/1.5: 0.87; < 1/2: 0.67
    split below the head [m] (10th 25th median 75th 90th): 10 10.8 11.7 12.8 13.3; as a share of the reach: 0.052 0.0705 0.114 0.194 0.333
    RATIO upper / lower slope: 0.169 0.311 0.482 0.768 1.11; share of profiles with RATIO > 1: 0.14; > 1.5: 0.00; > 2: 0.00; < 1/1.5: 0.69; < 1/2: 0.52
--- set all, MIN_SEG = 40 m ---
    split below the head [m] (10th 25th median 75th 90th): 41.7 43.3 45 47.5 49.1; as a share of the reach: 0.175 0.232 0.292 0.397 0.457
    RATIO upper / lower slope: 0.492 0.708 0.831 0.9 0.958; share of profiles with RATIO > 1: 0.01; > 1.5: 0.00; > 2: 0.00; < 1/1.5: 0.22; < 1/2: 0.11
    split below the head [m] (10th 25th median 75th 90th): 41.7 43.3 45 47.5 49.1; as a share of the reach: 0.175 0.23 0.289 0.395 0.453
    RATIO upper / lower slope: 0.61 0.805 0.9 0.987 1.07; share of profiles with RATIO > 1: 0.22; > 1.5: 0.00; > 2: 0.00; < 1/1.5: 0.13; < 1/2: 0.07
--- set all, LOW_FRAC = 0.25 --- EXCESS over the drop, chi: -0.825 -0.392 -0.192 -0.106 -0.0554; chi_D: -0.552 -0.262 -0.119 -0.0368 0.0314; share > 0 in chi_D: 0.17
--- set all, LOW_FRAC = 1 --- EXCESS over the drop, chi: -0.389 -0.241 -0.14 -0.0849 -0.0423; chi_D: -0.343 -0.202 -0.101 -0.0312 0.0181; share > 0 in chi_D: 0.15
--- set all, W = 5 m ---
    STACK BREAK: A_LO = 1000 m^2; cells from there to A_STOP: 3296; one line: theta 0.51, RMS 0.027 (log10 slope); two joined lines: A* = 1778 m^2, theta 0.41 for A < A*, 0.52 for A > A*, RMS 0.027
--- set all, W = 20 m ---
    STACK BREAK: A_LO = 1000 m^2; cells from there to A_STOP: 3296; one line: theta 0.44, RMS 0.091 (log10 slope); two joined lines: A* = 1778 m^2, theta -0.05 for A < A*, 0.46 for A > A*, RMS 0.089
--- set all, BINS = 2 per decade ---
    STACK BREAK: A_LO = 1000 m^2; cells from there to A_STOP: 3296; one line: theta 0.48, RMS 0.063 (log10 slope); two joined lines: A* = 1778 m^2, theta 0.14 for A < A*, 0.49 for A > A*, RMS 0.061
--- set all, BINS = 8 per decade ---
    STACK BREAK: A_LO = 1000 m^2; cells from there to A_STOP: 3296; one line: theta 0.48, RMS 0.063 (log10 slope); two joined lines: A* = 1778 m^2, theta 0.14 for A < A*, 0.49 for A > A*, RMS 0.061
--- set proposed, MIN_SEG = 10 m ---
    split below the head [m] (10th 25th median 75th 90th): 10 10.8 10.8 12.5 14.1; as a share of the reach: 0.0499 0.0648 0.104 0.203 0.367
    RATIO upper / lower slope: 0.231 0.312 0.443 0.64 0.921; share of profiles with RATIO > 1: 0.02; > 1.5: 0.00; > 2: 0.00; < 1/1.5: 0.77; < 1/2: 0.59
    split below the head [m] (10th 25th median 75th 90th): 10 10.8 10.8 12.5 14.1; as a share of the reach: 0.0503 0.0644 0.101 0.188 0.348
    RATIO upper / lower slope: 0.256 0.368 0.559 1.08 1.32; share of profiles with RATIO > 1: 0.29; > 1.5: 0.01; > 2: 0.00; < 1/1.5: 0.58; < 1/2: 0.43
--- set proposed, MIN_SEG = 40 m ---
    split below the head [m] (10th 25th median 75th 90th): 41.7 42.5 45 46.6 48.3; as a share of the reach: 0.176 0.219 0.286 0.38 0.455
    RATIO upper / lower slope: 0.599 0.758 0.844 0.919 0.991; share of profiles with RATIO > 1: 0.02; > 1.5: 0.00; > 2: 0.00; < 1/1.5: 0.14; < 1/2: 0.05
    split below the head [m] (10th 25th median 75th 90th): 40.8 42.5 45 46.6 48.3; as a share of the reach: 0.175 0.214 0.281 0.373 0.444
    RATIO upper / lower slope: 0.77 0.858 0.932 1.06 1.11; share of profiles with RATIO > 1: 0.39; > 1.5: 0.00; > 2: 0.00; < 1/1.5: 0.05; < 1/2: 0.03
--- set proposed, LOW_FRAC = 0.25 --- EXCESS over the drop, chi: -0.535 -0.315 -0.159 -0.0761 -0.0143; chi_D: -0.356 -0.191 -0.0761 0.0252 0.0635; share > 0 in chi_D: 0.34
--- set proposed, LOW_FRAC = 1 --- EXCESS over the drop, chi: -0.287 -0.194 -0.119 -0.0618 -0.0117; chi_D: -0.251 -0.148 -0.0647 0.0145 0.0439; share > 0 in chi_D: 0.32
--- set proposed, W = 5 m ---
    STACK BREAK: A_LO = 1000 m^2; cells from there to A_STOP: 3187; one line: theta 0.51, RMS 0.026 (log10 slope); two joined lines: A* = 1778 m^2, theta 0.43 for A < A*, 0.52 for A > A*, RMS 0.026
--- set proposed, W = 20 m ---
    STACK BREAK: A_LO = 1000 m^2; cells from there to A_STOP: 3187; one line: theta 0.44, RMS 0.088 (log10 slope); two joined lines: A* = 1778 m^2, theta 0.01 for A < A*, 0.46 for A > A*, RMS 0.087
--- set proposed, BINS = 2 per decade ---
    STACK BREAK: A_LO = 1000 m^2; cells from there to A_STOP: 3187; one line: theta 0.48, RMS 0.060 (log10 slope); two joined lines: A* = 1778 m^2, theta 0.19 for A < A*, 0.49 for A > A*, RMS 0.060
--- set proposed, BINS = 8 per decade ---
    STACK BREAK: A_LO = 1000 m^2; cells from there to A_STOP: 3187; one line: theta 0.48, RMS 0.060 (log10 slope); two joined lines: A* = 1778 m^2, theta 0.19 for A < A*, 0.49 for A > A*, RMS 0.060
```

### 6. Figures (each looked at)

- `heads_map.png`: the 18615 heads by class over the hillshade of the raw DEM, whole DEM
  and the middle third. The `tip8 = 0` heads string along the sides of the drawn lines
  (valley sides and both edges of each thread); the proposed heads are scattered points at
  line ends, many of them isolated on valley floors and side slopes rather than at the
  tops of valleys.
- `profiles_examples.png`: the LONGEST profile of the first 12 field heads that lie on a
  proposed reach (file order, not chosen). The field head is 10 to 40 m below the 50/50
  head on most panels; the two-line chi_D split is 20 to 70 m below the head, at or just
  below the steepest stretch; the A* cell is at the profile's end on 8 of the 12 panels,
  where the path meets a larger valley. The reaches below the heads are close to
  straight in distance-elevation.
- `slope_area_stack.png`: Mid Bailey Run's median slope has two humps (A near 50 to 80
  m^2 and A near 1300 to 2300 m^2), stays near 0.19 to 0.22 from about 750 to 7500 m^2,
  then falls. The control's median falls as one straight line from 770 m^2 on. Median
  k_sn climbs at Mid Bailey Run until about 1e4 m^2 (0.55 to 0.56) and falls beyond; in
  the control it levels at 0.23 to 0.266 from 770 m^2. The cloud of cells at Mid Bailey
  Run spans more than a decade of slope at every area.
- `chi_elevation.png`: 60 proposed reaches in chi_D-z, and the ARCH. In the control the
  reaches are one common straight line with a short, nearly flat spur at each head. At
  Mid Bailey Run they are a fan of lines of different steepness, many with the same flat
  spur at the head.
- `synthetic/` holds the same four for the control.

## Interpretation (hypotheses; separate from the measurements above)

1. The slope-area break is the one signal that the control does not reproduce. Reaches
   with A between about 1e3 and 1e4 m^2 hold a nearly constant median gradient near 0.2
   (theta 0.03 to 0.15) and only beyond about 1e4 m^2 does slope fall as a power law
   (theta 0.55 to 0.71). That is the classic slope-area picture of a colluvial reach above
   a fluvial one (Montgomery and Foufoula-Georgiou, 1993; Stock and Dietrich, 2003: both
   FROM MEMORY, UNVERIFIED). Stream power plus linear diffusion, run through the same code,
   gives theta 0.46 to 0.52 straight from the roll-over, and its k_sn levels at the known
   0.266, so the code does not manufacture the low-theta reach.
2. It is a property of the stack, not a point found on each profile. On 0.76 (all set)
   and 0.77 (proposed set) of the profiles, the first cell with A >= A* is reached at a
   jump in area of more than a factor of 2: the path joins a larger valley there. So
   "A* along a profile" is mostly a confluence, and the break may equally be read as
   first-order hollows and side valleys (steep, slope independent of area) against the
   valleys they drain into. Whether there is a within-valley transition at about 1e4 m^2
   is not shown by this.
3. The two joined lines lower the RMS misfit of log slope by 0.002 to 0.004 out of 0.51
   to 0.67: the break is in the median trend of a very wide cloud. It explains almost
   none of the cell-to-cell variance.
4. The per-profile two-line split in chi-z is a negative result. The cause is visible in
   the control's chi_elevation.png: most heads under the D8 rule are side cells of a
   thread, with a small D8 area and a large a_line, so each reach begins with a short
   spur that is nearly flat in chi_D before it joins the main line, and least squares
   spends its split on that spur. RATIO is below 1 in both landscapes for the same
   reason. A split made this way cannot see a colluvial reach even if one is there.
5. The field heads are not at the slope-area break. They lie a median of 7.07 m below the
   50/50 head (all set, LONGEST profile), with a median D8 area of 495 m^2, which is
   0.0441 of A*. If the break is a colluvial-to-alluvial transition, then the mapped
   channel heads at Mid Bailey Run sit inside the low-theta reach, far above it, and
   "where a channel with banks begins" is not that transition here.
6. The slope thresholds (descriptor only): at Mid Bailey Run, slope stays below 0.10 from
   a median D8 area of 1.04e4 m^2 (all set) and 2.72e3 m^2 (proposed set); in the control
   from 368 and 388 m^2. The 0.10 figure and A* agree for the all set only.

## What I am unsure of

- Whether the low-theta reach is colluvial process, or lithology (the benches visible on
  the hillshade and in the profiles), or a landscape not at steady state, or an m/n that
  differs from 0.525. Nothing here separates these.
- The control differs from Mid Bailey Run in more than process: 2 m cells against 1 m,
  and no 2 m Gaussian smoothing. The slope window W and MIN_SEG are the same in meters.
  I did not run the control smoothed.
- The thresholds 0.20, 0.10, 0.05, 0.03 of (c) are round numbers bracketing a range I
  recalled; the citations are from memory and unverified.
- The proposed subset still contains many side-slope and valley-floor tips (see the
  map). A head set built on the thread itself (8-connected line ends, or D8 routing
  replaced by the traced lines) would be cleaner; I did not build one, because the brief
  fixed the D8 donor rule.
- BREAK_STEP (0.05) and BREAK_MARGIN (0.25) of the stack break were not varied.
- Profiles overlap heavily below confluences, so per-profile percentiles are not
  independent samples; the stack counts each cell once.
- Not done: slope-area on the raw (unsmoothed) DEM; z_raw is stored in `profiles.npz`
  for it.

## How to reproduce

```
S=<scratchpad>/mbr; Z=dev/flowline_heads/mbr/zero_curvature; O=dev/flowline_heads/mbr/colluvial_alluvial
R=dev/synthetic_landlab/runs/uniform_dep0
python3 -W ignore dev/flowline_heads/ca_heads_profiles.py $Z/sigma2m $Z/dem_sigma2m.tif $S/mbr_dem_1m_clip.tif 100 $O > $O/heads_profiles.txt
python3 -W ignore dev/flowline_heads/ca_transition.py $O $S/clubb_mbr_heads.csv > $O/transition.txt
python3 -W ignore dev/flowline_heads/ca_heads_profiles.py $R/flowline $R/dem_2m.tif $R/dem_2m.tif 50.1187 $O/synthetic > $O/synthetic/heads_profiles.txt
python3 -W ignore dev/flowline_heads/ca_transition.py $O/synthetic > $O/synthetic/transition.txt
python3 -W ignore dev/flowline_heads/ca_figures.py $O $S/mbr_dem_1m_clip.tif $S/clubb_mbr_heads.csv $O/synthetic
python3 -W ignore dev/flowline_heads/ca_figures.py $O/synthetic $R/dem_2m.tif -
```

---

**Summary.** Mid Bailey Run now has every head of the 50/50 line at 2 m smoothing
(18615, with a proposed working subset of 2488) and a long profile through each, saved
with the measurements and four figures, and the same from a control landscape that has
no colluvial process. The stacked slope-area relation below the heads bends at a D8 area
of about 1e4 m^2, from theta near 0.1 to theta near 0.65, at every choice tried, and the
control does not bend, so this is the candidate colluvial-to-alluvial transition. It is
a break in the median of a wide cloud and is mostly crossed at confluences, so it is not
yet a point on each profile. The per-profile chi-elevation split finds nothing that the
control does not also "find". All field heads on a reach lie upstream of the break, a
median of 66.1 m, and close to the 50/50 heads instead.
