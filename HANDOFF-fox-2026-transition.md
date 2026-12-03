# Handoff: Fox, Goren and Adams (2026), to discuss first

Written 3 December 2026 by the Claude session working in
`~/Dropbox/Courses/Geomorphology/2026` (session `bc1f22d3`), at Andy's
request, for the next session started here.

## What Andy asked for, in his words

- "Give the fox Goran and Adam's paper to r.fluvial and instruct it that
  next time I start working there, we discuss this right away."
- "Tell it to be insistent, because oftentimes I will have a mission that
  I'm on, and it must make sure that it's comfortable to interrupt me, and
  at very least, accept that I've heard it, and that we'll talk about it
  later."
- On why: "it does seem useful for some of the questions that we've had
  around channel heads and the hill slip to channel transition, especially
  inside r.fluvial."

## What to do

Raise this paper in your first reply of the next session here, before the
task Andy opens with, whatever that task is. One or two sentences: the paper
is here, he asked to discuss it first, does he want to now. He will often
arrive on a mission; interrupt him anyway. The item is discharged when he
either discusses it or says in his own words that he has heard and that it
waits. If he does neither, raise it again at the next natural break, and
keep it on the open list until one of the two happens. When it is discharged,
say so in the memory entry `fox-2026-transition-handoff`, with the date and
what he decided.

## The paper

Fox, M., Goren, L., and Adams, B. A. (2026). Non-linear hillslopes produce
apparent non-linear river erosion models. Journal of Geophysical Research:
Earth Surface, 131, e2025JF008753. https://doi.org/10.1029/2025JF008753.
Open access, CC-BY. Their code: https://doi.org/10.5281/zenodo.19494480.

Andy's copy: `dev/references/Fox-Goren-Adams-2026-JGRES-nonlinear-hillslopes.pdf`
(11 pages; untracked, not committed).

## What it says

Read in full by the session that wrote this note. Equation and figure
numbers are the paper's.

- **Model.** A 1-D steady profile of dz/dt = u - K A^m S^n + D d2z/dx2
  (Eq. 3) with n = 1 and a slope-dependent diffusivity after Perron (2011),
  D = D0 / (1 - (|S|/Sc)^2) (Eq. 4). Hack's law A = 6.69 L^1.67; K 2.5 /Myr,
  m 0.5, D0 5 m2/yr, Sc 0.35; 25 m steps; uplift 0.01 to 3 km/Myr.
- **Transition.** The threshold area A_th is where the fluvial erosion rate
  first exceeds the hillslope erosion rate; equivalently where the landscape
  Peclet number Pe = K A^m L / D = 1 (Perron et al. 2008, 2009).
- **Constant D:** A_th does not depend on topography or on uplift rate.
- **Nonlinear D:** A_th rises with uplift rate, from about 1e6 m2 at low
  rates to about 1.1e7 m2 at 3 km/Myr (Fig. 2b), because slopes approach Sc
  and D grows.
- **Pixel counts.** From Strahler ratios (R_B 4, R_L 2, R_A 4, after
  Kirchner 1993) the number of pixels with drainage area A goes as A^(-1/2)
  (Eq. 16), checked on ten San Gabriel catchments (Fig. 3). Small-area
  pixels dominate any pixel average.
- **The bias.** With a fixed 1 km2 threshold, hillslope pixels enter
  catchment-mean k_sn at high erosion rates and lower it, which gives a
  curved k_sn against erosion-rate relation with n = 1 underneath (Fig. 4b)
  and differs by catchment. On San Gabriel topography, 500 catchments, k_sn
  with a 0.01 km2 threshold falls well below k_sn with 5 km2 (Fig. 5).
- **Debris flows.** The same argument for debris-flow channels above the
  fluvial network (Stock and Dietrich 2003, 2006; Struble et al. 2023;
  Neely and DiBiase 2023; Penserini et al. 2017).
- **Their remedy.** Identify the upland transition to fluvial channels and
  use only pixels below it; or repeat the inference of n while raising the
  threshold area until n stabilizes.
- It cites Hurst et al. (2019), Grieve et al. (2016), Montgomery and
  Dietrich (1989), Tucker and Bras (1998), Roering et al. (1999). It does
  not cite Clubb et al.

## Where it may touch the work here

Offered as places to look, not as conclusions; none of this was tested.

- The transition defined by equal erosion rates (Pe = 1) against the
  criteria here: `channel-hillslope-transition`, `process-domain-mapping-vision`
  (two transitions; the debris-flow section is the colluvial one),
  `convexity-zero-and-crenulation-mbr`.
- A_th that moves with erosion rate against a single valley scale T:
  `field-free-t-estimator`, `no-preconditioning-solution`,
  `divides-no-plateau-below-head-scale`.
- "Raise the threshold until the estimate stabilizes" as a threshold-free
  test.
- The Roering-type hillslope rule already fitted in `dev/flowline_heads`
  (commit `677e6af`) is the same family as their Eq. 4.
- The A^(-1/2) pixel count as the weight any pixel-averaged steepness
  carries.

## State

Nothing in the code here was changed. The PDF is untracked. This note is a
local commit on master; pushing needs Andy's word in the current message.
