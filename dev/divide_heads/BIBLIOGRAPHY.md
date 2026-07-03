# Annotated bibliography — channel heads, process domains, valley structure

The literature this channel-head / process-domain work rests on. Each entry: the
core idea, and **why it matters to us** (which finding, script, or decision it
grounds). Citations verified against journal/ADS records where noted; a few page
ranges for very well-known papers are from memory (flagged).

---

## Channel initiation & channel heads

**Montgomery, D. R., & Dietrich, W. E. (1988). Where do channels begin?**
*Nature*, 336, 232–234.
The founding statement of the problem. Source (drainage) area above the channel head
*decreases* with increasing valley gradient — i.e. channel initiation follows an
**area–slope threshold**, not a fixed area. → Grounds our whole "area sets the scale,
slope modulates it" framing and the S-A lens.

**Montgomery, D. R., & Dietrich, W. E. (1989). Source areas, drainage density, and
channel initiation.** *Water Resources Research*, 25(8), 1907–1918.
Links the channel-head threshold to drainage density and landscape dissection.

**Montgomery, D. R., & Dietrich, W. E. (1992). Channel initiation and the problem of
landscape scale.** *Science*, 255, 826–830.
The channelization threshold sets a **finite scale** to the landscape: it marks the
border between smooth, undissected hillslopes and the valleys they drain. → This is
the intellectual root of treating the **valley head** (hillslope→valley border) as
the structural feature — central to our "map the structure, not the ephemeral head"
pivot (see [`CONCEPT_NOTES.md`](CONCEPT_NOTES.md)).

**Montgomery, D. R., & Foufoula-Georgiou, E. (1993). Channel network source
representation using digital elevation models.** *Water Resources Research*, 29(12),
3925–3934.
The standard **slope–area** approach to extracting channel networks from DEMs; the
S-A inflection / threshold. → Our S-A lens and the slope–area rollover diagnostic.

**Clubb, F. J., Mudd, S. M., Milodowski, D. T., Hurst, M. D., & Slater, L. J. (2014).
Objective extraction of channel heads from high-resolution topographic data.**
*Water Resources Research*, 50(5), 4283–4304. doi:10.1002/2013WR015167.
The **DrEICH** method (χ-z linearity break to locate the fluvial signature) **and** the
multi-site field-mapped channel-head dataset (Mid Bailey Run, Indian Creek, Feather
River, Piedmont) we validate against. Reported DrEICH mean location error: **MBR 3 m,
Indian 12 m, Feather 34 m, Piedmont −58 m** — i.e. ~10× worse in steep terrain even
for the purpose-built method. → Our `rivernetworkx.dreich` port; the benchmark heads;
the accuracy context that reframed our Feather struggle as *intrinsically hard, not
our failure*.

**Pelletier, J. D. (2013). A robust, two-parameter method for the extraction of
drainage networks from high-resolution DEMs.** *Water Resources Research*, 49(1),
75–89. doi:10.1029/2012WR012452.
Tangential-**curvature**–based network extraction. In Clubb's comparison it was the
*best* at Feather (−11 m). → Motivates our curvature lens; a fuller connected-component
curvature method (vs our per-node threshold) is the likely Feather lever.

**Passalacqua, P., & Foufoula-Georgiou, E. (2015). Comment on "Objective extraction
of channel heads…" by Fiona J. Clubb et al.** *Water Resources Research*, 51(2),
1372–1376. doi:10.1002/2014WR016412. — **and the reply:**
**Clubb, F., Mudd, S., & Milodowski, D. (2015). Reply to comment by P. Passalacqua
and E. Foufoula-Georgiou….** *Water Resources Research*, 51(2), 1377–1379.
doi:10.1002/2014WR016603.
The published debate over DrEICH and, more broadly, over *what a channel head is*
and how to validate its extraction. → **Closes the circle on our pivot:** both
camps, from opposite traditions, agree that **convergent topography (the valley
head, structural) and the field-mapped channel head (the fluvial-incision
signature, process) are distinct and spatially offset**, and P&F-G attribute
survey-vs-DEM mismatch to **wet/dry timing** — the head's temporal mobility in a
hydrological register. Also: GeoNet's channelization threshold is *data-emergent*,
not prescribed (see Lashermes 2007), and both agree slope–area breaks do not
cleanly locate field heads. Full working notes and quotes:
[`literature/CLUBB_DEBATE_NOTES.md`](literature/CLUBB_DEBATE_NOTES.md).

**Orlandini, S., Tarolli, P., Moretti, G., & Dalla Fontana, G. (2011). On the
prediction of channel heads in a complex alpine terrain using gridded elevation
data.** *Water Resources Research*, 47, W02538. doi:10.1029/2010WR009648.
Defines the **true-positive / false-positive / false-negative** scoring for
channel-head prediction that both Clubb and the Comment/Reply use. → The metric
behind our first-order-basin TP/FP/FN validation.

---

## Automatic channel-network extraction from high-resolution topography (GeoNet & the wavelet/curvature lineage)

The other major family of extraction methods — geometric/statistical rather than
process-based. GeoNet is the reference implementation; it is an important piece of
software and the intellectual counterpart to DrEICH in the Comment/Reply debate.
Software: **GeoNet home** (MATLAB), <https://sites.google.com/site/geonethome/>
(per the Comment's acknowledgments).

**pyGeoNet — a Python implementation of GeoNet** (GitHub *harish2rb*, 2015).
Software, <https://github.com/harish2rb/pyGeoNet> (docs
<http://harish2rb.github.io/pyGeoNet/>).
A Python (2.7) port of the MATLAB GeoNet toolbox — "the algorithm remains the same"
— built on GDAL, NumPy, and **scikit-fmm** (fast-marching for the geodesic
minimum-cost channel tracing), with GRASS GIS for some operations; last release
v1.0, March 2015 (now inactive). → The most direct route to *running* GeoNet's
data-emergent curvature threshold and geodesic network extraction on our DEMs for a
head-to-head against our lenses; worth citing as the practical GeoNet reference.
(Author given only as the GitHub handle *harish2rb* on the repo — resolve the
citable name/affiliation before this leaves `dev/`.)

**Lashermes, B., Foufoula-Georgiou, E., & Dietrich, W. E. (2007). Channel network
extraction from high resolution topography using wavelets.** *Geophysical Research
Letters*, 34, L23S04. doi:10.1029/2007GL031140.
Introduces the **statistically emergent** channelization threshold: the curvature
distribution's **deviation from Gaussian** on a quantile–quantile plot marks the
**hillslope→valley transition** — a threshold the *data declares*, not a tuned knob.
→ The template for a self-thresholding curvature/valley-head detector; the exact
embodiment of our [`no-preconditioning`] / internal-validation ideal (see
[`literature/CLUBB_DEBATE_NOTES.md`](literature/CLUBB_DEBATE_NOTES.md), §4).

**Passalacqua, P., Do Trung, T., Foufoula-Georgiou, E., Sapiro, G., & Dietrich,
W. E. (2010a). A geometric framework for channel network extraction from lidar:
Nonlinear diffusion and geodesic paths.** *Journal of Geophysical Research*, 115,
F01002. doi:10.1029/2009JF001254.
The foundational **GeoNet** paper: Perona–Malik nonlinear diffusion for
regularization, the Lashermes q-q curvature threshold for likely-channelized
pixels, and **geodesic minimum-cost paths** for continuous channel centerlines
(and channel-head detection). Three user parameters (per the 2015 Comment), not
five. → The geometric alternative to DrEICH; extracts *centerlines*, a different
objective than head-only extraction.

**Passalacqua, P., Tarolli, P., & Foufoula-Georgiou, E. (2010b). Testing space-scale
methodologies for automatic geomorphic feature extraction from lidar in a complex
mountainous landscape.** *Water Resources Research*, 46, W11535.
doi:10.1029/2009WR008812.
GeoNet in steep alpine terrain (Rio Cordon, Italy; 16 mapped heads). → One of the
three GeoNet validation landscapes contested in the Comment/Reply scope dispute.

**Passalacqua, P., Belmont, P., & Foufoula-Georgiou, E. (2012). Automatic geomorphic
feature extraction from lidar in flat and engineered landscapes.** *Water Resources
Research*, 48, W03528. doi:10.1029/2011WR010958.
**Geometric vs. Laplacian curvature** for distinguishing natural from artificial
features (roads, canals, ditches); geodesic paths crossing bridges. → The reason
the q-q threshold **breaks in engineered terrain** (near-zero curvature from canals
kills the inflection) and Laplacian curvature is needed — a caveat if we ever
self-threshold curvature.

**Perona, P., & Malik, J. (1990). Scale-space and edge detection using anisotropic
diffusion.** *IEEE Transactions on Pattern Analysis and Machine Intelligence*, 12(7),
629–639. doi:10.1109/34.56205.
The **anisotropic (edge-preserving) diffusion** filter GeoNet uses to smooth DEMs
without blurring channel banks. → Background for slope/curvature computed on noisy
high-resolution topography; contrast with our Gaussian pre-smoothing.

---

## Drainage-density controls (why the channel-head threshold varies)

Cited in the Reply to argue that channel-head location / drainage density is
genuinely spatially variable — so a single fixed parameter cannot be right
everywhere (and, for us, why a data-emergent threshold beats a tuned constant).

**Tucker, G. E., & Bras, R. L. (1998). Hillslope processes, drainage density, and
landscape morphology.** *Water Resources Research*, 34(10), 2751–2764.
doi:10.1029/98WR01474.
Geomorphic-process control (diffusive vs. threshold vs. fluvial) on drainage
density and the channel-initiation threshold.

**Istanbulluoglu, E., & Bras, R. L. (2005). Vegetation-modulated landscape
evolution: Effects of vegetation on landscape processes, drainage density, and
topography.** *Journal of Geophysical Research*, 110, F02012.
doi:10.1029/2004JF000249.
Vegetation cover shifts the channel-initiation threshold and drainage density.

**Oguchi, T. (1997). Drainage density and relative relief in humid steep mountains
with frequent slope failure.** *Earth Surface Processes and Landforms*, 22(2),
107–120. doi:10.1002/(SICI)1096-9837(199702)22:2<107::AID-ESP680>3.0.CO;2-U.
Lithology / relief / mass-wasting control on drainage density — relevant to our
steep, landslide-associated Feather heads.

---

## Process domains & the colluvial/debris-flow reach

**Stock, J. D., & Dietrich, W. E. (2003). Valley incision by debris flows: Evidence of
a topographic signature.** *Water Resources Research*, 39(4), 1089.
doi:10.1029/2001WR001057.
Colluvial/debris-flow valleys have a **distinct slope–area signature** — flatter than
the fluvial power law, rejoining it at a threshold area downstream. → The exact rule
behind `test_colluvium_rule.py`; explains why Feather's colluvial reach is long and
why the "channel head" there sits far downstream / is hard to place topographically.

**Dietrich, W. E., & Dunne, T. (1978). Sediment budget for a small catchment in
mountainous terrain.** *Zeitschrift für Geomorphologie*, Suppl. 29, 191–206.
The **colluvial hollow cycle**: unchanneled valleys (hollows) fill with colluvium and
are episodically evacuated by landslides/debris flows. → The physical basis for the
**colluvial domain** and — crucially — for the **channel head being temporally
mobile/ephemeral** (it advances and retreats over the fill–evacuation cycle). Anchors
our argument that the *valley* is structural while the *channel head* is a fluctuating
process boundary.

---

## Hillslope sediment transport & threshold hillslopes

**Roering, J. J., Kirchner, J. W., & Dietrich, W. E. (1999). Evidence for nonlinear,
diffusive sediment transport on hillslopes and implications for landscape
morphology.** *Water Resources Research*, 35(3), 853–870. doi:10.1029/1998WR900090.
(NB — **Kirchner**, not Kirkby.) Nonlinear/threshold hillslope flux: slope asymptotes
to a critical gradient S_c; dS/dx *decreases* as slope rises. → The physics behind our
**threshold-hillslope continuum** (`hillslope_continuum.py`): why gentle Ohio shows a
rising S-A limb and steep Feather a flat S_c plateau.

**Roering, J. J., Perron, J. T., & Kirchner, J. W. (2007). Functional relationships
between denudation and hillslope form and relief.** *Earth and Planetary Science
Letters*, 264(1–2), 245–258.
Nondimensional erosion rate **E\*** and relief R\*; hilltop curvature ∝ erosion rate.
→ Our E\* = |C_HT|·L_H/S_c formulation and the (later corrected) Feather-vs-MBR
curvature contrast.

**Hurst, M. D., Mudd, S. M., Walcott, R., Hurst, ... (2012). Using hilltop curvature
to derive the spatial distribution of erosion rates.** *Journal of Geophysical
Research: Earth Surface*, 117, F02017. *(page/vol from memory — confirm.)*
Operationalizes hilltop curvature → erosion rate. → Supports reading C_HT as a
regime/erosion proxy (channel-free), and the "estimate, don't assume" principle.

---

## χ / integral river-profile analysis

**Perron, J. T., & Royden, L. (2013). An integral approach to bedrock river profile
analysis.** *Earth Surface Processes and Landforms*, 38(6), 570–576.
The **χ transformation** — integrates area along the profile so a steady-state fluvial
channel plots linearly. → The mathematical basis of the chi-z lens (DrEICH).

**Mudd, S. M., Attal, M., Milodowski, D. T., Grieve, S. W. D., & Valters, D. A. (2014).
A statistical framework to quantify spatial variation in channel gradients using the
integral method of channel profile analysis.** *Journal of Geophysical Research: Earth
Surface*, 119. *(pages from memory — confirm.)*
Statistical **χ-segmentation** of river profiles. → The model for multi-segment
profile analysis if we break the profile into hillslope/colluvial/fluvial pieces.

---

## Drainage divides & flow routing (methods we implement)

**Scherler, D., & Schwanghart, W. (2020). Drainage divide networks – Part 1:
Identification and ordering in digital elevation models.** *Earth Surface Dynamics*,
8(2), 245–259. doi:10.5194/esurf-8-245-2020.
Extracts and orders **drainage-divide networks** from DEMs (TopoToolbox DIVIDEobj). →
Reproduced in `rivernetworkx.divides`; the divide network is a core structural
deliverable (valley boundaries).

**Braun, J., & Willett, S. D. (2013). A very efficient O(n), implicit and parallel
method to solve the stream power equation governing fluvial incision and landscape
evolution.** *Geomorphology*, 180–181, 170–179.
The ordered-stack (donor/receiver) formulation for O(n) flow routing. → The
`build_svector` stack in our engine; O(catchment) subtree extraction for valleys.

---

*Maintenance: add DOIs and confirm the memory-flagged page ranges (Hurst 2012, Mudd
2014) before any of this leaves `dev/`. Could be promoted to a repo-level `REFERENCES.md`.*
