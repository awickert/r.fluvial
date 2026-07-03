# The Clubb (2014) channel-head debate — notes

Notes on the published exchange over DrEICH and, more broadly, over *what a
channel head even is* and how (or whether) to validate its extraction. Read
2026-07-03 for the structure-first pivot (see [`../CONCEPT_NOTES.md`](../CONCEPT_NOTES.md)).

The three papers (PDFs local, gitignored):

1. **Clubb, F. J., Mudd, S. M., Milodowski, D. T., Hurst, M. D., & Slater, L. J.
   (2014). Objective extraction of channel heads from high-resolution topographic
   data.** *Water Resour. Res.*, 50(5), 4283–4304. doi:10.1002/2013WR015167.
   → `Clubb2014_channel-head-extraction.pdf`
2. **Passalacqua, P., & Foufoula-Georgiou, E. (2015). Comment on "Objective
   extraction of channel heads…".** *Water Resour. Res.*, 51(2), 1372–1376.
   doi:10.1002/2014WR016412.
   → `Passalacqua-FoufoulaGeorgiou2015_comment.pdf`
3. **Clubb, F., Mudd, S., & Milodowski, D. (2015). Reply to comment by
   P. Passalacqua and E. Foufoula-Georgiou….** *Water Resour. Res.*, 51(2),
   1377–1379. doi:10.1002/2014WR016603.
   → `Clubb2015_reply.pdf`

Data: Edinburgh DataShare <http://datashare.is.ed.ac.uk/handle/10283/524>.
DrEICH code: <http://csdms.colorado.edu/wiki/Model:DrEICH_algorithm>.

---

## Why this exchange matters *to us* — channels vs. landscape structure

Andy's read: Passalacqua & Foufoula-Georgiou (P&F-G) argue from a **hydrological /
network-extraction** tradition, and that lens is a useful check on what we are
doing — separating *the channel* (a process/flow feature) from *the larger
landscape structure* (convergence, the valley network). The striking thing is
that **both sides of this debate, from opposite methodological camps, end up
stating our pivot for us**: the topographic **convergence (valley) and the
field-mapped channel head are different things and are spatially offset**, and
the channel head is a **fluctuating** boundary.

The two camps disagree on parameters and validation philosophy, but agree on the
geomorphology that matters to us. Pulling the relevant threads:

### 1. The literature itself splits along the valley-head / channel-head line

Clubb's reply draws the exact distinction we adopted:

> "Studies which are interested in **identifying convergent topography** may be
> more suited to using a **geometric technique**, such as GeoNet or the curvature
> method of Pelletier [2013]. However, this is different from **identifying the
> topographic signature of fluvial incision**, which the DrEICH algorithm can pick
> out…" — Clubb2015, p. 3.

That is our two transitions, named by the original authors:
- **convergent topography** = the **valley head** (hillslope→valley border) = the
  *structural* feature we now target;
- **topographic signature of fluvial incision** = the **channel head**
  (colluvial→fluvial onset) = the *process/hydrologic* feature.

Clubb even organizes her own paper this way, grouping methods into "Geometric
techniques" (GeoNet, Pelletier) vs. "Process-based techniques" (DrEICH). Our
four-lens partition (`lens_suite.py`) reproduces this: curvature / x-z land on the
**valley head**; chi-z (DrEICH) lands on the **channel head**.

### 2. Both camps say convergence ≠ channel head, and they are offset

- **P&F-G**: when they lower GeoNet's skeleton-thinning parameter, heads move
  upstream "**where a clear signature of convergence is present upstream of the
  channel head locations surveyed in the field**" (Comment, pp. 4–5, all three CA
  sites). I.e. the **structural convergence extends up-valley of the surveyed
  channel head** — the valley head sits above the channel head, exactly our
  ordering.
- **Clubb** (from the other direction): "we found that the location of the
  field-mapped channel head **does not always correspond with apparent
  convergence** from a LiDAR-derived hillshade" (Reply, p. 2).

So P&F-G say "convergence is present *upstream* of the head" and Clubb says "the
head is *not always at* the convergence." Same conclusion from both: **the
convergence (structure) and the channel head (process) are distinct and offset.**
This is the empirical core of our structure-not-ephemeral pivot, stated twice, by
both parties, in print.

### 3. P&F-G explicitly invoke the channel head's *temporal mobility*

Their hydrological reading of the extracted-vs-surveyed mismatch:

> "Some differences between extracted and surveyed locations are to be expected
> due to the difficult nature of detecting heads in the field and **possible
> differences between the day the channel heads were surveyed and the time lidar
> was flown (e.g., dry versus wet conditions).**" — Comment, p. 4.

That is the ephemerality argument in a hydrological register: the head is a
wet/dry-state-dependent boundary, so a survey is a snapshot and meter-precision
agreement with a DEM flown on a different day is not even the right target. This
is the P&F-G "good view from a hydrological perspective" Andy wanted to check
against — and it lands squarely on our side.

### 4. An *emergent, data-determined* transition threshold (the method we like)

GeoNet's channelization threshold is **not prescribed** — it is the deviation of
the curvature distribution from Gaussian on a quantile–quantile plot
[Lashermes et al., 2007]:

> "This deviation in probability density function represents a significant
> transition in the statistical behavior of the system and is interpreted as the
> **transition from hillslope to valley**. Thus, this parameter is not externally
> prespecified but **emerges from the landscape**." — Comment, p. 2.

This is precisely the ethos of our [[no-preconditioning-solution]] and our
"validate internally against the DEM's own structure" reframe: a transition the
data declares for itself, not a tuned knob. Two caveats P&F-G flag: it detects
the **hillslope→valley** transition (the valley head — *our* structural target,
not the channel head), and it **breaks in engineered landscapes** (canals/ditches
add near-zero curvature, killing the q-q inflection), where **Laplacian** rather
than geometric curvature is needed [Passalacqua et al., 2012]. Worth remembering
if we ever push the curvature lens toward a self-thresholding version.

### 5. Slope–area gives no clean channel-head signal (both agree)

Clubb reaffirms, and P&F-G do not contest, that S-A scaling breaks fail to locate
field heads:

> "Slope-area plots for each of the field sites… show **no clear relationship
> between the location of field-mapped channel heads and any scaling breaks** in
> the slope-area plot… **extremely difficult to constrain a minimum channel
> initiation area from a slope-area plot due to noise**." — Reply, p. 2.

This is independent corroboration of our own S-A struggle and of why the S-A lens
in `lens_suite.py` drifts to the valley head rather than the channel head. (Note
the tension: P&F-G *also* suggest S-A can give a *rough range* for the thinning
parameter when nothing else is known — a coarse prior, not a picker. Both can be
true: S-A bounds the scale but does not locate the head.)

---

## What the fight is actually about (for completeness)

The disagreement itself is narrower than the geomorphology above, and is mostly
about **fair intercomparison**, not about landscapes:

- **Parameter count / fairness.** P&F-G: GeoNet has **three** user parameters, not
  five; the "5" came from the code's overrides, not the method
  [Passalacqua et al., 2010a]. They object that Clubb fixed GeoNet's
  skeleton-thinning parameter at a single **3000 m²** across all sites — an
  "arbitrary" choice that (they argue) is a *skeleton-cleanup* knob, **not** a
  channel-initiation area, and should be set per-site (< the minimum initiation
  area), e.g. via the S-A plot. With site-appropriate values (200–9000 m²) GeoNet
  does better.
- **Clubb's defense — a no-preconditioning stance.** Their motivation for holding
  every method's parameters constant across sites was to test success "**assuming
  that the location of the channel heads in the field was not known**" (Reply,
  p. 1) — so parameters are *not* tuned to the field answer. They held DrEICH's
  linked-pixel length (10 m) and Pelletier's curvature threshold (0.1 m⁻¹) fixed
  too; m/n is set automatically [Mudd et al., 2014]. This is *our* discipline: a
  method for unmapped DEMs must not be tuned to terrain it hasn't seen
  ([[no-preconditioning-solution]]). The rejoinder cuts both ways, though —
  fixing a *cleanup* parameter to a channel-initiation value is a genuine
  category error on GeoNet's terms.
- **Does the thinning parameter move heads?** P&F-G say it mainly thins the
  skeleton; Clubb replies that their own figures show heads moving upstream and
  the tributary count changing, i.e. it *does* change TP/FP/FN
  [Orlandini et al., 2011]. (Reads to me as: it changes the head positions **and**
  the deeper convergence signal is genuinely there upstream — consistent with
  #2 above.)
- **Prior validation scope.** P&F-G: GeoNet was tested on three landscapes.
  Clubb: only ~1 catchment at Skunk Creek + 16 heads at Rio Cordon were head-count
  tests; Le Sueur was a curvature-metric comparison with no field heads — vs.
  Clubb's **167** heads across four landscapes. This is a scope quibble, not
  geomorphology.

None of this changes our direction; it's the backdrop. The load-bearing points
for us are #1–#5 above.

---

## References from this exchange (now in [`../BIBLIOGRAPHY.md`](../BIBLIOGRAPHY.md))

Folded into the main bibliography: the GeoNet lineage (Lashermes 2007; Passalacqua
2010a/2010b/2012; Perona & Malik 1990) has its own section there, as do the
drainage-density controls (Tucker & Bras 1998; Istanbulluoglu & Bras 2005;
Oguchi 1997) and the TP/FP/FN metric (Orlandini 2011). Listed here too for a
self-contained record. DOIs as printed in the two papers' reference lists:

- **Lashermes, B., Foufoula-Georgiou, E., & Dietrich, W. E. (2007). Channel
  network extraction from high resolution topography using wavelets.** *Geophys.
  Res. Lett.*, 34, L23S04. doi:10.1029/2007GL031140. — The q-q curvature threshold
  = statistically emergent hillslope→valley transition (our "data declares the
  transition" ideal).
- **Passalacqua, P., et al. (2010a). A geometric framework for channel network
  extraction from lidar: Nonlinear diffusion and geodesic paths.** *J. Geophys.
  Res.*, 115, F01002. doi:10.1029/2009JF001254. — GeoNet foundational.
- **Passalacqua, P., Tarolli, P., & Foufoula-Georgiou (2010b).** *Water Resour.
  Res.*, 46, W11535. doi:10.1029/2009WR008812. — GeoNet in complex mountainous
  terrain (Rio Cordon).
- **Passalacqua, P., Belmont, P., & Foufoula-Georgiou (2012). Automatic geomorphic
  feature extraction… in flat and engineered landscapes.** *Water Resour. Res.*,
  48, W03528. doi:10.1029/2011WR010958. — Geometric vs. Laplacian curvature;
  handling roads/canals. Relevant if we self-threshold curvature.
- **Orlandini, S., Tarolli, P., Moretti, G., & Dalla Fontana, G. (2011). On the
  prediction of channel heads in a complex alpine terrain using gridded elevation
  data.** *Water Resour. Res.*, 47, W02538. doi:10.1029/2010WR009648. — The
  TP/FP/FN channel-head success metric we (and Clubb) use.
- **Tucker, G. E., & Bras, R. L. (1998). Hillslope processes, drainage density,
  and landscape morphology.** *Water Resour. Res.*, 34(10), 2751–2764.
  doi:10.1029/98WR01474. — Geomorphic-process control on drainage density.
- **Istanbulluoglu, E., & Bras, R. L. (2005).** *J. Geophys. Res.*, 110, F02012.
  doi:10.1029/2004JF000249. — Vegetation control on drainage density.
- **Oguchi, T. (1997).** *Earth Surf. Process. Landforms*, 22(2), 107–120. —
  Lithology / relief control on drainage density in steep, failure-prone terrain.

(Clubb 2014, Pelletier 2013, Montgomery & Dietrich 1988, Mudd et al. 2014 are
already in [`../BIBLIOGRAPHY.md`](../BIBLIOGRAPHY.md).)
