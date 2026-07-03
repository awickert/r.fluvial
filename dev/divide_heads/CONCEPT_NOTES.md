# Concept notes — channel heads → valley structure

A running record of the conceptual reframing behind this work (Andy + Claude).
Newest at top. See [`BIBLIOGRAPHY.md`](BIBLIOGRAPHY.md) for the literature.

---

## 2026-07-03 (evening) — Physical interpretation + two DEFERRED tests

Two conceptual threads from talking through the process-domain result. Both recorded
here to carry forward; neither run yet.

**(a) Hydrologic "river start" ≠ fluvial channel head.** The geomorphic domains split
sediment transport into THREE (hillslope | colluvial | fluvial). The HYDROLOGIC
partition of *water routing speed* is only TWO — unconcentrated hillslope flow (slow)
vs concentrated channel flow (fast) — split at the **topographic convergence = the
valley head** (tcurv / S-A rollover), which is the FIRST geomorphic boundary, not the
fluvial onset. A colluvial/ephemeral valley is hydrologically already a channel. So for
lumped-reservoir response times, "where the river starts" = the convergence, and using
the fluvial onset would badly overestimate hillslope length in steep terrain (Feather
fluvial onset is 2nd–3rd order). Nuance: real hydrologic head is a *band* (perennial
below, storm-expanded up into hollows); the convergence is its topographic centerline.
→ **Deferred deliverable:** per site, hillslope length L_H = divide→valley-head flow
distance, drainage density D_d≈1/(2 L_H), and hillslope response time τ_H≈L_H/v_H —
the GIUH-style inputs. This is also the channel-end of the L_H in E*=C_HT·L_H/S_c.

**(b) Fluvial onset = a Shields COMPETENCE threshold (Andy).** Above the fluvial onset,
the bed is coarse blocks delivered by hillslope/debris-flow processes that the small
(area-limited) discharge cannot entrain — the reach is debris-flow-dominated (θ≈0,
steep). At the onset, Q (∝A) has grown enough that Shields stress clears critical for
the supplied grain size and *persistent fluvial transport overtakes episodic debris
flow*. The fluvial reach is then a **threshold channel** (τ*≈τ*_c): τ_b=ρghS=τ*_c(ρ_s−ρ)gD
with Q∝A and hydraulic geometry ⇒ **S∝D·A^−θ, θ≈0.4–0.5** — so the θ≈0.45 signature
emerging IS competence-limited transport beginning (not a coincidence). This PREDICTS
our regime result: Feather's coarse boulders (large D) push the onset to large area
(~order 2.5); Ohio's fine sediment → small area (~order 1.6). At steep slopes critical
Shields itself rises (Lamb, Dietrich & Venditti 2008), reinforcing the steep-terrain
onset. Refs: Henderson 1966 / Parker 1978 (threshold channel); Phillips & Jerolmack
2016 *Science*, Pfeiffer et al. 2017 *PNAS* (near-threshold); Stock & Dietrich 2003/2006
(debris flow); Lamb et al. 2008 (slope-dependent τ*_c).
→ **Deferred test (Andy: too many params to guess now):** back out the implied
entrainable grain size D at each onset from τ_b=τ*_c(ρ_s−ρ)gD; predict boulder-scale at
Feather, cobble/gravel at Ohio. Needs pinned first: formative discharge (recurrence /
runoff coefficient), hydraulic-geometry + roughness closure (Manning n, width scaling),
and slope-dependent τ*_c for the steep sites.

---

## 2026-07-03 (transport-law test) — Does curvature stand in for the transport law? (Andy's question)

Andy's sharp catch: the "empirical order" of the five markers is largely my own
question rephrased — the ordering is baked into how the detectors are defined, and it
does NOT establish *process domains*. Process domains = transport MECHANISM, which only
the S-A exponent θ and chi-z linearity measure; xz/lapc/tcurv are geometry. So I ran
the real test (`process_domains.py`): define domains by θ, then ask if the clean
curvature markers coincide with the physical boundaries. Full write-up:
[`results/PROCESS_DOMAINS.md`](results/PROCESS_DOMAINS.md).

**(1) Do we see the domains?** Hillslope (θ<0) — yes, everywhere. Clean *colluvial*
flat reach (θ≈0-0.2) — no, never distinct. Fluvial (θ≈0.4-0.5) — only at gentle Ohio
(MBR 0.45, Indian 0.39). **Feather θ_fluv 0.09-0.23 = still debris-flow/colluvial**:
at steep Feather there is NO clean fluvial reach at first-order scale → the physical
reason meter-precision channel heads were never findable there. Regime story: Ohio =
hillslope→fluvial (colluvial squeezed); Feather = hillslope→colluvial (fluvial not yet
reached).

**(2) Do curvature markers stand in?** xz/lapc: **NO** — 1.3-2.6 decades above the
S-A valley head, ρ≈0 (they mark the *hollow*, not a transport boundary; drop the
"valley head" label for them). **tcurv: PARTIALLY YES — the find.** It coincides with
the S-A valley head (hillslope→colluvial) in the median at ALL four sites (offset
≈0: +0.03/−0.03/+0.11/+0.03 dec) with moderate per-valley ρ=0.32-0.50 (the strongest
in the table). So the clean/reproducible tcurv IS a usable proxy for the noisy but
physical S-A valley head — the "clean stands in for noisy" win, for the valley head
(not the channel head; no marker proxies B2). Caveat: B1 is itself noisy, so ρ~0.4 is
a LOWER bound on true tracking; the offset≈0 coincidence is the trustworthy part.

**Net reframe:** tcurv = operational valley head; label the reach below it fluvial vs
colluvial by its θ (regime-dependent), don't assume a universal colluvial band.

---

## 2026-07-03 (later) — Built & ran #3 and #4; the valley head is a *zone*

Built the two tests Andy green-lit (`internal_validation.py` #3,
`catchment_containment.py` #4) and ran them unsupervised across all four sites.
Full numbers + interpretation: [`results/VALIDATION_SUMMARY.md`](results/VALIDATION_SUMMARY.md).

**#3 internal validation — mixed, honest.**
- **Reproducible: YES** (the defensible win). The curvature valley head moves only
  **1.4–4 % of valley length** (4–8.5 m) when we re-run the whole pipeline under
  0.15 m noise + alternate smoothing scales. It's a stable property of the
  topography, not of the parameters. (Tail exists; 22–49 % of the smallest
  *sources* don't persist under perturbation — worse at steep/sparse Feather.)
- **Sharp: only modestly** (head at ~0.64–0.71 curvature-edge percentile vs a
  ~0.5 null). The convergence is a **gradual rollover**, as threshold-hillslope
  physics predicts — not a knife-edge.
- **Concordant: NO — and that's the real finding.** Curvature / S-A / x-z sit
  **2–3 decades of area** apart. They aren't measuring the same transition:
  x-z & S-A onset mark the **hollow** (tens of m²); curvature marks where flow
  starts gathering (~10³ m²). **Complementary, not redundant.** So "cross-lens
  agreement" was the wrong ask; the honest object is the **transition ZONE** the
  lenses bracket, with **curvature-convergence as the single reproducible valley
  head** when one point is needed. → refines the deliverable: carry the zone (and
  its width), not a fake-crisp point.

**#4 Clubb catchment/divide test — works on Ohio, under-powered at Feather.**
At T ≈ the field-head area scale, **~90 % of MBR heads map one-to-one into their
own first-order valley** (Indian ~75 %, denser network); our divides split 75 %
of near head-pairs. This **validates the divide/catchment delineation** where heads
are dense. Feather (4–10 sparse, large-area heads): purity/1-to-1 trivially 1.0,
the only informative metric is containment, which needs T≈10⁴ m² to reach 0.5–0.75
— Feather's "first-order" is 5–10× the Ohio area scale (→ the per-site
[[field-free-t-estimator]] problem, not a divide failure).

**Net:** the *structure* claim holds up internally (reproducible valley head,
one-to-one Ohio catchments); the *single-point valley head* does not — it's a zone.

**Prototyped the zone (`transition_zone.py`).** Five signals per valley, order
*measured* not assumed. Result across all 4 sites: an **ordered, repeatable
sequence** — `xz < lapc < {sa, tcurv} < chan` — order-consistency **0.87–0.90**,
spanning **~3 decades of area**. A legible process cascade: curvature concavity
onset (hollow, ~10¹ m²) → threshold-hillslope steepening + channelization curvature
(~10³ m²) → chi-z fluvial incision (~10³·⁷ m²). Top two (curvature) and bottom
(chi-z) rock-solid at every site; the middle **sa↔tcurv** pair is close and swaps
between sites (S-A is the noisy lens). Absolute areas scale with regime, the *order*
is invariant. → **This is the deliverable shape**: map the ordered marker sequence
(a transition zone with width), not a single head. See
[`results/VALIDATION_SUMMARY.md`](results/VALIDATION_SUMMARY.md).

---

## 2026-07-03 — The pivot: map structure, not the ephemeral head

**Core reframe (Andy).** A *channel head* is a **threshold crossing** (overland flow
/ debris-flow scour concentrates enough to cut a bank *here, now*). That threshold
**moves**: heads advance up-valley in wet years/storms and retreat/backfill in dry
ones; the hollow fills with colluvium and evacuates on a landslide cycle (Dietrich &
Dunne 1978 hollow cycle; Montgomery & Dietrich 1988/1992). So a field-mapped head is a
**snapshot of a fluctuating boundary** — which explains its ~10 m scatter, its
mass-wasting associations, and its regime dependence, all at once.

The **valley**, by contrast, is carved over 10³–10⁵ yr. The **convergence** (topography
turning from shedding flow to gathering it) is the **time-integrated record of where
flow has organized itself**. It doesn't move storm-to-storm. *That* is structure.

**Conclusion.** For "where do rivers start as an organizing feature of the landscape,"
the honest answer is the **valley head**, not the channel head. The channel head
relates to structure only in its long-term average; the instantaneous position is
fluctuation around that mean. The Clubb-matching exercise aimed our robust tools at the
*ephemeral* quantity — hence the fight.
(Caveat: the channel head is still the right target for *hydrologic/ecological*
questions — current flowing-water extent, sediment/nutrient delivery, habitat,
perennial-flow onset. It answers a different question than the structural one.)

### Deliverable (agreed)
Map the **conceptually robust, structural features**:
- **valley heads** — divergent→convergent curvature crossover (the structural origin)
- **divides** — valley boundaries (Scherler & Schwanghart; `rivernetworkx.divides`)
- **junctions** — tributary **area-steps** (the network's junction skeleton)
- **steepness** — the steepest-reach / slope field
- **+ a persistent (long-term-average) HYDROLOGICAL indicator** (Andy) — some
  time-averaged marker of where water persistently concentrates, so the map isn't
  purely geomorphic-structural. TBD what form (e.g. an area–slope/discharge proxy read
  as a long-term average, not an instantaneous head).

### Open questions
- **Colluvial breakout?** Still worth deciding whether to explicitly carve out the
  colluvial section as its own mapped domain, or fold it in. (Relates to Stock &
  Dietrich 2003 debris-flow signature.)

### Validation reframe (Andy) — internal, not external
Instead of validating against independent field mapping (Clubb — noisy, ephemeral),
**demonstrate robustness by showing our detectors genuinely pick out KEY TRANSITIONS
in the elevation data itself** — i.e. the transitions we mark are real, sharp,
reproducible features of the topography, not arbitrary picks. (Internal
self-consistency / reproducibility against the DEM's own structure.)

### Clubb data — repurposed, still useful (Andy)
Not for validating the exact channel head, but to **test whether we correctly map
individual first-order catchments and their divides**: each Clubb head should fall
inside exactly one of our first-order valleys, on the correct side of our divides. So
Clubb becomes a check on our **catchment/divide delineation** (structural), not on
head location.

### Where the four lenses actually point (2026-07-03 suite, `lens_suite.py`)
- **channel head (colluvial→fluvial):** chi-z (most consistent, 8–42 m), curvature
  (regime-mixed — great at small-area heads, off where the field head is large-area).
- **valley head (hillslope→colluvial):** S-A and x-z **concavity onset** naturally land
  here (tiny area) — they are valley-head detectors, not channel-head detectors.
- Insight: the lenses **partition by which transition they see**; together they map
  both transitions. This directly serves the structure-first deliverable — S-A/x-z/
  curvature-convergence for the valley head, area-steps for junctions.
