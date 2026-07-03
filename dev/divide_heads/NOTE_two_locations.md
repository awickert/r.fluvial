# Two robust, DEM-derived river-start locations: one hydrologic, one geomorphic

*Working note — 2026-07-03. A. Wickert + Claude. Records a pausing point.*

## The reframe

Rather than chase the field-mapped **channel head** — a threshold that migrates
storm-to-storm and is only meaningful in its long-term average — we ask what a
bare-earth DEM can locate *robustly*. The answer is **two** distinct, stable,
physically meaningful boundaries along every valley, each geomorphically (topographically)
identified, with the colluvial process domain between them:

1. the **valley head (convergence)** — the **hydrologically** important location;
2. the **fluvial channel head** — the **geomorphically** important location.

Both come from the topography alone; both are robust across four landscapes in two states.

## Location 1 — the valley head (convergence): the *hydrologic* river-start

- **What.** The topographic convergence where *unconcentrated* hillslope flow (slow:
  sheet / subsurface) becomes *concentrated* channel flow (fast). Marked by
  **tangential-curvature channelization**, which coincides with the slope–area
  (Montgomery–Dietrich) **slope rollover** — the hillslope→valley transport-law boundary.
- **Why it matters.** This is the water-routing partition: the two-domain hydrologic
  split (unconcentrated hillslope | concentrated channel). It sets the **hillslope length**
  L_H (divide→here), the **drainage density** D_d ≈ 1/(2 L_H), and hence the hillslope
  reservoir / catchment **response time** in lumped-reservoir and GIUH models. It is also
  the channel-end of the L_H in E* = C_HT·L_H/S_c.
- **Scale.** ~1–4 × 10³ m² at all four sites — nearly regime-independent, hence
  transferable.
- **Robustness (what is measured).** Tangential-curvature channelization coincides with
  the transport-law S-A rollover **in the median at all four sites** (offset ≈ 0, within
  ±0.1 decade of area). The curvature-marker family is **reproducible under DEM
  perturbation** — 0.15 m added vertical noise + smoothing-scale changes move the
  convergence only **~1–4 % of the valley length**. (Caveat kept visible: the
  reproducibility test was run on the Laplacian-concavity member of the family; the
  tangential-curvature marker's *own* perturbation reproducibility is expected but not yet
  separately quantified — deferred item 3.)

## Location 2 — the fluvial channel head: the *geomorphic* river-start

- **What.** Where the slope–area scaling reaches the stream-power / threshold-channel
  signature **θ ≈ 0.4–0.5** — i.e. where flow becomes competent (Shields stress > critical)
  to entrain the supplied grain size and **fluvial incision** takes over as the dominant,
  persistent process. Distinct from a colluvial/debris-flow head.
- **Why it matters.** This is "where rivers start" in the **landscape-forming** sense —
  the head of the stream-power fluvial network.
- **Scale / regime.** Pooled network slope–area onset: **Ohio ~2 × 10⁴ m² (~Strahler
  order 1.6–1.7); Feather ~6 × 10⁴ m² (~order 2.5–2.6).** Steep terrain's coarse,
  hillslope-delivered blocks push the competence threshold up by ~one Strahler order.
- **Robustness.** A **pooled, network-wide** S-A transition (thousands of nodes per site),
  cross-site consistent, and physically interpretable as a **competence threshold** — the
  fluvial reach behaves as a threshold channel (τ* ≈ τ*_c ⇒ S ∝ D·A^−0.45), so the θ≈0.45
  signature *is* competence-limited transport beginning. The framework predicts the
  measured regime dependence (coarse Feather → larger onset area).

## The domain between: colluvial / debris-flow

Regime-dependent in width: **thin/absent at gentle Ohio** (first-order basins are already
fluvial), **long at steep Feather** (first-order basins are *fully* colluvial; fluvial
appears only at 2nd–3rd order). Concretely, Clubb's Feather field channel heads (~1.4 × 10⁴
m²) sit **inside this colluvial reach**, below the ~5.7 × 10⁴ m² fluvial onset — i.e. they
are **debris-flow channel heads, not stream-power channel heads**, which is why they were
never findable by fluvial signatures.

## Supporting scaffold: catchment / divide delineation

The divide-delineated first-order valleys these locations sit in **reproduce Clubb's
first-order catchments** where heads are dense: ~90 % one-to-one head→valley at Mid Bailey
Run, ~75 % at Indian Creek, with our divides separating ~75 % of near head-pairs.

## What we claim — and do not

- **Claim:** two robust, DEM-derived, physically meaningful river-start locations (one
  hydrologic, one geomorphic) plus the ordered process-domain structure between them,
  consistent across four landscapes in two states.
- **Do not claim:** the single-point *ephemeral* channel head; meter-precision agreement
  with any field-mapped set; the *quantitative* Shields grain-size proof (deferred); the
  hydrologic L_H / response-time *numbers* (deferred).

## Deferred — named, not dropped

1. **Hydrologic deliverable:** L_H (divide→valley head), D_d, τ_H per site — GIUH inputs.
2. **Shields grain-size back-out** at the fluvial onset (needs formative discharge,
   hydraulic-geometry / roughness closure, slope-dependent τ*_c for steep sites).
3. **tcurv-specific reproducibility** under DEM perturbation — seals Location 1.
4. **Exact Strahler order** (sharpen the "~order 2.5" from the Horton-ratio estimate).
5. **Persistent long-term hydrologic indicator** (the original structural-map point).

Records: [`results/VALIDATION_SUMMARY.md`](results/VALIDATION_SUMMARY.md),
[`results/PROCESS_DOMAINS.md`](results/PROCESS_DOMAINS.md),
[`CONCEPT_NOTES.md`](CONCEPT_NOTES.md), [`BIBLIOGRAPHY.md`](BIBLIOGRAPHY.md).
