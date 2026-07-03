# Concept notes — channel heads → valley structure

A running record of the conceptual reframing behind this work (Andy + Claude).
Newest at top. See [`BIBLIOGRAPHY.md`](BIBLIOGRAPHY.md) for the literature.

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
