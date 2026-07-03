# Do the curvature markers stand in for the transport-law boundaries?

The test you asked for: define process domains by the **transport law** (θ = −dlogS/dlogA
along the profile), not by geometry, then ask (1) do we actually *see* hillslope /
colluvial / fluvial regimes, and (2) do the clean, reproducible curvature markers
coincide with the physically-defined boundaries. Script:
[`../process_domains.py`](../process_domains.py); run
[`process_domains_run.txt`](process_domains_run.txt). 2026-07-03.

Boundaries are physics, not curvature: **B1** = S-A slope-peak (hillslope→colluvial,
Montgomery–Dietrich valley head); **B2** = chi-z channel head (colluvial→fluvial).

## (1) Do we see the domains? — a real cross-regime story

| site | θ_hill | θ_coll | θ_fluv | full-signature valleys | colluvial (>0.3 dec) |
|------|:------:|:------:|:------:|:----------------------:|:--------------------:|
| MBR       | **−0.25** | +0.37 | **+0.45** | 20% | 71% |
| Indian    | **−0.48** | +0.33 | +0.39 | 27% | 58% |
| Feather S | **−0.16** | +0.24 | **+0.23** | 18% | 69% |
| Feather N | **−0.15** | +0.21 | **+0.09** | 3%  | 62% |

- **Hillslope (θ<0): seen everywhere** (−0.15 to −0.48). The rising limb is real and
  robust — the diffusive hillslope domain is genuinely present at all sites.
- **Colluvial (Stock–Dietrich flat, θ≈0–0.2): NOT a clean distinct reach.** The reach
  between the S-A rollover and the chi-z channel head scales at θ≈0.2–0.37 — never the
  flat debris-flow signature we hoped for. Only 3–27% of valleys show the full ordered
  three-regime signature.
- **Fluvial (θ≈0.4–0.5): only at gentle Ohio.** MBR 0.45, Indian 0.39 — clean
  stream-power scaling. **Feather 0.23 / 0.09 — NOT fluvial.** The reach below the
  chi-z "channel head" at Feather is nearly flat.

**The anomaly worth chasing (and it reframes Feather).** Feather's sub-hillslope
reaches never reach fluvial scaling at first-order scale — θ stays ~0.1–0.2, the
**debris-flow / colluvial** signature (Stock & Dietrich). So at steep Feather the
system is **hillslope → colluvial(debris-flow), with no clean fluvial reach yet**;
at gentle Ohio it is **hillslope → fluvial, with colluvial thin/squeezed**. That
directly explains our entire Feather channel-head struggle: **there is no clean
fluvial (stream-power) signature to find there** — the "channels" at that scale are
debris-flow channels, not stream-power rivers. The domains ARE there; which two
dominate flips with regime.

## (2) Do curvature markers stand in? — one yes, two no

Median signed offset (decades) / per-valley rank-correlation ρ, vs **B1 (valley head)**:

| marker | MBR | Indian | Feather S | Feather N |
|--------|:---:|:------:|:---------:|:---------:|
| xz    | −2.11 / +0.10 | −2.58 / −0.24 | −2.03 / −0.07 | −2.16 / −0.57 |
| lapc  | −1.53 / +0.08 | −2.04 / −0.41 | −1.34 / +0.14 | −1.51 / +0.00 |
| **tcurv** | **+0.03 / +0.10** | **−0.03 / +0.32** | **+0.11 / +0.39** | **+0.03 / +0.50** |

- **xz, lapc (curvature concavity onset): NO.** They fire **1.3–2.6 decades above** the
  process valley head, with ~zero (often negative) correlation. They mark the
  topographic **hollow**, high in the hillslope — *not* a transport-law boundary. My
  earlier "valley head" label for them was wrong; they are a sub-hillslope shape
  feature.
- **tcurv (tangential-curvature channelization): PARTIALLY — and this is the find.**
  It sits **right at the S-A valley head in the median at all four sites** (offset
  +0.03, −0.03, +0.11, +0.03 decades — a striking, regime-independent coincidence),
  with a **moderate positive per-valley correlation ρ = 0.32–0.50** (weak only at MBR,
  0.10). It is the strongest coincidence anywhere in the table.
- vs **B2 (channel head)**: no marker tracks it well (tcurv ρ ≤ 0.27). The channel head
  keeps its own (process) definition; curvature doesn't proxy it.

## The honest answer

**Mostly the clean curvature markers do NOT stand in for the physical boundaries —
with one real exception.** The two *concavity* markers (xz, lapc) are reproducible
geometry that marks the hollow, decades away from any transport-law boundary. But the
**tangential-curvature channelization (tcurv) is a genuine, usable proxy for the S-A
valley head** (hillslope→colluvial): it coincides in the median across all regimes and
tracks moderately per-valley — and it is the *clean, reproducible* one while the S-A
rollover is the *noisy but physically-meaningful* one. That is exactly the "clean
stands in for noisy" win we were testing for, for one boundary (the valley head), not
for the channel head.

**Crucial caveat (don't over-read ρ).** B1 (the S-A slope-peak) is itself noisy, so ρ
between any marker and B1 is capped by B1's own reliability. ρ ≈ 0.4 for tcurv is
therefore a **lower bound** on its true tracking of the "real" valley head — the test
cannot separate "imperfect proxy" from "noisy target." The median-offset coincidence
(offset ≈ 0 at every site) is the more trustworthy statistic, and it is strong.

## Follow-up: are Feather first-order basins fully colluvial? (pooled S-A vs basin order)

Pooled, network-wide slope-area (Stock & Dietrich style; `../pooled_slope_area.py`,
run [`pooled_slope_area_run.txt`](pooled_slope_area_run.txt)): θ(area) over all valley
nodes, find the fluvial-onset area (θ rises to ~0.4-0.5), compare to the first-order
mouth scale (~6.5-7k m² at all sites).

| site | fluvial onset (m²) | × first-order mouth | ~Strahler order (R_A≈4.3) |
|------|:------------------:|:-------------------:|:-------------------------:|
| MBR       | 20,000 | 2.8× | ~1.7 |
| Indian    | 17,000 | 2.4× | ~1.6 |
| **Feather S** | **57,000** | **8.5×** | **~2.5** |
| **Feather N** | **65,000** | **10×**  | **~2.6** |

**Yes — Feather first-order basins are fully colluvial/debris-flow.** θ stays flat
(~0-0.2) all the way through the first-order basin; fluvial scaling (θ≈0.4-0.5) only
begins at **~8.5-10× the first-order mouth area ≈ Strahler order 2.5-2.6**. The Feather
colluvial reach is long and flat (medS ~0.55-0.60, θ~0-0.1 up to ~40k m²) — the
debris-flow signature dominating the whole first-order network.

At gentle **Ohio the opposite**: fluvial onset at only ~2.5× the first-order mouth
(~order 1.6-1.7) — first-order basins already reach fluvial, colluvial band thin.

**So moving to 2nd–3rd-order basins is exactly where fluvial appears at Feather.** Note
the field context: Clubb's Feather channel heads sit at ~14k m² (~2× first-order),
which is *below* our 57k fluvial onset — i.e. the field-mapped Feather "channel heads"
are in the **colluvial/debris-flow reach**, not the stream-power fluvial reach. That is
the same fact, from the network side, that made them un-findable by fluvial signatures.

(Order numbers are estimated from a Horton area ratio, not measured Strahler — the
robust measurement is the area ratio 8.5-10× (Feather) vs 2.5× (Ohio); exact Strahler
would sharpen the order label.)

## What this changes

- **tcurv = the operational valley head** (hillslope→valley), backed by the S-A
  transport-law rollover it coincides with. Drop xz/lapc as "valley head" — they are a
  separate *hollow* marker.
- The **colluvial vs fluvial** identity of the reach below the valley head is
  **regime-dependent**: map θ below the valley head to label it (fluvial at Ohio,
  debris-flow/colluvial at Feather) rather than assuming a universal colluvial band.
- Feather's low θ_fluv is the key physical result: **no clean fluvial domain at
  first-order scale there** — the reason meter-precision channel heads were never
  findable.
