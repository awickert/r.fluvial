# Internal validation (#3) + Clubb catchment/divide test (#4) — results

Full run: [`validation_run.log`](validation_run.log) (4 sites; #3 with 6 noise reps
+ 3 alt smoothing scales per site; ~24 min wall). Scripts:
[`../internal_validation.py`](../internal_validation.py),
[`../catchment_containment.py`](../catchment_containment.py). 2026-07-03.

**One-line verdict.** The valley head is **reproducible** (the defensible internal
win), **modestly sharp**, and the three lenses **do not agree on a single point** —
they bracket an extended transition *zone*. On the Clubb test, our divides
**reproduce the Ohio first-order catchments well** (~90% one-to-one) and are
**scale-shifted / under-powered at Feather** (few, large-area heads).

---

## #3 — Internal validation (field-free)

| site | nVal | SHARP head/null | REPRO med/p90 (m) | REPRO frac.len | unmatched | CONCORD med (m) | decades | /len |
|------|-----:|:---------------:|:-----------------:|:--------------:|:---------:|:---------------:|:-------:|:----:|
| MBR        | 225 | 0.67 / 0.56 | 8.5 / 43.2 | **0.040** | 0.29 | 67.4  | 2.05 | 0.36 |
| Indian     |  94 | 0.64 / 0.46 | 4.1 / 32.2 | **0.021** | 0.22 | 110.3 | 2.93 | 0.55 |
| Feather S  | 226 | 0.68 / 0.49 | 8.5 / 53.4 | **0.031** | 0.40 | 112.3 | 2.36 | 0.46 |
| Feather N  |  83 | 0.71 / 0.65 | 4.0 / 57.5 | **0.014** | 0.49 | 138.6 | 2.31 | 0.54 |

**Reproducible — YES (the real result).** Under 0.15 m added vertical noise and
smoothing scales σ∈{1.0,2.0,2.5} vs the 1.5 default, the median curvature valley
head moves **1.4–4 % of the valley length** (4–8.5 m). Re-running the *entire*
pipeline (fill → route → curvature → detect) barely moves the structural head for
the typical valley. This is the defensible internal-validation claim: the valley
head is a stable property of the topography, not of the parameters. Caveats kept
visible: a real tail (p90 32–57 m) and an **unmatched fraction of 0.22–0.49** —
the smallest first-order *sources* themselves are not always stable under
perturbation (worse at steep, sparse Feather). So "reproducible" holds for the
persistent majority of valleys, not every one.

**Sharp — MODESTLY.** The head sits at the 64th–71st percentile of curvature
edge-strength vs a ~46th–65th-percentile random null. Consistently above chance,
never dramatically so (Feather N barely: 0.71 vs 0.65). Read honestly: the
hillslope→valley convergence is a **gradual rollover**, not a knife-edge — which is
what threshold-hillslope physics predicts.

**Concordant — NO, and this is the finding.** The three lenses sit **2.0–2.9
decades of drainage area** and **36–55 % of a valley length** apart. This is *not*
a fallback artifact (fallbacks would cluster them, not spread them) — it matches
the earlier `lens_suite` areas (MBR: curvature ≈2000 m², S-A ≈55 m², x-z ≈9 m²).
The lenses measure **different transitions**: x-z / S-A concavity onset marks the
**hollow / uppermost concavity** (tens of m²), curvature convergence marks where
**topography starts gathering flow** (~10³ m²). They are **complementary, not
redundant** — together they bracket the hillslope→hollow→valley zone. "Cross-lens
agreement" was the wrong thing to ask; the right deliverable is the **zone**, with
curvature-convergence as the single reproducible "valley head" if one point is
needed.

---

## #4 — Clubb catchment/divide containment

Grades our *structural delineation*, not head location: does each field head fall
in exactly one first-order valley, near its top? (`pos` is confounded with T — a
head fills a T-sized valley — so read via **contain + purity + 1-to-1**, not pos.)

**Ohio (dense heads — where the test has power):**

| site | best T (m²) | contain | purity | collide | 1-to-1 | divide sep |
|------|:-----------:|:-------:|:------:|:-------:|:------:|:----------:|
| MBR    | 2000–3000 | 0.71–0.79 | **0.89–0.90** | 0.18–0.20 | **0.90–0.91** | 9/12 (T=2000) |
| Indian | 2000      | 0.76      | 0.74          | 0.44      | 0.76          | 2/9 |

At T ≈ the field-head drainage-area scale, **~90 % of MBR heads map one-to-one
into their own first-order valley**; Indian is messier (~75 %, more collisions —
a denser, finer network). As T grows past that scale, valleys merge and swallow
multiple heads (collide → 0.6–1.0), which *locates* the correct first-order scale.
Divide separation: at small T our divides split **75 % (9/12)** of near
(<40 m) MBR head-pairs into different valleys.

**Feather (sparse heads — under-powered):** purity/1-to-1 are trivially 1.00 (heads
too far apart to collide) and divide-sep is n/a (no near-pairs). The one
informative metric is **containment**, which is low at small T (0.10–0.30) and
only reaches 0.5–0.75 at T = 7000–10000 m². Feather's field "first-order" heads sit
at **~5–10× the Ohio drainage area**, so our small first-order valleys don't
contain them until T is scaled up — consistent with Feather's large-area,
debris-flow-influenced heads. The test *works* but Feather is the wrong regime for
a fixed small first-order scale.

---

## Transition-zone descriptor (the reframed deliverable)

Following the #3 concordance result, we stopped forcing a single valley head and
mapped the **ordered sequence** of transitions each metric marks
([`../transition_zone.py`](../transition_zone.py); figures
`../figures/transition_zone_*.png`). Five signals per first-order valley, order
*measured* not assumed:

| site | empirical order (median drainage area, m²) | consistency | width |
|------|---------------------------------------------|:-----------:|:-----:|
| MBR       | xz(8) < lapc(38) < sa(1643) < tcurv(1888) < chan(6100) | 0.89 | 2.82 dec |
| Indian    | xz(3) < lapc(12) < tcurv(898) < sa(2599) < chan(4884) | 0.90 | 3.08 dec |
| Feather S | xz(6) < lapc(46) < sa(2300) < tcurv(2441) < chan(5855) | 0.89 | 2.99 dec |
| Feather N | xz(11) < lapc(50) < sa(3575) < tcurv(3984) < chan(5579) | 0.87 | 2.91 dec |

**The transition is an ordered, cross-site-repeatable ZONE.** Order-consistency
**0.87–0.90 at all four sites** (fraction of the 10 marker-pairs holding the
population order valley-by-valley), spanning **~2.8–3.1 decades of drainage area**.
The sequence is a legible process cascade:

  crest → **xz / lapc** (curvature concavity onset, ~3–50 m²: the hollow / planform
  convergence — the *reproducible* structural head from #3) → **S-A rollover /
  tcurv** (~10³ m²: threshold-hillslope steepening limit + tangential-curvature
  channelization) → **chan** (chi-z fluvial-incision onset, ~5–6×10³ m²).

**Solid vs. soft.** Rock-solid at every site: the two curvature-concavity markers
sit at the top (~10¹ m²) and the chi-z channel head at the bottom (~10³·⁷ m²). The
one soft spot is the **middle pair**: S-A rollover ↔ tangential channelization are
close (~10³ m²) and swap order between sites (Indian tcurv<sa; the rest sa<tcurv) —
the S-A rollover is the noisy lens (global slope-max can grab an early local peak;
visible as orange landing high in some figure panels). Consistent with our
long-standing read that S-A is the least reliable metric.

Absolute areas ride up with regime (Feather N sa 3575 vs MBR 1643) while the *order*
holds — the sequence is scale-adaptive, the ordering is invariant.

## What this changes

- **Keep** curvature-convergence as the operational **valley head** — it is the
  reproducible one. Report S-A rollover and x-z onset as the **upper (hollow)
  bracket** of the transition zone, not as confirmation of the same point.
- The structural deliverable should carry the **transition zone** (and its width)
  rather than pretend to a single crisp valley head.
- #4 validates the **divide/catchment delineation** on dense (Ohio) networks; for
  sparse, large-area regimes (Feather) it needs a per-site first-order scale
  (which is itself the [[field-free-t-estimator]] problem).
