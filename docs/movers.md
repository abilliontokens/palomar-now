# Movers: labelling uncatalogued moving Solar System objects

Evidence gathered on **tuning nights only** (`blind.is_tuning`), 2026-12-22.
Code: `src/movers.py` (`label_movers`), tests `src/test_movers.py`
(19 synthetic tests, all passing).  Nothing here edits
`preregistration.md`; the freeze recommendation is at the end.

Snapshots used below: known-asteroid rates/`|Δmag|`/residuals from the
loose one-off pools of **168 primary tuning nights** (tuning, done,
non-truncated, IRSA present); linking calibration on **40 evenly spaced
subset nights** of those 168 (579,550 C1–C7 survivors, of which 47,119
`unexplained`), survivors built with `cuts.apply_cuts` + `label_groups`
(C2 isolation tuning-only, as in `docs/tuning_notes.md`); sensitivity
variants on 28 subset nights (383,764 survivors).  The server was
heavily contended during the runs (load 10–33), so runtimes are quoted
as medians and should be read as upper bounds.

## Why this label exists

Asteroids cluster near the ecliptic and brighten near opposition, i.e.
right where the GEO shadow sits (the anti-solar point).  Uncatalogued
asteroids appear as single detections (each ZTF visit gives a new
position, packet `ndethist == 1`) and land in the `unexplained` group,
producing an in-shadow *excess* that can mask a glint deficit in Q2 and
fill Q3 dossiers with false candidates.  The mover label separates
probable uncatalogued SSOs from the unexplained group.  Labelling
removes nothing from the primary one-off-flash sample.

## Method (`movers.label_movers`, per night)

1. Node set = target flashes (normally the C1–C7 survivors) union an
   optional partner pool (normally all loose one-off detections of the
   night, any filter/field/quadrant).  Partner rows already present as
   targets are not duplicated.
2. Candidate pairs: KD-tree on 3-D unit vectors, every node pair within
   `rate_max × night_span`, kept only if the implied linear rate
   `sep/|dt|` is in `[rate_min, rate_max]` deg/day, `|dt| >= 15 min`,
   and `|Δmag| <= mag_tol`.  A target with a kept partner is a **pair**.
   Pair filtering is chunked (1M candidate pairs at a time), so
   temporaries stay bounded on dense nights; only the sparse kept-pair
   list accumulates.
3. Tracklets: triangles in the kept-pair graph (3 epochs, pairwise
   compatible) whose tangent-plane positions fit a straight line in
   time with max residual <= `tracklet_resid_arcsec` and fitted rate in
   bounds.  All 3 nodes are **tracklets** (stronger label).  Epochs must
   be pairwise >= 15 min apart, so same-exposure glint trains
   (identical `jd`) cannot become tracklets.
4. Output columns: `mover_label` (`pair`/`tracklet`/`''`),
   `mover_n_partners`, `mover_n_epochs`, `mover_rate_deg_day`,
   `mover_dt_h`, `mover_partner_candids`, `mover_resid_arcsec`.
   Best pair = largest `dt` (then smallest `|Δmag|`); best tracklet =
   largest span (then smallest residual).

Scaling: one night in memory at a time, vectorised pair filtering,
sparse pair graph for triangles.  Runtime measured below.

## Thresholds and their evidence

Known-asteroid measurements below pair detections with the same
`ssnamenr` on the same night (loose pool, `0 <= ssdistnr < 1″`; note
`ssdistnr` is integer-truncated in most eras, so `<1″` means `==0`).
826,930 consecutive pairs; 823,693 all-pairs (dt >= 15 min, rate in
window) for `|Δmag|`; 40,124 consecutive triples for residuals.

| Parameter | Frozen default | Evidence |
|---|---|---|
| `rate_min_deg_day` | **0.005** | Fraction of known consecutive pairs below it: 0.05%.  0.1th percentile of measured rates is 0.0069 deg/day.  Below 0.005 a 15-min separation moves <0.2″ (inside astrometric noise); slower apparent motion is indistinguishable from stationary on one night. |
| `rate_max_deg_day` | **3.0** | Measured rates: median 0.195, 95th 0.381, 99th 0.496, 99.9th 0.624 deg/day; fraction >1 deg/day is 0.011%, >2 is 0.0002%, >3 is **0%** (826,930 pairs).  3.0 therefore covers every observed known rate with ~5× margin for fast uncatalogued NEOs absent from the catalogued sample.  *Cost:* the false-pair cone is large — see calibration and the rate_max=1.0 sensitivity variant. |
| `min_separation_min` | **15** | Pair/tracklet epoch separation (assignment).  Long enough that the two epochs are certainly different exposures (30 s ZTF exposures; same-exposure trains have identical `jd` and are excluded by construction). |
| `mag_tol` | **1.5** | Same-object same-night all-pairs `|Δmag|`: median 0.55 (filter colour + rotation), 90th 0.77, 99th 1.07, 99.9th 1.43.  `<=1.5` keeps 99.94% of true pairs; `<=1.0` keeps 98.5%, `<=0.75` only 87.5%. |
| `tracklet_resid_arcsec` | **3.0** | Known-triple linear-fit residuals: median 0.075″, 99th 0.32″, 99.9th 0.63″, max <2″ (40,124 triples).  3.0″ is ~5× the 99.9th percentile, absorbing the worse astrometry of faint (mag 21–22) unexplained detections.  Sensitivity: tightening to 1.5″ changes nothing measurable (below). |

## Calibration results

### (a) Completeness on known asteroids

Known = survivors with `0 <= ssdistnr < 1″`, treated as unknown
(`ssnamenr` ignored for labelling; survivors as their own partner
pool), 40 subset nights, 427,294 known detections:

| Denominator | n | labelled any | labelled tracklet |
|---|---:|---:|---:|
| all known detections | 427,294 | 50.2% | 3.85% |
| known with another same-`ssnamenr` survivor detection that night | 196,035 | **94.3%** | 8.4% |

The 50.2% headline is mostly a statement about the survey (about half
of known detections have no second survivor detection that night —
second packets carry `ndethist=2` and fail C1), not about the linker:
when a true partner exists in the pool, 94.3% are linked.  Tracklet
completeness is low for the same reason (needs a *third* survivor-pool
epoch; with loose partners the known tracklet rate rises to 4.9% of all
survivors vs 3.85% self-pool).

### (b) False pair/tracklet rates (nulls)

Two nulls, both keeping partner `(position, time, mag)` triples intact
(partner pools = loose one-offs; targets = survivors):

- **RA rotation:** partner RA +3° (times unchanged).
- **Different night:** partner pool from the next primary tuning night
  with `jd` shifted onto the target night.  (A literal ±1-day shift
  would need a main-sample night's candidate table, which the blind
  rule forbids before the freeze; the next *tuning* night aligned onto
  the target night is the same null.)

A shuffled-positions null was tried and **rejected as invalid**: it
breaks the position/time cadence correlation (same-exposure neighbours,
which can never pair because dt≈0, acquire cross-exposure times),
inflating kept pairs ~100× on a dense night (277,364 vs 2,293 kept
pairs on 2018-07-29) and exploding triangle enumeration (8.5M
examinations).  `movers.shuffled_positions` carries this warning.

False-label probabilities (any = pair or tracklet), RA-rotation null,
40 subset nights:

| Stratum | n | false any | false tracklet |
|---|---:|---:|---:|
| all survivors | 579,550 | 50.3% | 3.20% |
| unexplained survivors | 47,119 | 22.2% | 0.089% |
| \|ecliptic lat\| <10° | 378,910 | 53.5% | 3.36% |
| 10–20° | 126,414 | 50.2% | 3.62% |
| 20–40° | 46,860 | 41.8% | 2.40% |
| >=40° | 27,366 | 22.4% | 0.38% |
| density Q1 (sparsest) | 144,904 | 30.8% | 1.06% |
| density Q4 (densest) | 144,890 | 71.1% | 6.37% |
| **in GEO umbra** | 27,835 | **68.1%** | 4.17% |
| **out of GEO umbra** | 551,715 | **49.4%** | 3.15% |
| in DFS (42164, −2°) | 15,451 | 69.6% | 5.18% |

The different-night null agrees qualitatively and is slightly higher
(all 57.4% any / 3.22% tracklet; in-shadow 75.7% vs out 56.5%;
unexplained 28.8% any / 0.10% tracklet).

**In vs out of shadow: the null does differ by region.**  Even within
|β|<20° the RA-rotation false-any rate is 68.1% in-shadow vs 51.7%
out-of-shadow.  This is a density effect (opposition fields near the
ecliptic are the most-observed, densest fields on the sky that night),
but it is real and large: **any use of the pair label to delete
flashes would delete in-shadow flashes at a much higher false rate and
manufacture a deficit.**  Density (k=20 nearest-neighbour, per night)
is the controlling variable (Q1→Q4: 31%→71% false-any), with ecliptic
latitude acting largely through density.

For comparison, real (un-nulled) loose-pool labelling on the same
nights: all survivors 55.9% any / 4.91% tracklet.  The pair label's
real-vs-null enrichment is therefore small (55.9% vs 50.3% RA-rot null;
57.4% different-night null) — at rate_max=3 deg/day the pair cone in
dense ecliptic fields contains a plausible partner for roughly half of
*any* detections.  The tracklet label enriches better (4.91% real vs
3.20% null, all survivors; for unexplained only, 0.168% real vs 0.089%
null — about half of tracklet-labelled unexplained flashes would be
false even so).

### Sensitivity (28 nights, RA-rotation null, loose partners)

| Variant | known any | known tracklet | null any | null tracklet | unexplained any (real) | unexplained tracklet (real) |
|---|---:|---:|---:|---:|---:|---:|
| **base (above)** | 52.7% | 1.79% | 50.9% | 1.55% | 24.6% | 0.12% |
| rate_max=1.0 | 46.1% | 1.78% | 41.2% | 1.55% | 7.1% | 0.12% |
| rate_max=1.5 | 47.7% | 1.78% | 43.6% | 1.55% | 11.5% | 0.12% |
| mag_tol=1.0 | 51.3% | 1.75% | 48.9% | 1.53% | 21.8% | 0.12% |
| resid=1.5″ | 52.7% | 1.78% | 50.9% | 1.55% | 24.6% | 0.12% |
| all tightened | 45.3% | 1.75% | 40.2% | 1.52% | 6.3% | 0.11% |

Reading: tracklet labels are insensitive to all three tightenings
(false tracklets in dense fields are dominated by near-coincident
triples that fit any of these tolerances).  The pair label improves
mostly via rate_max: 1.0 deg/day loses 6.6 pp of (mostly false-driven)
known-any labelling while cutting real unexplained pair labels from
24.6% to 7.1%.  The measured known-rate distribution (99.9th =
0.62 deg/day) would support rate_max=1.0 on catalogued objects alone;
3.0 is retained only for fast uncatalogued NEOs that the catalogued
sample under-represents.  Parent decision; numbers for both.

### Fraction of `unexplained` labelled mover

40 subset nights, loose partners, frozen defaults: 47,119 unexplained
survivors; **24.9% labelled any mover, 0.17% tracklet**.  Split by
shadow (real labelling): in GEO umbra 413 unexplained, 64.6% any;
out of umbra 46,706, 24.5% any.  On the full 168-night survivors cache
(204,495 unexplained) the un-run remainder is expected to match these
rates within sampling error; the in-shadow unexplained count is small
(413 in 40 nights ⇒ ~1,700 survey-wide on tuning nights), so the
in-shadow percentage carries ±2–3 pp binomial error.

### Runtime

Median per-night labelling time on the contended server (40 subset
nights, nice 15): **0.019 s per 1k survivors** (self-pool) and
**0.038 s per 1k survivors** (loose partners; means are 0.04 and
2.58 s/1k — the loose mean is dragged by a few very dense nights and
by contention, so medians are the planning numbers).  At the subset
median (~14.5k survivors/night) that is ~0.3 s/night self-pool and
~0.6 s/night loose-pool.  Extrapolated to ~60M flashes over ~3,100
nights: roughly **0.5–2 hours single-core**, trivially parallel over
nights.  Memory is one night plus the sparse kept-pair graph (chunked
filtering bounds temporaries); peak RSS observed ~0.8 GB on the
largest calibration nights.

## Recommended freeze treatment

1. Adopt the defaults above (0.005–3.0 deg/day, 15 min, |Δmag|<=1.5,
   resid<=3″) as the **labelling** in `movers.label_movers`, loose
   partners, run per night at labelling time.  (If the parent prefers
   to trade NEO-tail coverage for a cleaner pair flag, rate_max=1.0 is
   the measured alternative — table above.)
2. **Do not use the pair label to remove or down-weight flashes in
   Q2/Q3 shadow-sensitive analyses.**  Its false rate is density- and
   region-dependent (68% in-shadow vs 49% out, RA-rotation null, all
   survivors; 22% vs 29% for unexplained under the two nulls), so
   pair-based cleaning would itself bias the shadow test.
3. The tracklet label may be used to *prioritise* Q3 dossiers and as a
   sensitivity subgroup, with its measured false rates attached
   (unexplained: 0.089–0.10% false vs 0.168% real).  Any future
   mover-cleaned shadow statistic should either use tracklets only or
   carry a density-stratified false-label correction measured the same
   way as here.
