# Q4: how a modern-like glint population would have looked on POSS-I plates

Simulation of preregistration section 10, last bullet, and plan Phase 9. Inputs are
**tuning nights only** (`blind.is_tuning`; the blind rule is respected: no main-sample
candidate data was read for any number below). Code: `src/glint_sim.py`
(sub-commands `extract` and `simulate`), tests `src/test_glint_sim.py` (30 passed).
The extraction ran on the server (`ubuntu-shared`, `src/jobs.sh run glintsim 6G`,
1,062 s) from a scratch copy in `/tmp/pn_glintsim/`; `simulate` runs anywhere.

## How to reproduce

```
# 1. extract (server checkout; 256 primary tuning nights, one without label files,
#    20240110, excluded): applies the frozen cuts C1-C7, labels trains and satellites,
#    measures the angular rate of a random sample of matched objects with SGP4.
src/jobs.sh run glintsim 6G -- nice -n 15 .venv/bin/python <scratch>/glint_sim.py extract \
    --root . --out /tmp/pn_glintsim/out
#    -> results/q4_glint_sim_inputs_*.csv (committed)

# 2. model (anywhere, reads only those CSVs and results/poss1_plates.csv)
python src/glint_sim.py simulate --inputs results --outdir results
#    -> results/q4_glint_sim_{predictions,plates,sensitivity,mag_distribution,mag_slopes,
#       omega_summary,trails,c5_check,peak_mags,shapes}.csv, results/q4_glint_sim.json

# 3. tests
python -m pytest src/test_glint_sim.py -q
```

## What the 1950s comparison means (read first)

No artificial satellites existed during POSS-I (1949–1956; the first launch was
1957-10-04). The 1950s rows of the prediction table are therefore **0 by construction**,
and the simulation is a *counterfactual*: it asks how many star-like glint images a
**modern** satellite population, placed over Palomar in 1950, would have put on a
50-minute 103aE plate, and what the VASCO count of ~170 transients per plate would then
imply about that population's size. Nothing here claims POSS-I transients are glints.

## Model

A glint is a flash of duration $t$ and peak magnitude $m_{\rm peak}$ with fluence
$F = f_{\rm peak} t$. Three conversions, each unit-tested:

- **ZTF fluence.** A 30 s ZTF exposure records the flash diluted over the exposure:
  $m_{\rm ZTF} = m_{\rm peak} - 2.5\log_{10}(T_{\rm exp}/t)$ (`glint_peak_mag`).
  `magpsf` is that exposure-averaged magnitude.
- **Plate equivalent magnitude.** The same fluence on a plate of exposure $T_p$ looks
  like a constant source of magnitude
  $m_p = m_{\rm ZTF} + 2.5\log_{10}(T_p/T_{\rm exp})$ (`plate_equivalent_mag`), i.e.
  **+5.00 mag** for 50 min vs 30 s. A flash that ZTF sees at 15 is a 20th-magnitude
  source on the plate. Band: the glint is reflected sunlight, so g and i are put on the
  r system with the solar colours $g-r = 0.44$, $r-i = 0.11$ (Willmer 2018); the plate
  band is taken as r-equivalent (offset 0, swept ±0.5 mag).
- **Trail and penalty.** The image moves at angular rate $\omega$ (relative to the
  guided stars) during the flash, trail length $L = \omega t$
  (`trail_length_arcsec`). The second-moment elongation is
  $\sqrt{e_0^2 + L^2/(12\sigma^2)}$ (`moment_elongation`), so "point-like" (elongation
  ≤ 1.5, the C5 criterion) means $L \le 1.645\,{\rm FWHM}$ = 4.9″ at the assumed 3.0″
  plate FWHM. Spreading a fixed fluence over a trail costs, in a sky-limited matched
  filter, $\Delta m = 1.25\log_{10}(1 + L/(k\,{\rm FWHM}))$ mag (`detection_penalty_mag`),
  $k = 2$ baseline. A glint is plate-detected iff $m_p + \Delta m(L) \le m_{\rm lim}$
  (`detection_length_limit`).

**Sky check.** At 21 mag/″² the sky inside a 3″ × 6″ aperture is magnitude 17.9, so a
20th-magnitude point source carries 0.14 of the sky fluence in its aperture
(`source_to_sky_ratio`): the detection is sky/grain limited, which is the regime the
penalty formula assumes, and the plate limit of 20.0 is used directly rather than
re-derived from the sky.

**Rates.** Glint events are Poisson in area × time, so one ZTF flash represents
$A_p T_p / \sum_i A_i T_i$ plate events (`plate_events_per_flash`). Two corrections turn
the observed flashes back into the parent event population:

1. **C5 loss.** The flash sample passed the point-like cut C5, which removes events with
   $L > 1.645 \times$ image seeing. Each flash is weighted by $1/P({\rm pass\,C5})$ for its
   class, with the $\omega$ sample itself reweighted the same way (the SGP4 $\omega$'s
   are measured on C5 survivors and are biased low). The weight is floored at 20×.
2. **Other cuts × recall.** Of the glint-train pool members that pass C5 on their own,
   0.539 survive C1–C4, C6, C7 (`completeness_from_pool`, measured); times the 0.917
   alert-stream recall plateau (`docs/detection_rate.md`) gives 0.495. This is the
   weakest correction — see the sensitivity table.

Every probability is an expectation over 400,000 draws of $(\omega, t)$ per class
(`length_sample`, `ecdf`); night-bootstrap 16–84% ranges are in the prediction table.

## Inputs measured on tuning nights

255 primary tuning nights (256 selected, 20240110 excluded for missing label files),
3,764,533 images (2,818,053 deg² summed with overlaps; $\sum A_i T_i = 8.56\times10^7$
deg² s), 4,527,468 C1–C7 survivors. Glint flashes: **45,590** (satellite-matched or
train members) — LEO 26,557, MEO 4,109, GEO 6,068, train members with no catalogued
match 8,856. Median ZTF seeing 2.10″; star-labelled flashes have median `elong` 1.1185
(used as the un-trailed base elongation $e_0$).

**Angular rates** (SGP4, topocentric, relative to the stars; 400 random matched flashes
per class, `q4_glint_sim_omega_summary.csv`):

| class | $\omega$ q16/q50/q84 (″/s) | median alt. (km) | median range (km) |
|---|---|---|---|
| LEO | 774 / **1339** / 1978 | 785 | 1025 |
| MEO | 16.9 / **34.4** / 165 | 18,140 | 19,270 |
| GEO | 14.5 / **14.9** / 15.1 | 36,000 | 38,270 |

The GEO rate is the sidereal rate, as it must be for a geostationary object seen from a
star-guided plate. Train spans (extent/exposure, a lower bound on $\omega$) corroborate
the GEO pool choice below: median 13.5″/s for trains with a catalogue match and
15.3″/s without.

**Brightness.** Plate-equivalent magnitudes of the flashes
(`q4_glint_sim_mag_distribution.csv`) peak at $m_p \approx 22$–25, i.e. ZTF magnitudes
17–20. Only **267 of 45,590 flashes** are brighter than the plate limit of 20.0
(ZTF ≲ 15.0), so the plate-visible population is the extreme bright tail of the ZTF one.
Fitted count slopes over $m_p \in [20.5, 22.5]$ (`q4_glint_sim_mag_slopes.csv`,
$dN/dm \propto 10^{\alpha m}$): LEO $\alpha = 0.51$, MEO 0.55, GEO 0.29, unmatched
trains 0.41 per mag. Because the empirical bright tail is this well sampled, no
power-law extrapolation to the plate limit is used: the prediction counts the measured
flashes and applies the trail penalty analytically. (The bright end falls off faster
than the fitted slope — ZTF saturates near magnitude 12–13 — so an extrapolation would
overstate it; the stress-test row below bounds that direction instead.)

**Peak magnitudes** (`q4_glint_sim_peak_mags.csv`, r-equivalent, medians): with the
literature durations, LEO 7.8 (1 ms), MEO 7.2 (1 ms), GEO 11.5 (0.2 s). The GEO value
sits inside Nir et al.'s typical 9–11 peak range, which is an independent consistency
check on using 0.1–0.3 s for GEO.

## Assumptions

| quantity | baseline | range swept |
|---|---|---|
| plate exposure / area | 50 min / 43.5 deg² | 40, 70 min |
| plate limiting magnitude (103aE, red) | 20.0 | 19.0, 21.0 |
| plate FWHM | 3.0″ | 2.0, 4.0, 5.8″ (VASCO red-FITS median) |
| plate pixel scale | 1.70″/px (25.28 µm × 67.2″/mm) | — |
| adopted sky (check only) | 21 mag/″² | 20.5, 21.5 |
| plate band offset vs ZTF r | 0 | ±0.5 mag |
| trail aperture $k$ | 2 FWHM | 1, 3 |
| unmatched-train $\omega$ pool | GEO rates | LEO, MEO rates |
| glint duration, LEO/MEO/unmatched | 0.1–10 ms, log-uniform (Karpov & Peloton 2022) | fixed 0.1 ms, 1 ms cap, fixed 10 ms |
| glint duration, GEO | 0.1–0.3 s, uniform (Nir et al. 2021) | fixed 0.1 s, 0.3 s |
| completeness (other cuts × recall) | 0.495 measured | 1.0, 0.05 stress test |
Two of these deserve a sentence each.
- **Pixel scale.** The assignment's "~1.1″/px" does not match the plate headers
  measured for this catalogue (`PLTSCALE` 67.2″/mm, `XPIXELSZ` 25.2845 µm → 1.70″/px;
  footprint 355 mm = 6.61°). The header value is used.
- **Plate FWHM.** The VASCO red-FITS equivalent-circle FWHM has median 5.8″ over all
  107,848 measured transients, but that estimator (area above half maximum, on sources
  at SNR ≈ 12) inflates the width of faint images relative to the stellar PSF. The
  baseline 3.0″ is the usual POSS-I stellar image size; the sensitivity table includes
  5.8″ and the conclusion does not change.

**Duration model.** 0.1–10 ms (Karpov & Peloton) is applied to LEO, MEO and unmatched
trains, and 0.1–0.3 s (Nir) to GEO. What the data say about this is in *Shapes* below:
the train pool is dominated by slow (MEO/GEO-rate) trains, so the LEO 10 ms end matters
less than the prior suggests. Both choices are therefore carried as sensitivity rows.

Baseline, pooled tuning nights (`q4_glint_sim_predictions.csv`):

| class | ZTF flashes | events/plate at ZTF depth | plate-detected/plate | of which point-like | VASCO/predicted |
|---|---|---|---|---|---|
| LEO | 26,557 | 121 | 0.52 | 0.44 | 324 |
| MEO | 4,109 | 12.9 | 0.13 | 0.13 | 1260 |
| GEO | 6,068 | 31.3 | 0.24 | 0.24 | 705 |
| trains, unmatched | 8,856 | 28.7 | 0.04 | 0.04 | 4575 |
| **all** | **45,590** | **194** | **0.94** [0.83, 1.05] | **0.85** | **181** |
Per-plate detected counts, summed over the 635 catalogue plates with each plate's own
exposure and footprint (`q4_glint_sim_plates.csv`): **599 events in total**, against
107,875 VASCO transients.

By era (all classes): 2018–2019: 0.56/plate; 2020–2022: 1.16; 2023–2024: 0.68;
2025–2026: 1.06 — with events at ZTF depth rising from 93 to 325 per plate, i.e. the
modern glint rate has roughly tripled since 2018–19 (the per-image rate rises from
0.0057 to 0.0202 flashes/image), consistent with the megaconstellation build-up, while
the plate-detected count stays near one per plate because the extra flashes are faint.
The 1950s row is 0 by construction (see the first section).

**The depth point.** At ZTF depth the same population would put ~194 events on a plate —
the same order as the 170 VASCO transients per plate. Those events are simply 2–5 mag
too faint for a 50-minute plate: only the fluence of the brightest 267 flashes clears
magnitude 20. So the VASCO count, read as glints, would require a population
**~180× larger** than today's satellite population at the same brightness distribution
(or 50× if the plate limit were 21.0) — and, since no satellites existed, the transients
cannot be that population at all.

**Sensitivity** (`q4_glint_sim_sensitivity.csv`, detected/plate): plate limit 19.0 → 0.34,
21.0 → 3.35; band offset ±0.5 mag → 1.57 / 0.57; FWHM 2″/4″/5.8″ → 0.89 / 0.97 / 1.00
(point fraction 0.78 / 0.94 / 0.96); exposure 40/70 min → 0.97 / 0.87. No plausible plate
parameter brings the count near 170. The three stress rows that move it most are
modelling choices, not plate properties:

- durations fixed at 10 ms for LEO/MEO/unmatched: **5.2/plate, point fraction 0.10** —
  the C5 correction then inflates the parent population 8.8×, and almost all of it is
  trailed. This is the one assumption that changes the *shape* conclusion, and it is
  disfavoured by the train pool (below).
- GEO durations fixed at 0.3 s: 3.0/plate (the C5 correction again).
- completeness 0.05 instead of 0.495: 9.3/plate. Justification and caveat below.

## Trails

Median-omega trails (`q4_glint_sim_trails.csv`); plate FWHM 3.0″, point-like limit
4.93″, ZTF seeing 2.10″:

| class | duration | trail | plate elongation | penalty | ZTF elongation | passes ZTF C5 |
|---|---|---|---|---|---|---|
| LEO | 0.1 ms | 0.13″ | 1.00 | 0.01 mag | 1.12 | yes |
| LEO | 1 ms | 1.34″ | 1.05 | 0.11 mag | 1.20 | yes |
| LEO | 10 ms | 13.4″ | 3.19 | 0.64 mag | 4.47 | **no** |
| MEO | 0.1–10 ms | 0.003–0.34″ | 1.00–1.00 | ≤0.03 mag | 1.12 | yes |
| GEO | 0.1 s | 1.49″ | 1.06 | 0.12 mag | 1.22 | yes |
| GEO | 0.3 s | 4.47″ | 1.42 | 0.30 mag | 1.83 | **no** |

So on the plate, LEO glints are points unless they last close to the 10 ms cap, MEO
glints are points at every literature duration, and GEO glints are points over the
whole Nir range (0.3 s is borderline: elongation 1.42 against the 1.5 criterion).

## Shapes: ZTF versus POSS-I

Measured ZTF shapes (`q4_glint_sim_shapes.csv`): median `fwhm_ratio` / `elong` are
1.159 / 1.090 for satellite-matched LEO, 1.218 / 1.136 for MEO, 1.198 / 1.118 for GEO,
1.192 / 1.115 for train members (1.208 / 1.117 in the pre-C5 pool), against the
star-labelled reference 1.109 / 1.119. In other words **the alert-table shape columns
do not separate the classes**: every population sits within ~0.1 of the stellar
reference in both measures, and every survivor has elong ≤ 1.5 because C5 enforced it.
The train pool is more informative here because it was not cut on shape: 92.0% of its
members pass the C5 window (0.6–1.6 × seeing and elong ≤ 1.5; 99.9% pass the elong part
alone — `elong` is capped at 1.6 in the alert tables, so the elong half of C5 is barely
binding, and the losses are in the FWHM window).

Model pass fractions at the pool members' own seeing (`q4_glint_sim_c5_check.csv`):
LEO prior 0.69, MEO prior 0.99, GEO (Nir durations) 0.56. The observed 0.92 sits between
the LEO and MEO predictions and, with the train-span evidence above (median
extent-based rate ≈ 15″/s, i.e. GEO-like), says the pool is dominated by slow
high-orbit trains. Two consequences, both stated rather than hidden:

- The LEO 10 ms fixed-duration stress row (5.2/plate, 90% trailed) is inconsistent with
  the pool: if LEO trains lasted 10 ms, only ~31% of fast LEO glints would pass C5 and
  the pool would be far more depleted than observed. The baseline keeps the literature
  0.1–10 ms log-uniform prior, worth a factor 1.36 from the C5 correction; removing the
  correction gives 0.70/plate (row above).
- The `elong` statistic itself does not track true elongation at these magnitudes: GEO
  flashes at 0.3 s should measure elong ≈ 1.83, yet 100% of observed GEO flashes have
  elong ≤ 1.5 (median 1.118, max 1.500). Either GEO glints are shorter than 0.3 s, or
  the alert elongation is a truncated/noisy estimator. The plate predictions use the
  geometric moment model, not this column, so the discrepancy affects the GEO C5
  correction only (bounded by the "GEO fixed 0.1 s" row: 0.87/plate).

**POSS-I side.** The SUPERVIKTIG `psf_ratio` and `elongation` columns are populated for
only 261 and 319 of the 107,875 rows (0.24% and 0.30%), so they describe a small,
hand-inspected subsample, not the catalogue: median psf_ratio 0.82 (84% ≤ 1.0), median
elongation 2.06 with only 25.7% ≤ 1.5. The VASCO-ML feature cache carries red-FITS
morphometry for 107,848 rows of the same catalogue and is used as the catalogue-wide
shape measurement, with the caveat that its FWHM estimator behaves differently from the
stellar PSF: median axis ratio $a/b = 1/(1-\epsilon) = 1.21$, 81.8% ≤ 1.5 (73.2% at
red-FITS SNR ≥ 15, where the measurement is cleaner and the sources more elongated).

Predicted plate shapes (`q4_glint_sim_shapes.csv`), fraction with elongation ≤ 1.5:
LEO parent population 0.78, plate-detected 0.86; MEO 0.99 / 1.00; GEO 0.97 / 1.00;
median predicted elongations 1.05 (LEO detected), 1.00 (MEO), 1.20 (GEO). Against the
POSS-I numbers (0.26 in the inspected subsample, 0.82 catalogue-wide at the same
threshold, median 1.21–2.06), a glint population would look **rounder than the VASCO
transients**, not more elongated: the predicted median elongations (1.0–1.2) match the
catalogue-wide red-FITS median of 1.21 but not the inspected subsample's 2.06, and the
predicted psf ratios (median 1.0–1.2) are consistent with the observed 0.82 given that
the SUPERVIKTIG ratio is measured against local comparison stars, not a global PSF.

## Plain conclusions

1. **Counts.** A modern-like glint population at today's rates would produce about
   **one plate-detected glint per POSS-I plate** (0.94, night-bootstrap 16–84% range
   0.83–1.05; 599 over the 635 catalogue plates), of which **~91% would be point-like**
   and ~9% short trails. The VASCO catalogue holds **~170 transients per plate**
   (107,875 over 635 plates), a factor **~180** more. No plate parameter within its
   plausible range closes that gap (best case, limit 21.0: 3.4/plate, factor 51).
2. **Depth, not rate, is the binding constraint.** The same population puts ~194 events
   per plate at ZTF depth — the VASCO order of magnitude — but a 50-minute plate records
   each flash 5 mag fainter than ZTF does, and only 267 of 45,590 measured flashes are
   bright enough to survive that. A glint explanation of the VASCO counts would need a
   population ~180× today's at the same brightness distribution (and, in the 1950s,
   there were no satellites at all).
3. **Shape.** Glints on a plate are predicted to be mostly point-like (91% with
   elongation ≤ 1.5; median elongation 1.0–1.2 by class), because the dominant rates are
   slow (MEO 34″/s, GEO 15″/s) and only the longest LEO flashes (≥10 ms at 1340″/s) trail
   beyond the seeing. That is rounder than the VASCO transients as measured in the
   inspected subsample (median elongation 2.06, 26% ≤ 1.5) and comparable to, slightly
   rounder than, the catalogue-wide red-FITS axis ratios (median 1.21, 82% ≤ 1.5). The
   shape question therefore does not rescue a glint interpretation either; the one
   modelling choice that would make glints mostly trailed (all LEO flashes lasting
   10 ms) is the one the train pool's 92% C5 pass rate rules out.
4. **Uncertainties that matter.** The count is most sensitive to (a) the bright-end
   completeness correction — train-pool members brighter than the plate limit survive
   the non-C5 cuts only ~5% of the time, versus 55% for faint members, partly because
   the bright pool is contaminated by asteroids and subtraction artefacts rather than
   lost glints; the stress row at completeness 0.05 gives 9.3/plate, still a factor 18
   short — and (b) the duration priors, which enter only through the C5 correction.
   Neither changes any conclusion above.

## Caveats

- Photographic response is not a linear fluence recorder: reciprocity failure (Schwarzschild
  exponent < 1 for 103aE) means a 1 ms flash at peak magnitude 8 delivers less effective
  density than the same fluence spread over minutes, and a saturated core blooms.
  Both effects are unmodelled and would, if anything, remove bright short flashes —
  the direction that lowers the predicted count.
- `magpsf` is a PSF-fit flux on the difference image. For a flash trailed across many
  pixels during its duration the PSF fit is biased low; such flashes are exactly the
  ones C5 removed, and the correction for them is statistical (item 1 above), not
  per-flash.
- The red-FITS morphometry in `feature_cache.parquet` is a supplement to the
  SUPERVIKTIG columns named in the assignment; its FWHM estimator is not the stellar
  PSF, and both are reported separately in `q4_glint_sim_shapes.csv`.
- One primary tuning night (20240110) was excluded for missing satellite labels, and
  C2 isolation is counted over tuning nights only (incomplete, as in the main analysis).
