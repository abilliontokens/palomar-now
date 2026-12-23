# Pre-registration: "Palomar Now"

**Version 1.0, committed 2026-12-22**, before any candidate-level analysis. The git commit that adds this file is its timestamp; the repository is public (github.com/abilliontokens/palomar-now).

State at the time of writing: the bulk download (Phase 3) has started. Only per-night counts written by the download job (number of alerts, of loose one-offs, of images) have been looked at. No candidate has been inspected, no shadow fraction has been computed on alert data, and no cut has been tuned.

The owner of the study was away when this was written and asked for the work to continue without waiting for review. Any later change made after their review is logged in section 11 as an amendment, with its date, before the 90% sample is opened.

## 1. Questions

- **Q1.** How often do one-off star-like flashes occur in the public ZTF alert stream, per unit of exposure, and what fraction are catalogued satellites and debris, glint trains, asteroids, stellar flares or artifacts?
- **Q2.** The POSS-I shadow test, run on ZTF with an expected count built from where ZTF actually observed: is there an in-shadow deficit, how large is it, and is it significant?
- **Q3.** After every known cause is removed, is anything left, especially inside the fully dark shadow?
- **Q4.** Does the same code and statistic give a deficit on the POSS-I transient catalogue, and would a modern-like glint population look like the plate transients?

## 2. Data

- **Alerts.** Every public ZTF alert in the UW nightly tarballs `ztf_public_YYYYMMDD.tar.gz`, 2018-06-01 to the last night listed when the stream job is started for the final time (the `_programid3` Caltech tarballs are excluded). Streamed by `src/stream_uw_alerts.py`, which keeps (a) all positive alerts with packet `ndethist <= 2`, (b) a 1% hash sample of every alert (`crc32(str(candid)) % 100 == 0`), (c) one row per image (`pid`) that produced any public alert.
- **Images (denominator).** The set of quadrant images (`pid`) that produced at least one public alert, joined on `pid` to IRSA `ztf.ztf_current_meta_sci` (corners, `obsjd`, `exptime`, filter, `maglimit`, `seeing`, `airmass`, `infobits`). The IRSA table has no program ID, so the alert-derived `pid` set defines which images were public. An image that produced no alert at all could not have produced a candidate either, so it correctly drops out.
- **Satellites.** Space-Track TLEs: yearly bundles to 2020; `gp_history` in 7-day windows from 2021. Full SATCAT (including decayed objects).
- **Controls.** Fink satellite-glint tracklets (`/api/v1/tracklet`, Karpov & Peloton method); known Solar System objects (`ssdistnr`, `ssnamenr` in the alert; SkyBoT on survivors); PS1 / Gaia DR3 stars.
- **POSS-I.** `data/SUPERVIKTIG_HELAVASCO_validated_v4.csv` (107,875 rows) and `data/vasco_catalog_v2.0.0.csv` from `github.com/dca-doherty/VASCO-ML` (MIT), plus DSS plate headers for plate centres and exposure times.

## 3. Blind split

- A night is a **tuning night** if `int(sha256("palomar-now-2026-12-22:" + YYYYMMDD).hexdigest(), 16) % 10 == 0`, about 10% of nights. Everything else is the **main sample**.
- Candidate-level data from the main sample are not looked at (no tables, plots, counts by cut, or shadow fractions) until the cuts and every threshold in section 4 are frozen in an amendment (section 11).
- Allowed on all nights before the freeze: image-level quantities that carry no candidate information (the denominator, image counts, coverage maps, depth distributions), software checks that only verify a file parses, and per-night totals already printed by the download log.
- After the freeze the pipeline runs once on the main sample. Any later change is reported as a deviation, together with the result before the change.

## 4. Candidate definition

Cuts are applied in this order. Every cut's removed count is recorded in a cut-flow table (rule 6 of the plan). Thresholds marked *(tuned)* start at the given default and may be changed only using tuning nights, with the reason logged; the final values are frozen in the amendment.

| # | Cut | Default |
|---|---|---|
| C1 | Positive subtraction (`isdiffpos` t/1), packet `ndethist == 1` | fixed |
| C2 | Isolation: no other kept alert (any filter, any field) within 1.5″ at any time 2018–2026. Positions with `ndethist == 2` alerts count as repeats. | fixed |
| C3 | Real/bogus: `drb >= 0.5` where `drb` exists, else `rb >= 0.55` (Karpov & Peloton) | *(tuned)* |
| C4 | Clean pixels and position: `nbad == 0`, `mindtoedge >= 20` px | fixed |
| C5 | Point-like: `0.7 × seeing_px <= fwhm <= 1.5 × seeing_px` (image seeing from IRSA, 1.01″/px), `elong <= 1.5` | *(tuned)* |
| C6 | Not a cosmic ray or subtraction residual: outside the Karpov & Peloton `distnr/magnr` locus as coded in Fink (`distnr < 2` and `magnr − magpsf < 1` and `magnr − magpsf < −4(log10 distnr + 0.2)` removes) | fixed |
| C7 | Image quality: IRSA `infobits == 0` for the image | fixed |

Passing C1–C7 makes a **one-off flash**. One-off flashes are then labelled (not removed) into groups, in this priority:

| Group | Rule |
|---|---|
| **train** | belongs to a glint train found by our port of Fink's `extract_tracklet_number` (≥ 5 alerts on one great circle within 5″, same exposure) run on all C1-passing alerts of the exposure |
| **satellite** | lies on the predicted path of a catalogued object during the exposure (section 6) |
| **asteroid** | `0 <= ssdistnr <= 10″`, or a SkyBoT object within 10″ (checked on survivors) |
| **star** | PS1 source within 1.5″ with `sgscore1 >= 0.5`, or Gaia DR3 source within 1.5″ |
| **unexplained** | none of the above |

## 5. Shadow geometry

- Implementation: `src/shadow_indep.py` (cone umbra and penumbra; observer at Palomar; ICRS sightline; mid-exposure time `jd + exptime/2`). `src/shadow_es.py` (Nir's `earthshadow`) is the cross-check; `src/test_shadow_agreement.py` must pass. Measured agreement on 2026-12-22: 0.0054° maximum difference in the geocentric angle.
- **Primary region:** geometric umbra (Earth radius 6,371 km, solar radius 696,000 km, true Sun distance) at **orbit radius 42,164 km**.
- **Fully dark shadow (DFS):** geocentric angle at least 2° inside the geometric umbra edge (the refraction fringe used by Nir and by Villarroel et al.).
- Other altitudes, reported as secondary results: 2,000, 10,000 and 20,000 km above the surface (radii 8,371, 16,371, 26,371 km).
- Sightlines below 10° altitude are dropped (none should exist in ZTF data).

## 6. Satellite matching

- SGP4 with, for each object, the last TLE whose epoch is before mid-exposure and no more than 3 days old (flag ages 3–14 days; no match beyond 14 days).
- Predicted track: the object's topocentric path from Palomar between exposure start and end. A flash matches if its cross-track distance from the path is below `d_x` and it lies within the path's extent plus `d_a`.
- `d_x` and `d_a` are calibrated on Fink glint tracklets from tuning nights: the smallest values that match 90% of tracklets that have any catalogued object within 0.5°. The false-match rate is measured by repeating the match with each candidate's time shifted by ±1 h and ±2 h; it is reported per altitude class.

## 7. Main statistic (Q2)

For a group of flashes and a shadow region:

- **Observed:** `O` = number of flashes inside the region (by their own sightline and time).
- **Expected:** `E = Σ_s ρ_s A_s^shadow`, summed over strata `s` = filter × 0.5-mag bins of image `maglimit` × three bands of Galactic latitude (|b| < 15°, 15–30°, > 30°) × year. Here `ρ_s` is the group's flashes per unit image area over all images in the stratum, and `A_s^shadow` is the image area in the region (each quadrant's area fraction inside the region from a 7 × 7 grid of sightlines across its corners).
- **Ratio** `R = O / E`. Uncertainty from a **night bootstrap**: resample nights with replacement 10,000 times, recompute `O` and `E`; percentile 95% interval.
- **Significance:** two-sided bootstrap p-value for `R = 1`. A deficit or excess is called significant if `p < 0.0027` (3σ). The primary test is the **one-off flash** sample (all groups) in the primary region; this is the single confirmatory test of the study.
- Also reported, as sensitivity analyses with no claims attached: area-only weighting (no strata), depth-weighted (`10^(0.6 maglimit)`), and a hemispheric expectation like the one used in the 1950s analyses.

## 8. Controls (must behave as stated before Q2 is interpreted)

| Control | Expectation |
|---|---|
| satellite group | `R` well below 1 in the primary region; `R` compatible with 0 in the DFS at the object's own altitude |
| train group | `R < 1` |
| asteroid group | 95% interval contains 1 |
| star group | 95% interval contains 1 |
| 1% sample of all alerts | 95% interval contains 1 |
| placebo regions: the same-size circle displaced ±30° in ecliptic longitude from the anti-solar point | 95% interval contains 1 for every group |

If a negative control fails, the method is treated as broken: the cause is found and fixed (as a logged deviation) before any Q2 result is stated.

## 9. Q3: what counts as left over

- A flash in the **unexplained** group that lies in the DFS at 42,164 km gets a dossier (plan Phase 8). Unexplained flashes outside the shadow are counted and summarised, not individually followed.
- **Tier 2** (plan section 7): three or more unexplained flashes in one exposure on one great circle within 5″ (the train rule relaxed from 5 to 3), or two or more unexplained flashes within 1.5″ of one another on different nights.
- No public claim before Tier 3 (independent confirmation).

## 10. Q4: POSS-I

- The same `shadow_indep.py`, the same region definitions, and plate mid-exposure times from DSS headers where available, otherwise 08:00 UTC on the observation date (Doherty's choice), with ±2 h reported as a sensitivity range.
- **Primary expectation:** within-plate (conditional) — `E = Σ_plates N_p f_p`, where `N_p` is the plate's transient count and `f_p` the plate's area fraction inside the region. This removes plate-to-plate differences in transient counts, which is the point Watters et al. and the seti-tools ledger raise.
- Also reported for comparability: the area-weighted plate-coverage expectation, Doherty's equal-plate expectation, and the hemispheric expectation.
- Shuffled-plate null: transient positions are kept and plate times are permuted among plates of the same season; 10,000 permutations.
- Glint simulation for 50-minute plates: a modern glint population at the ZTF-measured rate and brightness distribution, convolved with the plate exposure; reported as point-source versus trail fractions and expected counts per plate.

## 11. Amendments

Each amendment gets a dated entry here, stating what changed and why, committed before the main sample is opened.

### Amendment 1 (2026-12-22): decided on tuning nights and on image-level data only

The evidence for each item is in the file named. None used main-sample candidate data.

1. **Train rule (section 4).** The glint-train finder runs on Fink's production pool, the C1-passing alerts with `rb >= 0.55`, instead of on all C1-passing alerts.
   - With this pool the port reproduces the Fink service exactly on tuning night 2019-11-19: 14 trains and 128 alerts, identical IDs.
   - Without it, precision is 0.48. The unrestricted pool is also O(N³)-slow on dense exposures.
   - Evidence: `src/tracklets.py`, lab notebook.
2. **C5 point-like window (section 4).** `0.6 × seeing_px <= fwhm <= 1.6 × seeing_px`, replacing 0.7–1.5; `elong <= 1.5` is unchanged.
   - On tuning nights it raises train retention from 39% to 68% and asteroid retention from 87% to 92%.
   - Evidence: `docs/tuning_notes.md`.
3. **Star group (section 4).** The Gaia part of the star label uses the alert's own `neargaia` field (nearest Gaia source within 1.5″) instead of a Gaia DR3 cross-match. The CDS cross-match service took over 10 minutes for 2 rows, which rules it out for millions of flashes. Gaia DR3 is checked for every dossier candidate (section 9).
4. **Satellite matching (section 6).**
   - The calibration set is redefined as **secure** tracklets: Fink glint trains with a catalogued object within 0.05°.
     - The preregistered 0.5° neighbourhood admitted chance neighbours in the dense LEO population: 23 of 33 LEO tracklets have no catalogued object within ~800″ even with ±120 s time shifts.
     - At the 0.5°-based thresholds, LEO false matches reached 42–55% per flash.
   - Thresholds are set per altitude class of the matched object. The cross-track distance `d_x` is the secure-set per-flash 90th percentile. The along-track overshoot `d_a` is the secure-set 99th percentile, because a tolerance of 0 (the 90th percentile) is fragile and the 99th percentile costs no measurable false matches.
     | Class | `d_x` | `d_a` |
     |---|---|---|
     | GEO | 7.6″ | 49″ |
     | MEO | 31.8″ | 82″ |
     | LEO | 88.1″ | 580″ |
   - Measured on tuning nights (±1 h and ±2 h shifts pooled):
     - per-flash completeness: 89.0% GEO, 89.5% MEO, 89.8% LEO;
     - false matches: 0.10% of tracklets and 0.96% of flashes (LEO 2.1%, MEO 0.13%, GEO 0.02%).
   - The matcher uses, for each object, the last TLE at or before mid-exposure, no more than 14 days old.
   - Evidence: `docs/satmatch_calibration.md`.
5. **Image area in the region (section 7).** The 7 × 7 grid uses cell-centre sightlines (midpoint rule), not corner-to-corner endpoints. The endpoint grid biased R by +2.3% in simulations with uniform flash positions; the midpoint grid gives R = 1.002. Evidence: `docs/power_tests.md`.
6. **Placebo regions (section 8).** Placebos are evaluated for both the umbra and the DFS at 42,164 km. The DFS placebos are additional controls.
7. **Truncated nights (section 2).** Some UW tarballs contain a tar archive cut off partway, for example 20200211: GNU `tar` stops after 103,241 of its members although the gzip download is complete. These nights are flagged `truncated` and excluded from the primary analysis, both the flashes and the images. Including them is reported as a sensitivity check. Evidence: lab notebook.

Still open before the cuts are frozen: C3 in the `drb` era (the `drb` field is absent before 2019-06-06), and the final tuning-night cut-flow with these changes. They are fixed in Amendment 2, which freezes every threshold.

### Amendment 2 (2026-12-23): the freeze

Every item below was decided using tuning nights and image-level data only. No main-sample candidate data has been read. The owner was away and asked for the work to continue without waiting; the choices below are the conservative options, and the evidence is in `docs/control_check_tuning.md` (sections Attribution, Final checks, Placebo calibration), `docs/asteroid_relabel.md`, `docs/movers.md` and the lab notebook. After this commit the pipeline runs once on the main sample; any change after that is a reported deviation, with the result before and after.

**A. Cuts (section 4, all frozen)**

| Cut | Frozen rule |
|---|---|
| C1 | `isdiffpos` t/1 and packet `ndethist == 1` |
| C2 | no other kept alert (packet `ndethist <= 2`, any filter, field or night 2018–2026) within 1.5″ |
| C3 | `drb >= 0.5` where `drb` exists, else `rb >= 0.55` (unchanged; in the `drb` era it keeps 99.1% of known asteroids) |
| C4 | `nbad == 0`, `mindtoedge >= 20` px |
| C5 | `0.6 × seeing_px <= fwhm <= 1.6 × seeing_px`, `elong <= 1.5` (Amendment 1) |
| C6 | Fink `distnr/magnr` locus rule |
| C7 | IRSA `infobits == 0` |

**B. Group labels (priority order: train, satellite, asteroid, star)**
- **train:** port of Fink's tracklet finder on the `rb >= 0.55` pool (Amendment 1).
- **satellite:** Amendment 1 thresholds, with TLEs taken as of the start of each 12-hour block (at most 12 h older than exact as-of). Labelling runs with at most 2 workers in an 8 GB scope.
- **asteroid:** alert `ssdistnr` in [0, 10″], **or** a known object within 10″ at mid-exposure in today's catalogue. Today's catalogue is MPCORB plus comets downloaded 2026-12-22 (1,603,921 objects), propagated with kete 3.3.0 (`src/run_astlabel.py`). The second criterion was added because the alert-time label misses known, mostly numbered, asteroids on some nights (40,833 flashes on tuning nights), which produced a spurious in-shadow excess.
- **star:** (`distpsnr1` in [0, 1.5″] and `sgscore1 >= 0.5`) or `neargaia` in [0, 1.5″].
- **unexplained:** none of the above.
- Measured with time-shifted labels, all proximity labels remove flashes equally inside and outside the shadow (expected R with no signal 1.0004).
- The moving-object pair label (`src/movers.py`) is not used to remove flashes, because its chance rate differs by region (68% in the umbra, 49% outside). The ≥3-epoch tracklet label only ranks Q3 candidates.

**C. Nights and images**
- Excluded from the primary analysis: truncated nights; nights without IRSA image metadata (IRSA had published nothing after mid-Oct 2026 by 2026-12-22; the chunks from 2026-10-b onward are re-fetched right before the main run); nights lacking satellite or asteroid label files. The runner refuses to run otherwise.
- Image area per region: the 7 × 7 midpoint grid (Amendment 1).
- **Strata:** filter × 0.5-mag `maglimit` bin × Galactic-latitude band × year × **ecliptic-latitude band** (|β| < 10°, 10–30°, > 30°) × **night**. This is the within-night estimator `eclnight` (`shadow_stat.within_night_ratio`). Ecliptic bands were needed: without them, known asteroids give R = 5.0. The night stratum makes R insensitive to night-to-night rate changes.

**D. Primary test (replaces section 7's single confirmatory test)**
- **Sample:** unexplained one-off flashes in the **g and r** bands.
  - The i band appears in the public stream only in 2025–26. On tuning nights it carried most of an unexplained deficit (i: R = 0.56; g+r: 0.95), concentrated on four nights. Its behaviour is not understood, so it is reported as a secondary result.
  - This restriction was chosen after seeing tuning data. It moves the tuning estimate toward 1, not toward a signal.
- **Region:** geometric umbra at 42,164 km.
- **Statistic:** R = O/E with the within-night estimator and a 10,000-replicate night bootstrap.
- **Systematic term:** the same estimator in 12 placebo regions (the anti-solar direction rotated by ±20°, ±30°, ±45°, ±60°, ±90° and ±120° in ecliptic longitude), computed on the main sample. σ_sys² = max(0, var(R_placebo) − mean(bootstrap variance of R_placebo)).
  - The tuning nights showed scatter between placebo regions well beyond the bootstrap (the −30° placebo gave 1.32 [1.11, 1.54]); σ_sys was 0.096 there.
- **Detection:** a deficit (or excess) is claimed only if **both** tests below give p < 0.0027 (3σ, two-sided) with the same sign (`shadow_stat.calibrated_significance`):
  1. against 1: z = (R − 1) / sqrt(boot_var + σ_sys²);
  2. against the placebos: z_c = (R − mean R_placebo) / sqrt(boot_var + σ_sys² + var(R_placebo)/12).
  - Both are required because the placebos average above 1 (1.10 for g+r on tuning nights), and neither reference level alone is beyond dispute.
- **Tuning-night values:** R = 0.949 [0.82, 1.09]; z = −0.43 (p = 0.67); z_c = −1.19 (p = 0.23). There is no deficit in the tuning sample.
- **Sensitivity:** with σ_sys ≈ 0.1, a 3σ result needs a deficit of roughly 30% or more, whatever the sample size. This limit is stated with the result.

**E. Secondary results (reported, no claims attached)**
- The same test in the DFS and at radii 8,371, 16,371 and 26,371 km.
- i band alone, and g+r+i.
- Per year.
- All one-off flashes (the POSS-I-style test, all groups together).
- The sensitivity variants of section 7, and including truncated nights.
- The asteroid-template ratio D is dropped: it was about 0.66 for every group, including stars and the all-alert sample, so it measured the asteroid opposition excess rather than anything about the target.

**F. Controls (replace section 8's table)**

These are judged on R and its bootstrap interval, not on the calibrated p: placebo regions with almost no expected flashes inflate σ_sys for sparse groups. The tuning-night value is given in brackets.

| Control | Expectation |
|---|---|
| train | DFS R < 0.25 and umbra bootstrap interval below 1 (tuning: DFS 0 observed vs 66 expected; umbra 0.09) |
| GEO-matched satellites | DFS R < 0.5 (tuning: 0.18) |
| star | calibrated tests both p > 0.0027 (tuning: R 1.08) |
| known asteroids | R > 1, the opposition excess (tuning: 1.30) |

If train, star or GEO-satellite behaves otherwise, the method is treated as broken, the cause is found and reported, and Q2 is not stated until it is fixed.

**G. Q3**
- Every unexplained flash (all bands) inside the DFS at 42,164 km gets a dossier.
- Candidates are ranked by: ≥3-epoch mover tracklet (likely an asteroid, low priority); Tier 2 rules of section 9; and depth inside the shadow.
- A Gaia DR3 cross-match is part of every dossier.
