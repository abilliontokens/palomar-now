# Robustness checks (plan Phase 10)

`src/run_robustness.py` reruns the frozen primary statistic of
preregistration Amendment 2 (section D) under the variations of
`docs/plan.md` Phase 10 and writes **one table**,
`results/robustness_<tag>.csv`, one row per variation.  It is a validation
instrument: the tuning-nights run proves the machinery end to end; the same
command with `--open-main` produces the main-sample table once the parent
runs the main sample.

## The statistic being varied

Primary (Amendment 2, section D): **unexplained_now** one-off flashes in g
and r only, geometric umbra at 42,164 km, the within-night (`eclnight`)
estimator — filter × 0.5-mag `maglimit` bin × Galactic-latitude band × year
× ecliptic-latitude band × night strata — with a night bootstrap, calibrated
on the twelve placebo regions (anti-solar direction rotated by ±20°, ±30°,
±45°, ±60°, ±90°, ±120° in ecliptic longitude):

- `z = (R − 1) / sqrt(boot_var + σ_sys²)` against 1 (`z_calibrated`, `p_calibrated`);
- `z_c = (R − mean R_placebo) / sqrt(boot_var + σ_sys² + var(R_placebo)/12)`
  against the placebos (`z_centred`, `p_centred`);

with `σ_sys² = max(0, var(R_placebo) − mean boot_var_placebo)`
(`shadow_stat.calibrated_significance`).  Both tests must give p < 0.0027
with the same sign for a detection claim.  Every row of the robustness table
carries the same two calibrated tests for its own variant, so a variant is
judged by the same rule as the primary.

## What is reused, what is recomputed

Nothing is relabelled and no coverage is recomputed from scratch in normal
use:

- **Labels** come from the existing `results/satlabels/<night>.parquet` and
  `results/astlabels/<night>.parquet` files (written by `run_satlabel.py` /
  `run_astlabel.py` on the *frozen-cut* survivors).  Label-threshold variants
  recompute the label from the **stored distances** in those files:
  `ast_offset_arcsec` (nearest known object) and `ssdistnr` for the asteroid
  radius; `d_x_arcsec` and `sat_class` for the satellite cross-track cut.
- **Image coverage** (areas and per-region fractions) comes from the coverage
  cache built by `run_shadow_test.py` (`--coverage-cache`).  The cache must
  contain all twelve placebo regions; if it does not, the runner stops and
  says to rebuild.  A missing cache is built once (about 20 minutes on tuning
  nights).
- **Cuts** are re-evaluated per night from `oneoff.parquet` — the only way to
  move a cut threshold.  The per-cut masks are computed once per night and
  every threshold variant is a different AND of them; C2 counts come from
  `data/c2` (1.5″) and, for the 2.0″ variant, from a table built with
  `src/build_c2.py --radius-arcsec 2.0`.

A variant whose flashes were never labelled is written as
`status = not_run` with the reason.  It is never approximated: the label
files cover only the frozen-cut survivors, so a *looser* cut admits flashes
with no satellite/asteroid label, and counting them as unexplained would
bias the group (most survivors are known asteroids).  `n_survivors_without_labels`
in `results/robustness_<tag>_cutvariants.csv` counts exactly those flashes
per cut variant, so the size of the gap is on record.

## The variants

group = unexplained_now (not asteroid, not star, not train, not satellite)
in g+r unless the variant says otherwise.  "Cut" variants keep the frozen
labels; "label" variants keep the frozen cuts and move a label threshold.

| variant | family | how computed |
|---|---|---|
| `baseline` | baseline | the frozen primary, exactly as Amendment 2 D |
| `C3_drb0.4` | threshold | C3 `drb >= 0.4` where drb exists (else `rb >= 0.55`); cut spec `c3_drb0.4` |
| `C3_drb0.6` | threshold | C3 `drb >= 0.6`; cut spec `c3_drb0.6` |
| `C5_0.7-1.5` | threshold | C5 window 0.7–1.5 × seeing_px; cut spec `c5_0.7-1.5` |
| `C5_0.5-1.7` | threshold | C5 window 0.5–1.7; cut spec `c5_0.5-1.7` |
| `C2_r1.0` | threshold | C2 isolation radius 1.0″; needs a 1.0″ C2 table (`--c2-r1p0-dir`) |
| `C2_r2.0` | threshold | C2 isolation radius 2.0″; needs a 2.0″ C2 table (`--c2-r2p0-dir`) |
| `sat_dx_x0.5` | threshold | satellite match requires `d_x <= 0.5 × d_x(class)` (GEO 3.8″, MEO 15.9″, LEO 44.1″), from stored `d_x_arcsec` |
| `sat_dx_x2` | threshold | `d_x <= 2 × d_x(class)` — **not run**: needs the d_x of *unmatched* flashes; satlabels store d_x only for frozen-threshold matches |
| `ast_r5` | threshold | asteroid if `ssdistnr ∈ [0,5″]` or `ast_offset_arcsec <= 5″` |
| `ast_r20` | threshold | asteroid if `ssdistnr ∈ [0,20″]` or `ast_offset_arcsec <= 20″` |
| `noC7` | threshold | C7 (`infobits == 0`) dropped; cut spec `noC7` |
| `odd_nights` / `even_nights` | split | images (and their flashes) of the 1st,3rd,… / 2nd,4th,… nights of the sorted image-night list |
| `first_half` / `second_half` | split | earlier ceil(n/2) / later floor(n/2) image nights |
| `year_<Y>` | year | image year = Y only |
| `loyo_<Y>` | loyo | image year ≠ Y (leave-one-year-out) |
| `gal_b_gt_20` | sample | images with \|gal_lat_deg\| > 20° only (Galactic plane dropped) |
| `include_truncated` | sample | truncated-tarball nights added to images and flashes |
| `area_only_pooled` | estimator | no strata, pooled night bootstrap (preregistration §7 sensitivity) |
| `area_only_night` | estimator | strata = night only, still the within-night estimator |
| `depth_weighted` | estimator | base strata, image area × 10^(0.6·maglimit), pooled bootstrap |
| `hemispheric` | estimator | E = N × mean over exposures of the visible-hemisphere fraction in the region (1950s-style), pooled bootstrap |
| `reverse_<off>` | reverse | the reverse test, below |
| `reverse_summary` | reverse | summary of the twelve reverse rows |

Splits subset **images** (hence flashes, via pid — a flash belongs to its
image's night/year), so numerator and denominator stay consistent, as in
`run_shadow_test.per_year_rows`.  Odd/even and half splits are by position in
the sorted list of image nights actually present, not by calendar parity.

### The reverse test

Each of the twelve placebo regions is treated as if it were the shadow
("fake shadow"): its R (same group, same estimator, same bootstrap) is
calibrated against the **other eleven** placebos — σ_sys and the centring
mean are recomputed leaving that placebo out.  If the pipeline is unbiased,
the twelve reverse rows should look like twelve null tests: |z| of order 1,
p uniform.  `reverse_summary` reports the mean placebo R, the min/max, the
RMS of the leave-one-out z's, and the fraction of placebos with p < 0.05 /
p < 0.0027 (expected 0.05 / 0.0027).

### Estimator note and memory

The cache is **streamed** and summed into one row per (truncated, |b| > 20°,
night, year, filter, maglimit bin, Galactic band, ecliptic band): image area,
depth-weighted area, image count, and per region the area inside it and the
summed hemisphere fraction.  Every estimator is a sum over images, so nothing
is approximated, and memory no longer grows with the number of images.  Only
the image rows that hold a candidate flash are kept in full.

`area_only_pooled`, `depth_weighted` and `hemispheric` use the pooled night
bootstrap (`shadow_stat.build_sufficient_stats` + `bootstrap_from_stats`);
their placebo calibration is the same machinery on their own placebo R's.
The hemispheric fractions are computed once per unique exposure mid-time for
all thirteen regions (`hemispheric_fractions_all`, a batched version of
`shadow_stat.hemispheric_fractions`).  The within-night estimator
(`NightEstimator`) has the same arithmetic and bootstrap draws as
`shadow_stat.within_night_ratio`.  The baseline and placebo seeds are those of
`run_shadow_test.calibration_rows`, so on the same nights, labels and C2 table
the `baseline` row equals the primary row of `<tag>_significance.csv` exactly.

## Not-run variants (tuning run) and what would enable them

- `sat_dx_x2` — needs d_x of unmatched flashes: rerun the satellite labeller
  storing the best object's d_x for every survivor.
- `C3_drb0.4`, `C5_0.5-1.7`, `noC7` (and `C2_r1.0`) — these *loosen* a cut, so
  their survivors include flashes the labellers never saw.  Enabling them means
  labelling the loosest-cut survivor set once and pointing
  `--satlabel-dir`/`--astlabel-dir` at it; the runner checks label coverage per
  cut variant and then runs them.  Unlabelled g+r survivors (not star/train)
  on tuning nights: drb 0.4 30,716; C5 0.5–1.7 99,491; no C7 451,526.
- `C2_r1.0` additionally needs a 1.0″ C2 table
  (`src/build_c2.py --radius-arcsec 1.0`, a full-survey pass, not built).
- `include_truncated` — the nine truncated tuning nights have no satellite or
  asteroid labels (the labellers skip truncated nights).  They would also need
  coverage rows: a cache built for primary nights only lacks them.

So on the tuning run **six of the planned variations are not run**: C3 looser
side, C5 wider window, C2 1.0″, satellite d_x ×2, no-C7 and truncated nights.
The opposite (tighter) side of C3, C5 and C2 and satellite d_x ×0.5 are run.

## Nights in the tuning run

255 of the 256 primary tuning nights (`--exclude-nights 20240110`: its
satellite label file did not exist yet, because the labels job had not reached
it, and the table must not guess labels).  248 image nights.

## Usage

On the server, once per C2 change (new nights), the 2.0″ table (about 7
minutes, 1.5 GB):

```
src/jobs.sh run c2r2 3G -- "nice -n 15 ionice -c3 .venv/bin/python \
    src/build_c2.py --radius-arcsec 2.0 --out-dir data/c2_r2.0"
```

Then:

```
src/jobs.sh run robust 6G -- "nice -n 15 ionice -c3 .venv/bin/python \
    src/run_robustness.py --root . --tag tuning \
    --coverage-cache results/coverage_tuning_cal.parquet"
```

Main sample (after the freeze, once): tag `main`, add `--open-main`, and point
`--coverage-cache` at the main run's cache.  Without `--open-main` main-sample
nights are refused (`run_shadow_test.select_primary_nights`).  Without the 2.0″
table the `C2_r2.0` row is written as not run.

Outputs: `results/robustness_<tag>.csv` (the table),
`results/robustness_<tag>_cutvariants.csv` (per-cut-variant survivor,
unlabelled-survivor and unexplained counts, and runnability),
`results/robustness_<tag>_summary.json` (nights, images, not-run reasons,
self-checks, wall time and peak memory).

## Runtime and memory (tuning, 6 GB scope)

3.76 million images, 346,194 candidate flash rows:

- with an existing coverage cache: **529 s**, peak RSS **2.7 GB** (scope peak,
  including file cache, 3.8 GB);
- the first run also built the cache: about 27 minutes in total.

The main sample has more nights.  Image memory stays flat, but the flash table
grows with the number of nights; that it fits 8 GB is an expectation, not a
measurement.

## Validation on tuning nights

- The runner's cut masks equal `cuts.apply_cuts` (same candids) for the base,
  C3, C5 and C2 2.0″ specs on night 20180601 (checked in every run).
- The aggregated within-night estimator equals
  `shadow_stat.within_night_ratio` on raw image rows (R, O, E, CI, bootstrap
  variance; checked in every run on five nights), and the batched hemisphere
  fractions equal `shadow_stat.hemispheric_fractions`.
- The streamed-aggregate table equals, to 6e-14 relative in all 53 rows, the
  table from an earlier implementation that held every image row.
- End to end against `run_shadow_test.py` on 43 tuning nights: O, E, R, CI,
  bootstrap sd, σ_sys, both z and p values, placebo mean and bootstrap p of the
  primary are identical.
- The full-run baseline (R = 0.949 [0.818, 1.085], z = −0.43, z_c = −1.19;
  O = 1318, E = 1388.9) reproduces the Amendment 2 tuning values (0.949
  [0.82, 1.09], −0.43, −1.19).  The frozen run had O = 1321; C2 has since been
  rebuilt over more nights.

## Tuning-night results

These are instrument validation, not results about the hypothesis.

| variant | O | E | R | 95% CI | z | z_c |
|---|---|---|---|---|---|---|
| baseline | 1318 | 1388.9 | 0.949 | 0.82–1.09 | −0.43 | −1.19 |
| C3 drb 0.6 | 1171 | 1244.5 | 0.941 | 0.81–1.08 | −0.50 | −1.24 |
| C5 0.7–1.5 | 1135 | 1208.7 | 0.939 | 0.80–1.08 | −0.52 | −1.22 |
| C2 2.0″ | 1317 | 1387.3 | 0.949 | 0.82–1.08 | −0.43 | −1.18 |
| satellite d_x ×0.5 | 1321 | 1399.3 | 0.944 | 0.81–1.08 | −0.49 | −1.28 |
| asteroid 5″ / 20″ | 1332 / 1310 | 1400.0 / 1378.2 | 0.951 | 0.82–1.09 | −0.4 | −1.16 |
| odd / even nights | 742 / 576 | 715.8 / 673.0 | 1.04 / 0.86 | | 0.41 / −0.62 | −0.12 / −1.33 |
| first / second half | 609 / 709 | 600.6 / 788.2 | 1.01 / 0.90 | | 0.06 / −1.02 | −0.76 / −1.51 |
| leave one year out (9 rows) | | | 0.90–1.03 | | −0.86 to 0.28 | −1.64 to −0.67 |
| \|b\| > 20° | 1120 | 1165.7 | 0.961 | 0.82–1.12 | −0.36 | −1.17 |
| area only, pooled | 1318 | 3017.8 | 0.437 | 0.32–0.58 | −8.54 | −2.47 |
| area only, within night | 1318 | 2482.6 | 0.531 | 0.40–0.68 | −4.47 | −1.65 |
| depth weighted | 1318 | 1612.8 | 0.817 | 0.64–1.08 | −0.49 | −0.77 |
| hemispheric | 1318 | 3110.0 | 0.424 | 0.31–0.56 | −2.12 | −1.05 |

Reading notes:

- **Estimators without ecliptic strata** give R far below 1.  Flash density
  rises toward the ecliptic, where the shadow is (Amendment 2 C: without these
  bands known asteroids give R = 5.0).  They are reported because section 7
  lists them; they are biased, and none passes both tests.
- **Single years scatter widely:** 2024 R = 1.94 (z = 2.9), 2026 R = 0.62
  [0.44, 0.84] (z = −3.65, z_c = −2.65).  2026 passes the test against 1 but
  not the test against the placebos (p = 0.008), so it is not a detection under
  the Amendment 2 rule.  It is one of nine years looked at.
- **Reverse test:** RMS leave-one-out z is 1.17 (against 1) and 1.23 (against
  the other placebos); 1 of 12 placebos has p < 0.05 on the first test.  One
  placebo (−90°, R = 0.76) reaches p < 0.0027 on the placebo-centred test
  alone (z_c = −3.59) but not against 1 (z = −2.47).  A single test can
  therefore cross 3σ in a fake shadow; the two-test rule did not.
- The placebo mean is about 1.10, above 1, as already noted in Amendment 2.
