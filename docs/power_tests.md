# Power tests for the shadow statistic (plan Phase 7, part 2)

Measured 2026-12-22 on the tuning nights downloaded at the time
(18 nights, Jun-Oct 2018 IRSA months; downloads still running, so these
numbers will be refreshed once more tuning nights land). Code:
`src/coverage.py`, `src/shadow_stat.py`, `src/power_tests.py`;
tests: `src/test_shadow_stat.py` (7 passed, ~2 s).

## What was built

- **`coverage.py`** — per-image shadow coverage for IRSA quadrant rows
  joined to alert-derived pids. Per image: spherical area from the four
  corners, Galactic-latitude band of the centre (|b| < 15, 15-30, > 30),
  and the fraction inside each region from a 7x7 grid of sightlines
  spanning the corners at mid-exposure: umbra at 42164 (primary), 8371,
  16371, 26371 km; DFS at 42164 km (geocentric angle >= 2 deg inside the
  umbra edge; the edge half-angle on the orbit sphere is a per-epoch
  constant, solved in closed form); penumbra annulus at 42164 km;
  placebo umbra and DFS at 42164 km with the Sun rotated +-30 deg in
  ecliptic longitude. The runner is chunked (one Parquet per
  20,000-image chunk, atomic write, existing chunks skipped) and
  parallelises over chunks with `--workers`.
- **`shadow_stat.py`** — flash-level membership with the same kernel;
  the stratified estimator E = sum_s rho_s A_s^region
  (filter x 0.5-mag maglimit bin x |b| band x year), R = O/E; night
  bootstrap (10,000 reps default) via per-night sufficient statistics,
  percentile 95% CI and two-sided p for R = 1. Sensitivity variants:
  area-only, depth-weighted (10^(0.6 maglimit) within strata), and
  hemispheric (E = N x mean over exposures of the visible-hemisphere
  fraction in the region, 512 Fibonacci directions per exposure).

### Kernel accuracy and throughput

`shadow_indep.shadow_state` (astropy per sightline) cannot process
~65 M images x 49 grid points. `coverage.py` therefore evaluates the
same cone geometry with a vectorised numpy kernel in
mean-equator-of-date coordinates (analytic Sun, GMST observer,
Lieske precession; a rigid rotation of shadow_indep's frame).
Agreement with `shadow_indep` on 20,000 random sightlines near the
anti-solar point: umbra state agreement 99.9-100% at all four radii,
median |delta angle_geocentric| 0.007 deg, max 0.011 deg.

Grid note: an endpoint-inclusive 7x7 grid showed a +2.3% bias in R
against continuous uniform flash positions in literal sims (mean R
1.023 over 20 null sims); the shipped grid uses cell-centre
(midpoint-rule) sightlines spanning the corner extent, after which
mean R = 1.002 over the same sims.

Throughput (pure `compute_coverage`, 20,000 images):

| machine | images/s/core | conditions |
|---|---|---|
| PC (Ryzen, unloaded) | ~26,500 | single process |
| ubuntu-shared | ~2,600 | `nice -n 15`, load average ~30 (CI contention) |

At the contended-server rate, 67.5 M images cost ~7 core-hours
(~1 h wall on 8 cores); unloaded they cost ~45 min single-core. The
full tuning-only run over the then-available data (75,636 images,
8 workers) took 29 s wall including IRSA reads.

## Power-test design

Simulated catalogues over the real tuning-night image set
(137,727 images, 18 nights at final run): flashes per image Poisson
with stratum-dependent rate from the tuning oneoff tables
(global rate 3.46 oneoffs/image, 477,065 oneoff rows over this set; stratum rates shrunk
20 images toward the global), uniform positions within the quadrant
(bilinear in the corners), in-region flashes thinned by the planted
deficit d. Two modes: (a) literal per-flash positions classified with
the kernel (tuning scale); (b) exact Poisson-thinning aggregates over
the tuning set replicated to 67.5 M images with distinct
pseudo-nights (full-sample scale; algebraically the same in/out
distribution, since only counts enter the statistic). 50 literal sims
per deficit (1,000 bootstrap reps), 30 aggregated sims per deficit
(1,000 bootstrap reps). Primary region umbra_42164 throughout.

**Rate caveat.** The oneoff tables are loose ndethist<=2 positives,
not C1-C7 survivors, so 3.46/image is an upper bound on the
confirmatory sample's rate. At this rate the projected full sample
has ~234 M flashes and ~1.77 M expected in-region (primary region;
area-weighted region fraction over the tuning set 0.0077).
The analytic scaling below (sigma_R from the null sims) converts to
any survivor count.

## Results

Literal tuning-scale (18 real nights; see caveat):

| deficit | power (p<0.0027) | mean R | sd R |
|---|---|---|---|
| 0% | 0.00 | 0.999 | 0.014 |
| 10% | 0.44 | 0.901 | 0.018 |
| 20% | 0.64 | 0.806 | 0.016 |
| 30% | 0.92 | 0.704 | 0.015 |
| 50% | 0.98 | 0.508 | 0.011 |
| 100% | 1.00 | 0.000 | 0.000 |

Null CI coverage at tuning scale: 90% (45/50). **Caveat:** with only
18 nights the night bootstrap understates the within-night Poisson
variance of the in-region count (expected in-region flashes per
tuning sim ~3,700, i.e. ~200/night); an earlier 20-sim probe at
13 nights with 500 bootstrap reps covered only 75%. The tuning-scale bootstrap is
therefore indicative only — the full sample has thousands of nights,
and the aggregated runs below (thousands of pseudo-nights) validate
the procedure at that scale. The point estimator itself is unbiased
at tuning scale (mean R 0.999 at d=0).

Full-sample aggregated (replicated to ~67.5 M images):

| deficit | power (p<0.0027) | mean R | sd R | CI covers 1 |
|---|---|---|---|---|
| 0% | 0.00 | 1.000 | 0.0007 | 0.97 |
| 10% | 1.00 | 0.903 | 0.0008 | 0.00 |
| 20% | 1.00 | 0.805 | 0.0006 | 0.00 |
| 30% | 1.00 | 0.707 | 0.0005 | 0.00 |
| 50% | 1.00 | 0.508 | 0.0005 | 0.00 |
| 100% | 1.00 | 0.000 | 0.0000 | 0.00 |

At the loose-oneoff rate the full-sample test is overpowered for any
deficit >= 10% (analytic sigma_R = 0.0007, so even a 1% deficit is
~14 sigma; measured d80 = 0.28%). The binding constraint is the
C1-C7 survivor count. Scaling sigma_R ~ 1/sqrt(E) from the null
aggregated run (E = expected in-region flashes; in-region fraction
~0.76% of all flashes over this tuning set), the smallest detectable
deficit at 80% power (d80 = 3.84 sigma_R, for the p < 0.0027
two-sided threshold):

| total flashes (full sample) | expected in-region | sigma_R | d80 (80% power) |
|---|---|---|---|
| 10,000 | ~76 | ~0.11 | ~42% |
| 100,000 | ~760 | ~0.036 | ~14% |
| 1,000,000 | ~7,600 | ~0.011 | ~4.4% |
| 234 M (loose oneoff rate) | ~1,770,000 | 0.0007 | ~0.3% |

A 30% POSS-I-style deficit is detectable at 80% power down to
~20,000 total flashes; a 10% deficit needs ~180,000. (Season mix
matters: the tuning set here is Jun-Oct 2018 only, when the
anti-solar point is low from Palomar; the full-survey in-region
fraction will differ. The sigma_R ~ 1/sqrt(E) scaling is the robust
part.)

## Unit tests (`src/test_shadow_stat.py`)

- Image centred on the anti-solar point at midnight: 100% umbra and
  DFS; image 60 deg away: 0%; both placebos 0% for the centred image.
- Kernel vs `shadow_indep.shadow_state`: >99% state agreement at
  three radii, median angle diff < 0.05 deg (asserted bound).
- R unbiased on synthetic uniform data: mean R within 1% of 1 over
  200 sims (asserted; measured offset < 0.2%).
- Bootstrap CI coverage under no deficit: 93/100 synthetic sims
  (25 nights each) contain R = 1.
- Area-only, depth-weighted and hemispheric variants run end-to-end;
  flashes with unknown pid are dropped and counted.

## Open problems / amendments needed

- None of the preregistration thresholds need changing. Two
  implementation choices to note for the freeze amendment: (1) the
  7x7 grid uses cell-centre sightlines (midpoint rule), not
  endpoints — see the bias note above; (2) placebo regions are
  evaluated for both umbra and DFS at 42164 km (preregistration
  specifies the umbra-sized placebo; DFS placebos are extra controls).
- Power numbers above use 13 tuning nights (Jun-Oct 2018); rerun
  `power_tests.py` once the tuning download completes for the final
  tuning-scale table. The aggregated full-scale conclusions are
  insensitive to this (they depend on rates and region fractions,
  which are already measured).
- The hemispheric variant costs one 512-direction classification per
  exposure; on the full sample it should be run on a subsample of
  exposures or with fewer directions (documented in `shadow_stat.py`).
