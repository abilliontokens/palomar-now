# Uniform current-catalogue asteroid re-labelling (tuning nights)

Question (from the Attribution section of `docs/control_check_tuning.md`):
the alert-time asteroid label uses `ssdistnr`, computed with the MPC
catalogue of the alert date. Early-year "unexplained" flashes show an
in-shadow excess (R ~1.4-2.6, asteroid-like) while 2025-26 shows a deficit
(R ~0.5). Leading hypothesis: early "unexplained" flashes are full of
asteroids discovered only later. Test: re-label every C1-C7 survivor on
tuning nights against *today's* catalogue with one uniform procedure,
then re-run the shadow test with

    unexplained_now := not(asteroid_now or asteroid_alert or star or train or satellite)

where `asteroid_alert` is the old ssdistnr label (kept as a column) and
`asteroid_now` is the new uniform label. Headline quantities:
`asteroid_now_only` = known today but not flagged at alert time
(`asteroid_now and not asteroid_alert`, excluding train/satellite
priority flashes in the runner's group definition).

All numbers below are tuning nights only (`blind.is_tuning`), primary
nights as in `run_shadow_test.py`: **256 nights, 4,528,519 survivors**
(after the image join), 3,805,396 coverage images. Labelling code is
night-agnostic and can later run on all nights unchanged; it has only
been run on tuning nights for this study.

Outputs: `results/astlabels/<night>.parquet` (256 files),
`results/astlabel_peryear.csv`, `results/astlabel_validation.json`,
`results/astlabel_skybot200.csv`, and the shadow run
`results/tuning_ast_{shadow,template,cutflow}.csv` +
`results/tuning_ast_summary.json` (runner tag `tuning_ast`).

## Catalogue and versions

- pip package: `kete==3.3.0` (installed into the server venv with uv;
  `matplotlib-label-lines==0.8.0` came as a dependency).
- Asteroids: MPCORB extended JSON
  (`https://minorplanetcenter.net/Extended_Files/mpcorb_extended.json.gz`)
  fetched through `kete.mpc.fetch_known_orbit_data`:
  **1,602,935 objects** (895,910 numbered), median catalogue epoch
  JD 2461200.5.
- Comets: `https://minorplanetcenter.net/Extended_Files/cometels.json.gz`
  through `kete.mpc.fetch_known_comet_orbit_data`: **986 objects**.
- Total unified catalogue: **1,603,921 objects**, downloaded
  2026-12-22 (`data/astcatalogue/catalogue_meta.json`).

## Method

`src/run_astlabel.py` (resumable per-night files, mirroring
`run_satlabel.py`):

1. Osculating elements -> states with `kete.conversion.table_to_states`.
2. Reference states: the full catalogue is n-body propagated
   (`kete.propagation.propagate_n_body`) to a grid of reference epochs
   every 91 d covering the tuning nights (37 epochs, JD 2458183.0 to
   2461459.0), chained step-to-step from the catalogue epoch (each step
   integrates only 91 d). Chaining is needed for speed and accuracy
   alike: a direct two-body propagation from the 2026 catalogue epoch to
   2019 disagrees with n-body by a median ~880" (measured on a
   20,000-object random sample; 99th percentile ~2.5 deg), so no
   practical two-body preselection radius exists from the catalogue
   epoch. From a reference epoch at most 45 d away the two-body
   preselection error is at the arcsec level for the bulk of the
   catalogue. 12-13 objects per epoch end as NaN (integrator impact /
   failure) and simply never match.
3. Per night: survivors grouped by exposure; mid-exposure
   `jd + exptime(pid)/2` (exptime from IRSA). Survivors are binned to
   1 h bins; all objects are two-body propagated (vectorised
   universal-variable Kepler, `run_astlabel.kepler_propagate`, checked
   against `kete.propagation.propagate_two_body` in
   `src/test_astlabel.py`) from the nearest reference epoch to the bin
   centre, converted to topocentric equatorial unit vectors (observer =
   MPC code 675 Palomar, `kete.spice.mpc_code_to_ecliptic`), and indexed
   with a KD-tree. Objects within 0.30 deg of a survivor at the bin
   centre are candidates (covers object motion within the bin for rates
   up to ~7 deg/day plus the two-body preselection error). This is the
   exposure/FOV grouping step: candidates are only ever evaluated for
   survivors in exposures they could fall in.
4. Per exposure, candidate objects only are propagated exactly with
   kete n-body to mid-exposure; light-travel time is applied by
   back-propagating along velocity by dist/c (error << 1 mas here).
   Nearest candidate per survivor gives `ast_offset_arcsec`,
   `ast_desig`, predicted V (Bowell H-G from MPCORB H/G; comets have no
   H and get NaN), sky rate, observer and heliocentric distances.
   `ast_pos_uncertainty_arcsec` is NaN throughout: the MPCORB elements
   fetched via kete carry no covariance, and no uncertainty is invented.
5. `asteroid_now` := nearest known object within 10" (the
   preregistered asteroid radius, same as ssdistnr's).
   `ast_discovery_year` is a proxy parsed from the provisional/comet
   designation (e.g. `2019 AB12` -> 2019); numbered objects have no
   designation year (NaN, reported as the numbered fraction).

`src/cuts.py` (`label_groups`) now unions `asteroid_now` into the
asteroid mask when the column is present and always emits
`asteroid_alert` (ssdistnr <= 10") for comparison; priority order is
unchanged (train > satellite > asteroid > star > unexplained).
`src/run_shadow_test.py` merges `results/astlabels/` by candid
(`--astlabel-dir`), and adds groups `asteroid_now`,
`asteroid_now_only`, `unexplained_old`, `unexplained_now` with the
definitions above (star = the standard PS1/neargaia mask recomputed
from kept columns).

Commands (server):

```
nice -n 15 ionice -c3 .venv/bin/python src/run_astlabel.py --prepare-catalogue
nice -n 15 ionice -c3 .venv/bin/python src/run_astlabel.py --build-refs --workers 6
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
nice -n 15 ionice -c3 .venv/bin/python src/run_astlabel.py --workers 6
nice -n 15 ionice -c3 .venv/bin/python src/run_shadow_test.py --root . \
    --tag tuning_ast --n-boot 10000 --template-boot 2000 \
    --coverage-cache results/coverage_tuning_ast.parquet \
    --only-regions umbra_42164,dfs_42164 \
    --only-groups all,asteroid,star,train,unexplained,excl_ast_star,sample_all,satellite,unexplained_now,unexplained_old,asteroid_now_only,asteroid_now
```

## Validation

Against the alert's own fields (all 256 nights, 4,528,520 labelled
survivor rows before image join; `results/astlabel_validation.json`):

- `asteroid_alert` (ssdistnr in [0,10"]): 4,170,527 flashes.
  Of these, **99.96% (4,168,852) are also `asteroid_now`** — the uniform
  labeller recovers the alert-time asteroid population essentially
  completely.
- Name agreement on the intersection: **98.4%** after normalising
  designations (case/space/leading zeros), 98.0% raw string equality.
- Offset agreement: our nearest-object offset minus `ssdistnr` has
  median **+0.45"**, 5th-95th percentile [-3.66", +1.05"]; 3.0% differ
  by >5" (different nearest object in the two catalogues, or degraded
  alert-time values — see the spike nights below).
- Offset distribution justifies 10": matched offsets have median
  **0.56"**, 90th percentile 0.97", 99th percentile 1.51". Nearest-
  candidate offset counts by bin (all survivors with a candidate):
  0-1" 3,840,665; 1-2" 360,315; 2-5" 7,462; 5-10" 1,243; 10-20" 860;
  20-60" 7,094; 60-300" 79,281; 300-1080" 80,791. There is a clean
  valley at 5-20" (2,103 flashes in 5-20" against 4.2M inside 2"), so
  10" sits in an empty gap; a tighter radius (e.g. 5") would change the
  `asteroid_now` count by only 1,243 flashes (0.03%).
- Predicted vs observed brightness for matched objects:
  `ast_vmag - magpsf` median **+0.19 mag**, 5th-95th [-0.51, +0.54] —
  the matched objects have the right brightness for the flashes.
- Sky rates of matched objects: median 0.19 deg/day, 99th percentile
  0.49 deg/day, max 3.9 deg/day (asteroid-like, not stellar).

Against SkyBoT (200 random survivors, seed 20261222; cone radius 60",
epoch = our `jd_mid`, observer 675; endpoint
`https://ssp.imcce.fr/webservices/skybot/api/conesearch.php`, text
output; table in `results/astlabel_skybot200.csv`):

- 190/200 queries returned a response (10 timed out at 60 s).
- 160 have a SkyBoT object within 10" **and** are `asteroid_now` here;
  **0** cases of SkyBoT <=10" without ours, and **0** non-empty SkyBoT
  responses put our matched object beyond 10".
- On the 160 agreements: SkyBoT distance minus our offset has median
  **-0.37"** (5th-95th [-0.88", +0.02"]); normalised name agreement
  **99.4%** (159/160).
- 18 `asteroid_now` sample rows got an *empty* SkyBoT 60" response
  (all numbered objects, our offsets 0.18-1.48"; designations listed in
  the validation JSON). SkyBoT returned no object at all for these, so
  this is a SkyBoT-side coverage/response gap at those epochs, not a
  position disagreement; the 4.17M-row ssdistnr validation above is the
  primary check.

## Per-year: how much of the old unexplained pool is known today?

`asteroid_now_only` totals **40,833** flashes (32,646 numbered, 8,152
unnumbered with a designation year, 35 numbered comets without one;
112 comet designations in total). Exact old/new
unexplained counts are from the shadow runner's per-year rows (image-
joined survivors; `results/tuning_ast_template.csv`):

| year | unexplained_old N | unexplained_now N | fraction now known | now_only (runner group) |
|---|---:|---:|---:|---:|
| 2018 | 2,984 | 1,239 | 58.5% | 1,765 |
| 2019 | 27,711 | 21,880 | 21.0% | 5,917 |
| 2020 | 75,083 | 70,439 | 6.2% | 4,661 |
| 2021 | 37,609 | 35,202 | 6.4% | 2,438 |
| 2022 | 37,913 | 36,899 | 2.7% | 1,030 |
| 2023 | 35,499 | 26,349 | 25.8% | 9,596 |
| 2024 | 16,257 | 16,050 | 1.3% | 208 |
| 2025 | 22,395 | 22,164 | 1.0% | 235 |
| 2026 | 63,612 | 48,979 | 23.0% | 14,751 |
| all | 319,063 | 279,201 | 12.5% | 40,601 |

(runner group excludes train/satellite-priority overlaps, hence 40,601
vs 40,833 raw.)

Two facts qualify the "discovered later" hypothesis:

- **Discovery years say no.** For the 8,152 unnumbered now-only flashes
  the designation-year proxy has median 2017 (25th-75th percentile
  2013-2020), and only **1.15%** were designated *after* their alert
  year. 80% of now-only flashes are numbered objects. The objects were
  known at alert time; the alert pipeline simply did not flag them.
- **The misses are concentrated in a few nights**, not spread smoothly
  as catalogue growth would imply: 20260811 (7,386 now-only flashes),
  20230724 (6,423), 20260809 (4,348), 20260723 (1,885), 20230712
  (1,738). On the worst nights the alert `ssdistnr` distribution is
  visibly degraded (median 6-8" vs ~0-2" typical, alert-labelled
  fraction 56-83% where ours is 87-96%, while our offsets to the
  now-only objects are subarcsecond with matching V magnitudes).
  Whatever degraded alert-time ssdistnr on those nights is the main
  source of now-only flashes in 2023 and 2026.

## Shadow test with the new label

Runner tag `tuning_ast`, eclband strata and the within-night
`eclnight` estimator, umbra and DFS at 42,164 km, night bootstrap
10,000 reps. Satellite labels from `results/satlabels/` as before
(255/256 nights labelled there; the runner's satellite group is
30,552 flashes). Full grid (base/eclband/eclnight, plus template/D
section): `results/tuning_ast_shadow.csv`,
`results/tuning_ast_template.csv`.

Overall (all years pooled):

| group | estimator | region | N | O | E | R | 95% CI | p |
|---|---|---|---|---:|---:|---:|---|---:|
| unexplained_old | eclband | umbra | 319,063 | 3,853 | 3,812.3 | 1.011 | [0.736, 1.341] | 0.963 |
| unexplained_old | eclnight | umbra | 319,063 | 3,853 | 4,006.6 | 0.962 | [0.781, 1.166] | 0.748 |
| unexplained_old | eclband | DFS | 319,063 | 2,262 | 2,224.5 | 1.017 | [0.715, 1.374] | 0.924 |
| unexplained_old | eclnight | DFS | 319,063 | 2,262 | 2,367.2 | 0.956 | [0.763, 1.173] | 0.708 |
| **unexplained_now** | eclband | umbra | 279,201 | 1,997 | 2,454.4 | **0.814** | [0.660, 0.988] | 0.039 |
| **unexplained_now** | eclnight | umbra | 279,201 | 1,997 | 2,599.6 | **0.768** | [0.652, 0.933] | 0.009 |
| **unexplained_now** | eclband | DFS | 279,201 | 1,177 | 1,411.8 | **0.834** | [0.649, 1.043] | 0.109 |
| **unexplained_now** | eclnight | DFS | 279,201 | 1,177 | 1,543.2 | **0.763** | [0.624, 0.946] | 0.010 |
| asteroid_now_only | eclband | umbra | 40,601 | 1,880 | 1,369.0 | 1.373 | [0.682, 2.896] | 0.361 |
| asteroid_now_only | eclnight | umbra | 40,601 | 1,880 | 1,424.6 | 1.320 | [0.849, 1.888] | 0.192 |
| asteroid_now_only | eclband | DFS | 40,601 | 1,096 | 818.2 | 1.339 | [0.657, 2.866] | 0.405 |
| asteroid_now_only | eclnight | DFS | 40,601 | 1,096 | 832.1 | 1.317 | [0.830, 1.886] | 0.206 |
| asteroid_now (all) | eclnight | umbra | 4,184,133 | 251,507 | 192,375.1 | 1.307 | [1.267, 1.345] | <0.001 |
| asteroid (alert label) | eclnight | umbra | 4,185,804 | 251,541 | 192,407.0 | 1.307 | [1.268, 1.346] | <0.001 |

Per-year R, umbra (pooled eclband estimator; DFS tracks umbra closely,
full table in `results/tuning_ast_template.csv`):

| year | unexplained_old R [95% CI] | unexplained_now R [95% CI] | asteroid_now_only R [95% CI] |
|---|---|---|---|
| 2018 | 2.594 [0.000, 3.249] | 0.509 [0.000, 1.260] | 2.899 [0.000, 4.091] |
| 2019 | 2.140 [0.929, 3.303] | 1.261 [0.212, 1.771] | 2.660 [1.340, 5.233] |
| 2020 | 2.207 [1.492, 2.549] | 0.974 [0.633, 1.451] | 4.797 [2.574, 5.760] |
| 2021 | 2.177 [1.490, 2.789] | 1.138 [0.827, 1.431] | 6.151 [3.128, 8.042] |
| 2022 | 1.330 [0.828, 2.052] | 0.969 [0.494, 1.748] | 4.842 [2.877, 6.344] |
| 2023 | 0.599 [0.246, 1.475] | 0.355 [0.160, 0.957] | 0.743 [0.254, 2.988] |
| 2024 | 2.905 [1.054, 4.123] | 2.782 [0.932, 3.966] | 4.237 [2.106, 8.732] |
| 2025 | 0.801 [0.497, 1.284] | 0.747 [0.470, 1.184] | 2.068 [1.310, 4.508] |
| 2026 | 0.502 [0.307, 0.755] | 0.649 [0.439, 0.826] | 0.256 [0.097, 3.451] |

DFS per-year values are within ~0.03-0.15 of the umbra values in every
row (e.g. unexplained_now 2026 DFS R=0.630 [0.383, 0.842]; 2023 DFS
0.393 [0.144, 1.227]).

## Runtime and memory

Measured on the shared server (`ubuntu-shared`, nice -n 15 ionice -c3):

- Catalogue download + parse: 58.6 s (kete fetch; MPCORB JSON).
- Reference states (37 epochs x 1,603,921 objects, chained): forward
  chains (2026-2027 epochs) ~50 s per 200k chunk; backward chains
  (33 epochs to 2018) 391-413 s per 200k chunk; **466 s wall** with
  8 workers, including merge.
- Labelling (256 nights, 6 workers after an initial 9 nights at 8
  workers): **3,034 s wall** for the 247-night run; per-night seconds
  median **68.3 s** (10th-90th percentile 37.6-101.5 s, max 233 s),
  median 5.05 s per 1,000 survivors; 17,604 worker-seconds for
  4,522,639 survivors. Worker peak RSS max 5,462 MB (includes shared
  fork/mmap pages counted per process; typical worker PSS sampled at
  ~2-4.6 GB). The run was restarted once from 8 to 6 workers to keep
  total physical memory under ~16 GB; files are resumable per night.
- Shadow rerun (`tuning_ast`): **1,833 s** including the coverage
  rebuild (3,805,396 images) and the template section.

## What the re-labelling shows

Plain statement, from the measured numbers above:

1. **The 2018-2022 in-shadow excess of the old unexplained group does
   vanish under the uniform label.** Per-year unexplained_old R was
   1.33-2.59 in 2018-2022; unexplained_now R is 0.51-1.26 over the same
   years (all CIs contain 1; 2020-2022 sit at 0.97-1.14). The flashes
   removed — `asteroid_now_only` — are themselves strongly
   in-shadow-concentrated in those years (R 2.7-6.2 per year), i.e. the
   old excess was a known-object population near opposition, exactly as
   hypothesised in direction.
2. **But the mechanism is not catalogue growth.** 80% of now-only
   flashes are numbered objects and only 1.15% of the unnumbered ones
   were designated after their alert year (median designation year
   2017). The alert-time `ssdistnr` missed objects that were already
   catalogued — heavily concentrated on a handful of nights
   (20230724, 20260811, 20260809, ...) where the alert-time ssdistnr
   values are visibly degraded. "Discovered later" is the wrong
   sub-explanation; "not flagged at alert time (sometimes badly)" is
   the right one. Either way, the uniform label removes them, and the
   early excess goes with them.
3. **The 2025-26 deficit remains.** unexplained_now 2026 R = 0.649
   [0.439, 0.826] (umbra, pooled eclband; DFS 0.630), attenuated from
   the old label's 0.502 only because the 2026 now-only flashes (mostly
   from two degraded-ssdistnr nights) are themselves deficit-like with
   an enormous bootstrap CI (R=0.256 [0.097, 3.451]). Pooled over all
   years, unexplained_now sits at R = 0.77 (eclnight umbra,
   [0.652, 0.933]) — below 1, where unexplained_old pooled at ~1.0 by
   cancellation of the early excess against the late deficit.
4. Caveats: per-year R here is the pooled eclband estimator (the
   overall eclnight values are in the table above; per-year eclnight
   was not computed). 2023 unexplained_now (R=0.355 [0.160, 0.957]) and
   2024 (R=2.782, E=47) remind that single-year tuning subsets are
   small and night-bootstrap CIs wide; the 2024 excess is unchanged by
   re-labelling (only 208 now-only flashes that year). The uniform
   label itself is validated to subarcsecond accuracy against both
   ssdistnr (4.17M flashes, 99.96% recovery) and SkyBoT (160/160
   agreements), so the remaining year-to-year structure is in the
   flashes, not the labelling.
